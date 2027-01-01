"""HTTP protocol with the web frontend, against a local stub server."""

import io
import tarfile
from collections.abc import Iterator
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread
from typing import Any, cast

import pytest
from rq import Queue

from primeval.remote import primer_run, upload_results
from primeval.server import download_run
from primeval.settings import Settings


@dataclass
class Frontend:
    requests: list[str] = field(default_factory=list)
    uploads: list[bytes] = field(default_factory=list)
    archive: bytes | None = None
    filename: str = "42.tar"
    accept_upload: bool = True


class RecordingQueue:
    def __init__(self) -> None:
        self.jobs: list[tuple[Any, dict[str, Any]]] = []

    def enqueue(self, function: Any, **options: Any) -> None:
        self.jobs.append((function, options))


@pytest.fixture
def settings(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Settings:
    monkeypatch.setenv("PRIMEVAL_WORKDIR", str(tmp_path))
    settings = Settings.from_env()
    settings.runs_dir.mkdir()
    settings.downloads_dir.mkdir()
    return settings


@pytest.fixture
def frontend(monkeypatch: pytest.MonkeyPatch) -> Iterator[Frontend]:
    state = Frontend()

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            state.requests.append(self.path)
            is_download = self.path.startswith("/download/")
            self.send_response(404 if is_download and state.archive is None else 200)
            self.send_header("content-disposition", f"attachment; filename={state.filename}")
            self.end_headers()
            if is_download and state.archive is not None:
                self.wfile.write(state.archive)

        def do_POST(self) -> None:
            state.requests.append(self.path)
            state.uploads.append(self.rfile.read(int(self.headers["content-length"])))
            self.send_response(200)
            self.end_headers()
            self.wfile.write(b'{"upload_is_valid": %s}' % str(state.accept_upload).lower().encode())

        def log_message(self, format: str, *args: Any) -> None:
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        Thread(target=server.serve_forever, daemon=True).start()
        base = f"http://127.0.0.1:{server.server_port}"
        monkeypatch.setenv("PRIMEVAL_API_KEY", "secret")
        for name in ("download", "update", "upload"):
            monkeypatch.setenv(f"PRIMEVAL_{name.upper()}_URL", f"{base}/{name}/")
        yield state
        server.shutdown()


def tar_with(name: str) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        info = tarfile.TarInfo(name)
        info.size = 2
        tar.addfile(info, io.BytesIO(b"{}"))
    return buffer.getvalue()


def download(settings: Settings) -> list[tuple[Any, dict[str, Any]]]:
    queue = RecordingQueue()
    download_run(settings, cast(Queue, queue))
    assert not list(settings.downloads_dir.iterdir())
    return queue.jobs


def test_download_enqueues_run(settings: Settings, frontend: Frontend) -> None:
    frontend.archive = tar_with("42/params.txt")
    assert download(settings) == [
        (primer_run, {"args": ("42",), "job_id": "42", "job_timeout": 7200})
    ]
    assert (settings.runs_dir / "42" / "input" / "contigs").is_dir()
    assert frontend.requests == [
        "/download/secret",
        "/update/42/Download/Download/0/1/",
        "/update/42/Download/Extraction/1/0/",
        "/update/42/Download/Extraction/0/1/",
        "/update/42/PRIMEval/PreparingFolders/1/0/",
    ]


def test_no_waiting_run(settings: Settings, frontend: Frontend) -> None:
    assert download(settings) == []
    assert frontend.requests == ["/download/secret"]


@pytest.mark.parametrize("archive", [b"not a tar file", tar_with("../escaped.txt")])
def test_bad_archive_is_reported(settings: Settings, frontend: Frontend, archive: bytes) -> None:
    frontend.archive = archive
    assert download(settings) == []
    assert frontend.requests[-1] == "/update/42/Download/Extraction/0/0/"
    assert not (settings.workdir / "escaped.txt").exists()


def test_run_id_cannot_leave_runs_folder(settings: Settings, frontend: Frontend) -> None:
    frontend.archive, frontend.filename = tar_with("42/params.txt"), "/etc.tar"
    assert download(settings) == []
    assert frontend.requests == ["/download/secret"]


@pytest.mark.parametrize("accepted", [True, False])
def test_upload(settings: Settings, frontend: Frontend, accepted: bool) -> None:
    frontend.accept_upload = accepted
    output = settings.runs_dir / "42" / "output"
    output.mkdir(parents=True)
    for name in ("all_hits.csv", "results.csv", "results_wobbled.csv"):
        (output / name).write_text(f"content of {name}")
    assert upload_results("42") is accepted
    assert b"content of results_wobbled.csv" in frontend.uploads[0]
    assert b"results_dimer" not in frontend.uploads[0]
    assert frontend.requests[-2:] == ["/upload/42", f"/update/42/Upload/Upload/0/{int(accepted)}/"]
