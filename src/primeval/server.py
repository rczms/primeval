"""Job daemon: polls the frontend for runs, computes them through rq and uploads results."""

import base64
import logging
import re
import shutil
import signal
import tarfile
import tempfile
import time
from collections.abc import Callable
from multiprocessing import Process
from multiprocessing.connection import wait
from pathlib import Path
from types import FrameType

import urllib3
from redis import Redis
from rq import Queue, Worker
from rq.exceptions import NoSuchJobError
from rq.job import Job

from primeval.logs import configure_logging
from primeval.remote import primer_run, update_status, upload_results
from primeval.settings import ServerSettings, Settings

logger = logging.getLogger(__name__)

RUN_QUEUE = "RunQueue"
UPLOAD_QUEUE = "UploadQueue"
RUN_TIMEOUT = 7200
UPLOAD_TIMEOUT = 1200
QUEUE_POLL_SECONDS = 5
DOWNLOAD_POLL_SECONDS = 10
MAX_ERROR_LENGTH = 1000

_RUN_ID = re.compile(r"[A-Za-z0-9_-]+")


def _redis() -> Redis:
    return Redis.from_url(ServerSettings.from_env().redis_url)


def download_run(settings: Settings, run_queue: Queue) -> None:
    """Fetch the next waiting run, if any, and enqueue it."""
    with tempfile.TemporaryDirectory(dir=settings.downloads_dir) as folder:
        archive = Path(folder) / "run.tar"
        try:
            with (
                urllib3.PoolManager().request(
                    "GET", ServerSettings.from_env().download_url, preload_content=False
                ) as response,
                archive.open("wb") as handle,
            ):
                shutil.copyfileobj(response, handle)
        except (urllib3.exceptions.HTTPError, OSError) as error:
            logger.warning("Download runs connection error: %s", type(error).__name__)
            return
        if response.status != 200:
            return

        run_id = response.headers["content-disposition"].split("=", 1)[1].split(".", 1)[0]
        if not _RUN_ID.fullmatch(run_id):
            logger.error("Ignoring download with invalid run ID %r", run_id)
            return
        update_status(run_id, "Download", "Download", 0, 1)
        update_status(run_id, "Download", "Extraction", 1, 0)
        run_dir = settings.runs_dir / run_id
        try:
            with tarfile.open(archive) as tar:
                tar.extractall(settings.runs_dir, filter="data")
        except tarfile.TarError:
            logger.exception("Extraction of run %s failed", run_id)
            update_status(run_id, "Download", "Extraction", 0, 0)
            shutil.rmtree(run_dir, ignore_errors=True)
            return

    for kind in ("primers", "probes", "contigs"):
        (run_dir / "input" / kind).mkdir(parents=True, exist_ok=True)
    update_status(run_id, "Download", "Extraction", 0, 1)
    run_queue.enqueue(primer_run, args=(run_id,), job_id=run_id, job_timeout=RUN_TIMEOUT)
    update_status(run_id, "PRIMEval", "PreparingFolders", 1, 0)


def check_run_queue(settings: Settings, run_queue: Queue, upload_queue: Queue) -> None:
    for run_id in run_queue.failed_job_registry.get_job_ids():
        update_status(run_id, "PRIMEval", "Run", 0, 0)
        shutil.rmtree(settings.runs_dir / run_id, ignore_errors=True)
        if (job := _fetch(run_queue, run_id)) is None:
            return
        result = job.latest_result()
        message = ((result and result.exc_string) or "")[-MAX_ERROR_LENGTH:]
        job.delete()
        encoded = base64.urlsafe_b64encode(message.encode()).decode()
        update_status(run_id, "PRIMEval", "Run", 0, 0, encoded)

    for run_id in run_queue.finished_job_registry.get_job_ids():
        update_status(run_id, "PRIMEval", "Run", 0, 1)
        if (job := _fetch(run_queue, run_id)) is None:
            return
        job.delete()
        upload_queue.enqueue(
            upload_results, args=(run_id,), job_id=run_id, job_timeout=UPLOAD_TIMEOUT
        )
        update_status(run_id, "Upload", "Queued", 1, 0)


def check_upload_queue(settings: Settings, upload_queue: Queue) -> None:
    failed = upload_queue.failed_job_registry.get_job_ids()
    for run_id in failed:
        update_status(run_id, "Upload", "Upload", 0, 0)
    for run_id in failed + upload_queue.finished_job_registry.get_job_ids():
        shutil.rmtree(settings.runs_dir / run_id, ignore_errors=True)
        if (job := _fetch(upload_queue, run_id)) is None:
            return
        job.delete()


def _fetch(queue: Queue, job_id: str) -> Job | None:
    try:
        return Job.fetch(job_id, connection=queue.connection)
    except NoSuchJobError:
        return None


def manage_queues() -> None:
    settings, connection = Settings.from_env(), _redis()
    run_queue = Queue(RUN_QUEUE, connection=connection)
    upload_queue = Queue(UPLOAD_QUEUE, connection=connection)
    while True:
        check_run_queue(settings, run_queue, upload_queue)
        check_upload_queue(settings, upload_queue)
        time.sleep(QUEUE_POLL_SECONDS)


def manage_downloads() -> None:
    settings, run_queue = Settings.from_env(), Queue(RUN_QUEUE, connection=_redis())
    while True:
        download_run(settings, run_queue)
        time.sleep(DOWNLOAD_POLL_SECONDS)


def run_worker(queue_name: str) -> None:
    connection = _redis()
    Worker([Queue(queue_name, connection=connection)], connection=connection).work()


def _run_child(log_level: int, target: Callable[..., None], args: tuple[str, ...]) -> None:
    configure_logging(log_level)  # Not inherited, as child processes are not plain forks.
    target(*args)


def serve() -> int:
    """Run both workers and both polling loops until one exits or a stop signal arrives."""
    ServerSettings.from_env()  # Fail early on missing configuration.
    settings = Settings.from_env()
    for folder in (settings.runs_dir, settings.downloads_dir):
        folder.mkdir(parents=True, exist_ok=True)

    targets: dict[str, tuple[Callable[..., None], tuple[str, ...]]] = {
        "run-worker": (run_worker, (RUN_QUEUE,)),
        "upload-worker": (run_worker, (UPLOAD_QUEUE,)),
        "queues": (manage_queues, ()),
        "downloads": (manage_downloads, ()),
    }
    log_level = logging.getLogger().getEffectiveLevel()
    processes = [
        Process(target=_run_child, args=(log_level, target, args), name=name)
        for name, (target, args) in targets.items()
    ]
    for process in processes:
        process.start()

    stopping = False

    def stop(signum: int, frame: FrameType | None) -> None:
        nonlocal stopping
        stopping = True
        for process in processes:
            process.terminate()

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)

    wait([process.sentinel for process in processes])
    if not stopping:
        dead = [process.name for process in processes if not process.is_alive()]
        logger.error("Stopping because of terminated processes: %s", dead)
        for process in processes:
            process.terminate()
    for process in processes:
        process.join()
    return 0 if stopping else 1
