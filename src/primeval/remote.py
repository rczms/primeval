"""Jobs executed by the rq workers and the HTTP protocol of the web frontend."""

import logging
from pathlib import Path

import urllib3

from primeval.params import RunParameters
from primeval.pipeline import Pipeline
from primeval.settings import ServerSettings, Settings

logger = logging.getLogger(__name__)


def update_status(
    run_id: str, step: str, substep: str, running: int, finished: int, error: str = ""
) -> None:
    base = ServerSettings.from_env().update_url
    url = f"{base}/{run_id}/{step}/{substep}/{running}/{finished}/{error}"
    urllib3.PoolManager().request("GET", url, retries=10)
    logger.info("Run %s: %s/%s running=%d finished=%d", run_id, step, substep, running, finished)


def primer_run(run_id: str) -> bool:
    settings = Settings.from_env()
    run_dir = settings.runs_dir / run_id
    params = RunParameters.from_yaml(run_dir / "params.txt")

    def report(step: str, running: int, finished: int) -> None:
        update_status(run_id, "PRIMEval", step, running, finished)

    Pipeline(run_dir, params, settings, report).run()
    return True


def upload_results(run_id: str) -> bool:
    update_status(run_id, "Upload", "Queued", 0, 1)
    update_status(run_id, "Upload", "Upload", 1, 0)
    output = Settings.from_env().runs_dir / run_id / "output"
    fields = _upload_fields(output) | {"runid": run_id}
    try:
        response = urllib3.PoolManager().request(
            "POST", f"{ServerSettings.from_env().upload_url}/{run_id}", fields=fields
        )
        accepted = response.json()["upload_is_valid"] is not False
    except urllib3.exceptions.HTTPError, ValueError, KeyError, TypeError:
        logger.exception("Upload of run %s failed", run_id)
        accepted = False
    update_status(run_id, "Upload", "Upload", 0, int(accepted))
    return accepted


def _upload_fields(output: Path) -> dict[str, str | tuple[str, bytes]]:
    files = {
        "hits": "all_hits.csv",
        "results_all": "results.csv",
        "results_wob": "results_wobbled.csv",
    }
    if (output / "results_dimers.xlsx").is_file():
        files["results_dimer"] = "results_dimers.xlsx"
    return {field: (name, (output / name).read_bytes()) for field, name in files.items()}
