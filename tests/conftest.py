import json
import os
import shutil
from pathlib import Path
from typing import Any

import pytest

from primeval.index_builder import build_indexes
from primeval.params import Method, RunParameters, ThermoConditions
from primeval.pipeline import Pipeline
from primeval.settings import Settings

DATA = Path(__file__).parent / "data"
GOLDEN = Path(__file__).parent / "golden"
SCENARIOS: dict[str, dict[str, Any]] = json.loads((DATA / "scenarios.json").read_text())
TOOLS = ("makeblastdb", "blastn", "bowtie", "bowtie-build", "samtools")

type Event = tuple[str, int, int]


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    missing = [tool for tool in TOOLS if shutil.which(tool) is None]
    if not missing:
        return
    if os.environ.get("PRIMEVAL_REQUIRE_TOOLS"):
        raise pytest.UsageError(f"Missing external tools: {missing}")
    skip = pytest.mark.skip(reason=f"external tools not installed: {', '.join(missing)}")
    for item in items:
        if "tools" in item.keywords:
            item.add_marker(skip)


def run_scenario(name: str, workdir: Path, threads: int = 1) -> tuple[Path, list[Event]]:
    """Run one scenario on the fixture data and return its output folder and status events."""
    scenario = SCENARIOS[name]
    conditions = ThermoConditions(50, 1.5, 1.75, 300, 25)
    params = RunParameters(
        method=Method(scenario["method"]),
        max_primer_mismatches=scenario["pm"],
        max_probe_mismatches=scenario["bm"],
        max_product_size=scenario.get("size", 1000),
        primer_conditions=conditions,
        probe_conditions=conditions,
        cross_check=scenario.get("cross") == "True",
        probes_only=scenario.get("probes_only") == "True",
        dimer_check=scenario.get("dimer") == "True",
        dbs=tuple(scenario.get("dbs", "").split(",")),
    )
    settings = Settings(workdir=workdir, threads=threads, prebuilt_dbs=("genomeX",))
    if params.dbs != ("",):
        shutil.copytree(DATA / "prebuilt_input", settings.prebuilt_dir / "input")
        build_indexes(settings)
    run_dir = settings.runs_dir / "1"
    shutil.copytree(DATA / "input", run_dir / "input")
    events: list[Event] = []
    Pipeline(run_dir, params, settings, lambda *event: events.append(event)).run()
    return run_dir / "output", events
