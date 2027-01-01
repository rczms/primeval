"""Compare against outputs of the original 2019 code run with 2019 library versions."""

import csv
import json
from pathlib import Path

import pandas as pd
import pytest
from conftest import GOLDEN, SCENARIOS, run_scenario

pytestmark = pytest.mark.tools

TABLES = ("all_hits.csv", "results.csv", "results_wobbled.csv")


def read_rows(path: Path) -> list[list[str]]:
    with path.open(newline="") as handle:
        return list(csv.reader(handle, delimiter=";"))


@pytest.mark.parametrize("name", SCENARIOS)
def test_output_matches_original(name: str, tmp_path: Path) -> None:
    output, events = run_scenario(name, tmp_path)
    golden = GOLDEN / name

    assert (output / "oligos.fasta").read_text() == (golden / "oligos.fasta").read_text()
    for table in TABLES:
        actual, expected = read_rows(output / table), read_rows(golden / table)
        if name.startswith("blast"):
            # blastn itself orders equally good hits differently since 2.9.
            actual.sort()
            expected.sort()
        assert actual == expected, table
    # Status names and their order are the protocol of the web frontend.
    assert [["PRIMEval", *event] for event in events] == json.loads(
        (golden / "events.json").read_text()
    )
    assert {path.name for path in output.iterdir()} == {path.name for path in golden.iterdir()} - {
        "events.json"
    }


@pytest.mark.parametrize("name", ["blast_mm2", "bowtie_mm2", "aho_mm2"])
def test_result_does_not_depend_on_thread_count(name: str, tmp_path: Path) -> None:
    output, _ = run_scenario(name, tmp_path, threads=3)
    for table in TABLES:
        expected = read_rows(GOLDEN / name / table)
        assert sorted(read_rows(output / table)) == sorted(expected), table


def test_dimer_workbook_matches_original(tmp_path: Path) -> None:
    output, _ = run_scenario("aho_dimer", tmp_path)
    actual = pd.read_excel(output / "results_dimers.xlsx", sheet_name=None)
    expected = pd.read_excel(GOLDEN / "aho_dimer" / "results_dimers.xlsx", sheet_name=None)
    assert list(actual) == list(expected)
    for sheet, table in expected.items():
        pd.testing.assert_frame_equal(actual[sheet], table, obj=sheet, rtol=1e-9)
