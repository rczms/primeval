from typing import Any

import pandas as pd

from primeval.amplicons import RESULT_COLUMNS
from primeval.wobble import collapse_amplicons


def amplicon(**values: Any) -> dict[str, Any]:
    return dict.fromkeys(RESULT_COLUMNS, "") | {"Primer1": "fwd", "Primer2": "rev"} | values


def test_degenerate_probe_with_plain_primers_is_merged() -> None:
    primers = {"MismatchesLeft": "==(A/C)", "MismatchesRight": "==="}
    rows = [
        amplicon(
            Probe="pr_mut1", NoMismatchesProbe=0, ProbeTm=60.5, MismatchesProbe="===", **primers
        ),
        amplicon(
            Probe="pr_mut2", NoMismatchesProbe=1, ProbeTm=58.1, MismatchesProbe="=(A/G)=", **primers
        ),
        amplicon(Probe="other", NoMismatchesProbe=0, MismatchesProbe="===", **primers),
    ]
    merged = collapse_amplicons(pd.DataFrame(rows, columns=RESULT_COLUMNS, dtype=object))
    assert list(merged["Probe"]) == ["other", "pr"]
    row = merged.iloc[1]
    assert (row["NoMismatchesProbe"], row["ProbeTm"]) == ("0-1", "58.1-60.5")
    assert row["MismatchesProbe"] == ""
    # The primers are the same for both variants, so their mismatches stay visible.
    assert (row["MismatchesLeft"], row["MismatchesRight"]) == ("==(A/C)", "===")
