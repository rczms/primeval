"""Merging the expanded variants of degenerate ("wobbled") oligos back into single rows."""

from collections.abc import Sequence
from typing import Any

import pandas as pd

_AMPLICON_KEY = [
    "Sequence", "Contig", "Primer1", "Primer2", "Probe",
    "Primer1Package", "Primer2Package", "ProbePackage",
    "StartPos1", "EndPos1", "StartPos2", "EndPos2", "StartPos3", "EndPos3",
    "ProductSize", "Comment", "Product",
]  # fmt: skip
_AMPLICON_RANGES = [
    "NoMismatchesLeft", "NoMismatchesRight", "NoMismatchesProbe",
    "Primer1Tm", "Primer2Tm", "ProbeTm", "Primer1dG", "Primer2dG", "ProbedG", "ProductTm",
]  # fmt: skip
_PROBE_KEY = ["Sequence", "Contig", "Probe", "ProbePackage", "StartPos", "EndPos", "HitSequence"]
_PROBE_RANGES = ["NoMismatchesProbe", "Tm", "dG"]


def collapse_amplicons(results: pd.DataFrame) -> pd.DataFrame:
    return _collapse(
        results,
        oligo_columns=["Primer1", "Primer2", "Probe"],
        key=_AMPLICON_KEY,
        ranges=_AMPLICON_RANGES,
        cleared=[["MismatchesLeft", "MismatchesRight"], ["MismatchesProbe"]],
    )


def collapse_probes(results: pd.DataFrame) -> pd.DataFrame:
    return _collapse(
        results,
        oligo_columns=["Probe"],
        key=_PROBE_KEY,
        ranges=_PROBE_RANGES,
        cleared=[["MismatchesProbe"]],
    )


def _collapse(
    results: pd.DataFrame,
    *,
    oligo_columns: Sequence[str],
    key: list[str],
    ranges: Sequence[str],
    cleared: Sequence[Sequence[str]],
) -> pd.DataFrame:
    """Group variants binding to the same place; rows of plain oligos come first, unchanged.

    ``cleared`` lists sets of columns to empty if the variants of a group differ in any of them.
    """
    columns = list(results.columns)
    rows = results.to_dict("records")
    plain = [row for row in rows if not any("_mut" in row[name] for name in oligo_columns)]
    wobbled = [row for row in rows if any("_mut" in row[name] for name in oligo_columns)]

    groups: dict[tuple[Any, ...], list[dict[Any, Any]]] = {}
    variants = pd.DataFrame(wobbled, columns=columns, dtype=object).replace(
        r"_mut([0-9])+", "", regex=True
    )
    for row in variants.to_dict("records"):
        groups.setdefault(tuple(row[name] for name in key), []).append(row)

    collapsed = []
    for group_key in sorted(groups, key=_sort_key):
        group = groups[group_key]
        merged = dict(group[0])
        if len(group) > 1:
            merged |= {name: _value_range([row[name] for row in group]) for name in ranges}
            for names in cleared:
                if any(row[name] != group[0][name] for row in group for name in names):
                    merged |= dict.fromkeys(names, "")
        collapsed.append(merged)

    return pd.DataFrame(plain + collapsed, columns=columns, dtype=object)


def _sort_key(values: Any) -> list[tuple[bool, Any]]:
    """Order numbers before text, as columns may hold both."""
    return [(isinstance(value, str), value) for value in values]


def _value_range(values: list[Any]) -> Any:
    lowest, highest = min(values), max(values)
    return lowest if lowest == highest else f"{lowest}-{highest}"
