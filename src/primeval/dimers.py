"""Cross dimer and hairpin checks, reported as an Excel workbook."""

from collections.abc import Iterable
from functools import partial
from itertools import chain, combinations
from pathlib import Path

import pandas as pd

from primeval.parallel import parallel_map
from primeval.params import ThermoConditions
from primeval.sequences import Packages
from primeval.thermo import cross_dimer, hairpin

_MAX_SHEET_NAME = 31  # Excel limit

type Sheet = tuple[str, pd.DataFrame]


def cross_dimer_sheets(
    packages: Packages, conditions: ThermoConditions, threads: int
) -> list[Sheet]:
    """Return one primer x primer matrix of dG values per package."""
    sheets = []
    for package, oligos in packages.items():
        pairs = list(chain(((name, name) for name in oligos), combinations(oligos, 2)))
        check = partial(_check_pair, oligos, conditions)
        rows = parallel_map(check, pairs, threads)
        dimers = pd.DataFrame(rows, columns=["Primer1", "Primer2", "dG"])
        sheets.append((f"CD_{package}", _dimer_matrix(dimers)))
    return sheets


def _check_pair(
    oligos: dict[str, str], conditions: ThermoConditions, pair: tuple[str, str]
) -> tuple[str, str, str]:
    primer1, primer2 = pair
    dg, _ = cross_dimer(oligos[primer1], oligos[primer2], conditions)
    return primer1, primer2, dg


def _dimer_matrix(dimers: pd.DataFrame) -> pd.DataFrame:
    """Keep the most stable dimer of each set of variants and pivot primer against primer."""
    dimers = dimers.assign(dG=pd.to_numeric(dimers["dG"]))
    wobbled = dimers["Primer1"].str.contains("_mut") | dimers["Primer2"].str.contains("_mut")
    # Only the first digit is removed, so variants 10 and up stay separate (_mut12 -> 2).
    variants = dimers[wobbled].replace(r"_mut[0-9]", "", regex=True)
    strongest = variants.groupby(["Primer1", "Primer2"])["dG"].min().reset_index()
    combined = pd.concat([strongest, dimers[~wobbled]], ignore_index=True)

    matrix = combined.pivot_table(values="dG", index="Primer1", columns="Primer2").reset_index()
    # Most complete rows and columns first.
    row_order = matrix.count(axis=1).sort_values(ascending=False, kind="stable").index
    matrix = matrix.loc[row_order]
    column_order = matrix.count().sort_values(ascending=False, kind="stable").index
    return matrix[column_order]


def hairpin_sheets(packages: Packages, conditions: ThermoConditions, threads: int) -> list[Sheet]:
    sheets = []
    for package, oligos in packages.items():
        results = parallel_map(
            partial(hairpin, conditions=conditions), list(oligos.values()), threads
        )
        rows = [(package, name, *result) for name, result in zip(oligos, results, strict=True)]
        table = pd.DataFrame(rows, columns=["Package", "Oligo", "dG", "Tm"])
        sheets.append((f"HP_{package}", table))
    return sheets


def write_workbook(path: Path, sheets: Iterable[Sheet]) -> None:
    with pd.ExcelWriter(path, engine="xlsxwriter") as writer:
        for name, table in sheets:
            table.to_excel(writer, sheet_name=name[:_MAX_SHEET_NAME])
