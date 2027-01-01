"""Scientific parameters of a single run."""

from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Any, Self

import yaml


class Method(StrEnum):
    BLAST = "blast"
    BOWTIE = "bowtie"
    AHO_CORASICK = "aho-corasick"


@dataclass(frozen=True, slots=True)
class ThermoConditions:
    """Reaction conditions: cations and dNTPs in mM, oligo in nM, temperature in deg C."""

    monovalent_cations: float
    divalent_cations: float
    dntps: float
    concentration: float
    annealing_temp: float


@dataclass(frozen=True, slots=True)
class RunParameters:
    method: Method
    max_primer_mismatches: int
    max_probe_mismatches: int
    max_product_size: int
    primer_conditions: ThermoConditions
    probe_conditions: ThermoConditions
    cross_check: bool = False
    probes_only: bool = False
    dimer_check: bool = False
    dbs: tuple[str, ...] = ()

    @property
    def max_mismatches(self) -> int:
        return max(self.max_primer_mismatches, self.max_probe_mismatches)

    @classmethod
    def from_yaml(cls, path: Path) -> Self:
        """Read the ``params.txt`` that the web frontend ships with every run."""
        return cls.from_mapping(yaml.safe_load(path.read_text()))

    @classmethod
    def from_mapping(cls, raw: dict[str, Any]) -> Self:
        def conditions(oligo: str) -> ThermoConditions:
            return ThermoConditions(
                monovalent_cations=float(raw[f"{oligo}MonovalentCations"]),
                divalent_cations=float(raw[f"{oligo}DivalentCations"]),
                dntps=float(raw[f"{oligo}DNTPs"]),
                concentration=float(raw[f"{oligo}Concentration"]),
                annealing_temp=float(raw[f"{oligo}AnnealingTemp"]),
            )

        # The frontend sends flags as the string "True"; nothing else counts as true.
        return cls(
            method=Method(raw["method"]),
            max_primer_mismatches=int(raw["primerMismatchesTotal"]),
            max_probe_mismatches=int(raw["probeMismatchesTotal"]),
            max_product_size=int(raw["productLength"]),
            primer_conditions=conditions("primer"),
            probe_conditions=conditions("probe"),
            cross_check=raw["crossCheck"] == "True",
            probes_only=raw["checkProbesOnly"] == "True",
            dimer_check=raw["dimerCheck"] == "True",
            dbs=tuple(str(raw["dbs"]).split(",")),
        )
