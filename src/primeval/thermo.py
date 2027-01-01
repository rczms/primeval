"""Melting temperature and free energy calculations (primer3)."""

import logging
from collections.abc import Callable
from typing import Any

import primer3

from primeval.params import ThermoConditions

logger = logging.getLogger(__name__)

NOT_AVAILABLE = "NaN"

# A rounded number, or "NaN" if primer3 rejects the input.
type ThermoValue = float | str


def _arguments(conditions: ThermoConditions) -> dict[str, float]:
    return {
        "mv_conc": conditions.monovalent_cations,
        "dv_conc": conditions.divalent_cations,
        "dntp_conc": conditions.dntps,
        "dna_conc": conditions.concentration,
    }


def _try[R](calculate: Callable[..., R], *sequences: str, **arguments: float) -> R | None:
    try:
        return calculate(*sequences, **arguments)
    except (ValueError, TypeError, RuntimeError, OSError) as error:
        logger.warning("primer3 failed for %s: %s", sequences, error)
        return None


def _duplex(seq1: str, seq2: str, conditions: ThermoConditions) -> Any:
    return _try(
        primer3.calc_heterodimer,
        seq1,
        seq2,
        **_arguments(conditions),
        temp_c=conditions.annealing_temp,
    )


def binding(seq1: str, seq2: str, conditions: ThermoConditions) -> tuple[ThermoValue, ThermoValue]:
    """Return Tm (deg C) and dG (kcal/mol) of two annealing strands."""
    result = _duplex(seq1, seq2, conditions)
    if result is None:
        return NOT_AVAILABLE, NOT_AVAILABLE
    return round(result.tm, 2), round(result.dg / 1000, 2)


def product_tm(sequence: str, conditions: ThermoConditions) -> ThermoValue:
    """Return the melting temperature of a PCR product."""
    tm = _try(primer3.calc_tm, sequence, **_arguments(conditions))
    return NOT_AVAILABLE if tm is None else round(tm, 2)


def cross_dimer(seq1: str, seq2: str, conditions: ThermoConditions) -> tuple[str, str]:
    """Return unrounded dG (cal/mol) and Tm (deg C) of a primer dimer, as text."""
    result = _duplex(seq1, seq2, conditions)
    return (NOT_AVAILABLE, NOT_AVAILABLE) if result is None else (str(result.dg), str(result.tm))


def hairpin(sequence: str, conditions: ThermoConditions) -> tuple[str, str]:
    """Return unrounded dG (cal/mol) and Tm (deg C) of an oligo hairpin, as text."""
    result = _try(
        primer3.calc_hairpin,
        sequence,
        **_arguments(conditions),
        temp_c=conditions.annealing_temp,
    )
    return (NOT_AVAILABLE, NOT_AVAILABLE) if result is None else (str(result.dg), str(result.tm))
