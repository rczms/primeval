import pytest

from primeval.params import ThermoConditions
from primeval.sequences import reverse_complement
from primeval.thermo import binding


@pytest.mark.parametrize(
    ("oligo", "target", "tm", "dg"),
    [
        # Perfect match: the same in all primer3-py versions checked.
        ("CCTCCCGGTCTTAGAGGGGC", "CCTCCCGGTCTTAGAGGGGC", 60.08, -26.09),
        # Mismatches whose parameters primer3-py 2.4.0 corrected; before: 49.23, 43.26, 51.24.
        ("CCAGGTGGTACATCATCCGGTGATGC", "CCAGGTGGAACATCATCCGGTGATGC", 60.68, -29.88),
        ("GGACTACCAGGGTTTCTAAT", "GGACTACCAGGGTATCTAAT", 44.6, -17.53),
        ("CCAGGTGGAACGTCATCAGGTGATGC", "CCAGGTGGAACCTCATCAGGAGATGC", 51.22, -24.02),
    ],
)
def test_binding_does_not_change_with_the_library(
    oligo: str, target: str, tm: float, dg: float
) -> None:
    conditions = ThermoConditions(50, 1.5, 1.75, 300, 25)
    assert binding(reverse_complement(oligo), target, conditions) == (tm, dg)
