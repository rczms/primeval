from primeval.dimers import cross_dimer_sheets
from primeval.params import ThermoConditions
from primeval.sequences import expand_ambiguous_dna


def test_all_variants_of_a_primer_are_merged() -> None:
    variants = expand_ambiguous_dna("ACGTNNACGTTGCAACGT")  # 16 variants
    oligos = {f"wob_mut{number}": variant for number, variant in enumerate(variants, start=1)}
    conditions = ThermoConditions(50, 1.5, 1.75, 300, 25)
    ((name, matrix),) = cross_dimer_sheets(
        {"pkg": oligos | {"plain": "TTGACCATGACCATTGAC"}}, conditions, 1
    )
    assert name == "CD_pkg"
    assert sorted(matrix["Primer1"]) == ["plain", "wob"]
    assert set(matrix.columns) == {"Primer1", "plain", "wob"}
