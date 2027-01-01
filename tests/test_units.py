from pathlib import Path
from typing import Any

import pytest

from primeval.cli import build_parser
from primeval.params import Method, RunParameters
from primeval.search import build_automaton, mismatch_variants, parse_bowtie, search_automaton
from primeval.sequences import (
    expand_ambiguous_dna,
    load_oligos,
    mismatch_visualization,
    variant_base_name,
)
from primeval.settings import ServerSettings, Settings
from primeval.thermo import NOT_AVAILABLE, binding

RAW_PARAMS: dict[str, Any] = {
    "method": "bowtie",
    "primerMismatchesTotal": 1,
    "probeMismatchesTotal": "2",
    "productLength": 500,
    "crossCheck": "True",
    "checkProbesOnly": "False",
    "dimerCheck": True,
    "dbs": "a,b",
    **{
        f"{oligo}{name}": value
        for oligo in ("primer", "probe")
        for name, value in {
            "MonovalentCations": 50,
            "DivalentCations": 1.5,
            "DNTPs": 1.75,
            "Concentration": 300,
            "AnnealingTemp": 25,
        }.items()
    },
}


def test_expand_ambiguous_dna() -> None:
    assert expand_ambiguous_dna("ARY") == ["AAC", "AAT", "AGC", "AGT"]


def test_mismatch_visualization() -> None:
    assert mismatch_visualization("ACGT", "AcTT") == "==(G/T)="
    assert mismatch_visualization("ACG", "AC") == "Error"


def test_mismatch_variants() -> None:
    assert list(mismatch_variants("AC", 0)) == ["AC"]
    assert sorted(mismatch_variants("AC", 1)) == ["AA", "AG", "AT", "CC", "GC", "TC"]


def test_only_the_string_true_enables_flags() -> None:
    params = RunParameters.from_mapping(RAW_PARAMS)
    assert params.method is Method.BOWTIE
    assert params.cross_check
    assert not params.probes_only
    assert not params.dimer_check  # YAML boolean, as in the original
    assert params.max_mismatches == 2
    assert params.dbs == ("a", "b")


def test_unknown_method_is_rejected() -> None:
    with pytest.raises(ValueError, match="blat"):
        RunParameters.from_mapping(RAW_PARAMS | {"method": "blat"})


def test_bowtie_minus_strand_mismatch(tmp_path: Path) -> None:
    output = tmp_path / "bowtie.txt"
    output.write_text("p^x\t-\ts__contigname__c\t9\tACGT\tIIII\t0\t1:A>G\n")
    (hit,) = parse_bowtie(output, RunParameters.from_mapping(RAW_PARAMS))
    # Oligo is ACGT (reverse complement of the read); offset 1 counts from its 5' end.
    assert (hit.sseq, hit.sstart, hit.send, hit.sstrand) == ("ATGT", 13, 10, "minus")


def test_invalid_sequence_has_no_melting_temperature() -> None:
    conditions = RunParameters.from_mapping(RAW_PARAMS).primer_conditions
    assert binding("A" * 61, "T" * 61, conditions) == (NOT_AVAILABLE, NOT_AVAILABLE)


def test_settings_from_env(tmp_path: Path) -> None:
    settings = Settings.from_env(
        {
            "PRIMEVAL_WORKDIR": str(tmp_path),
            "PRIMEVAL_THREADS": "3",
            "PRIMEVAL_PREBUILT_DBS": "a, b,",
            "PRIMEVAL_BLASTN": "/opt/blastn",
        }
    )
    assert settings.runs_dir == tmp_path.resolve() / "runs"
    assert settings.threads == 3
    assert settings.prebuilt_dbs == ("a", "b")
    assert settings.tools.blastn == "/opt/blastn"


def test_missing_server_settings_are_named() -> None:
    with pytest.raises(ValueError, match="PRIMEVAL_UPLOAD_URL"):
        ServerSettings.from_env({"PRIMEVAL_API_KEY": "k"})


def test_cli_defaults() -> None:
    options = build_parser().parse_args(["run"])
    assert (options.method, options.run_id) == ("blast", "999")
    assert (options.probe_concentration, options.probe_annealing_temp) == (300, 25)


def test_duplicate_oligo_names_are_rejected(tmp_path: Path) -> None:
    (tmp_path / "pkg.fasta").write_text(">a 1\nACGT\n>a/1\nTTTT\n")
    with pytest.raises(ValueError, match="a_1"):
        load_oligos(tmp_path, probes=False)


def test_automaton_reports_all_oligos_sharing_a_word(tmp_path: Path) -> None:
    contigs = tmp_path / "contigs.fasta"
    contigs.write_text(">c\nTTTTACCGATTTT\n")
    oligos = {"p^a": "ACCGA", "p^same": "ACCGA", "p^similar": "ACCGT", "p^reverse": "TCGGT"}
    params = RunParameters.from_mapping(RAW_PARAMS)
    hits = search_automaton(build_automaton(oligos, params), oligos, contigs, 1)
    assert {(hit.qseqid, hit.sstrand, hit.mismatch) for hit in hits if hit.mismatch < 2} >= {
        ("p^a", "plus", 0),
        ("p^same", "plus", 0),
        ("p^similar", "plus", 1),
        ("p^reverse", "minus", 0),
    }


def test_variant_base_name() -> None:
    assert variant_base_name("x_mut12_probe") == variant_base_name("x_mut3_probe") == "x"
    assert variant_base_name("x_mutant_probe") == "x_mutant"
