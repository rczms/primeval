"""Turning raw alignments into oligo hits."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import partial

import pandas as pd

from primeval.parallel import parallel_map
from primeval.params import Method, RunParameters
from primeval.search import Alignment
from primeval.sequences import (
    CONTIG_SEPARATOR,
    ContigStore,
    is_probe,
    reverse_complement,
    strip_probe_suffix,
)
from primeval.thermo import ThermoValue, binding

ALL_HITS_COLUMNS = [
    "Sequence", "Contig", "Type", "Name", "Package", "StartPos", "EndPos", "MismatchesTotal",
    "Strand", "HitSequence", "Tm", "dG",
]  # fmt: skip


@dataclass(frozen=True, slots=True)
class Hit:
    contig_id: str
    probe: bool
    name: str
    package: str
    start: int
    end: int
    mismatches: int
    strand: int
    sequence: str
    tm: ThermoValue
    dg: ThermoValue

    @property
    def oligo_id(self) -> str:
        return f"{self.package}^{self.name}"

    @property
    def sample_and_contig(self) -> tuple[str, str]:
        sample, _, contig = self.contig_id.partition(CONTIG_SEPARATOR)
        return sample, contig


def find_hits(
    alignments: Sequence[Alignment],
    oligos: Mapping[str, str],
    contigs: ContigStore,
    params: RunParameters,
    threads: int,
) -> list[Hit]:
    convert = partial(_to_hit, oligos, contigs, params)
    return [hit for hit in parallel_map(convert, alignments, threads) if hit is not None]


def _to_hit(
    oligos: Mapping[str, str], contigs: ContigStore, params: RunParameters, row: Alignment
) -> Hit | None:
    probe = is_probe(row.qseqid)
    strand = 1 if row.sstrand == "plus" else -1
    start, end = (row.sstart, row.send) if strand == 1 else (row.send, row.sstart)
    exact_positions = params.method is Method.AHO_CORASICK
    # Local alignments may miss the oligo ends; every base that is not identical counts.
    mismatches = row.mismatch if exact_positions else row.qlen - row.nident
    if mismatches > (params.max_probe_mismatches if probe else params.max_primer_mismatches):
        return None

    sequence = row.sseq
    if not exact_positions:
        missing_left, missing_right = row.qstart - 1, row.qlen - row.qend
        if strand == 1:
            start, end = start - missing_left, end + missing_right
        else:
            start, end = start - missing_right, end + missing_left
        sequence = contigs.fetch(row.sseqid, start, end, strand)

    package, name = row.qseqid.split("^", 1)
    conditions = params.probe_conditions if probe else params.primer_conditions
    tm, dg = binding(reverse_complement(oligos[row.qseqid]), sequence, conditions)
    return Hit(row.sseqid, probe, name, package, start, end, mismatches, strand, sequence, tm, dg)


def hits_table(hits: Sequence[Hit]) -> pd.DataFrame:
    rows = [
        (
            *hit.sample_and_contig,
            "Probe" if hit.probe else "Primer",
            strip_probe_suffix(hit.name),
            hit.package,
            hit.start,
            hit.end,
            hit.mismatches,
            hit.strand,
            hit.sequence,
            hit.tm,
            hit.dg,
        )
        for hit in hits
    ]
    return pd.DataFrame(rows, columns=ALL_HITS_COLUMNS, dtype=object)
