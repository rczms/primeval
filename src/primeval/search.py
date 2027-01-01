"""The three interchangeable search methods, all producing :class:`Alignment` rows."""

import csv
from collections import defaultdict
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from functools import partial
from itertools import combinations, product
from pathlib import Path
from typing import NamedTuple

import ahocorasick
from Bio import SeqIO

from primeval.external import run_tool
from primeval.parallel import parallel_map
from primeval.params import RunParameters
from primeval.sequences import is_probe, reverse_complement
from primeval.settings import Tools


class Alignment(NamedTuple):
    """One oligo/contig alignment, in the column order of the BLAST tabular output."""

    qseqid: str
    sseqid: str
    nident: int
    qlen: int
    length: int
    mismatch: int
    qstart: int
    qend: int
    sstart: int
    sseq: str
    sstrand: str
    send: int


BLAST_OUTPUT_FORMAT = "6 " + " ".join(Alignment._fields)


@dataclass(frozen=True, slots=True)
class Stringency:
    """Aligner settings derived from the number of allowed mismatches."""

    bowtie_max_quality_sum: int
    blast_query_coverage: int
    blast_percent_identity: int
    bowtie_seed_length: int = 5

    @classmethod
    def for_mismatches(cls, mismatches: int) -> Stringency:
        match mismatches:
            case 0:
                return cls(10, 100, 100)
            case 1:
                return cls(40, 90, 90)
            case 2:
                return cls(70, 85, 85)
            case _:
                return cls(100, 80, 80)


# --- BLAST -------------------------------------------------------------------------------


def create_blast_db(tools: Tools, contigs: Path, database: Path) -> None:
    run_tool([tools.makeblastdb, "-in", contigs, "-dbtype", "nucl", "-out", database])


def run_blast(
    tools: Tools, database: Path, oligos: Path, output: Path, params: RunParameters, threads: int
) -> None:
    stringency = Stringency.for_mismatches(params.max_mismatches)
    run_tool(
        [
            tools.blastn,
            *("-db", database),
            *("-query", oligos),
            *("-out", output),
            *("-outfmt", BLAST_OUTPUT_FORMAT),
            *("-num_threads", str(threads)),
            *("-evalue", "200000"),
            *("-qcov_hsp_perc", str(stringency.blast_query_coverage)),
            *("-perc_identity", str(stringency.blast_percent_identity)),
            *("-max_target_seqs", "2000000"),
            *("-word_size", "4"),
            "-ungapped",
        ]
    )


def parse_blast(output: Path) -> list[Alignment]:
    with output.open(newline="") as handle:
        return [
            Alignment(
                qseqid=row[0],
                sseqid=row[1],
                nident=int(row[2]),
                qlen=int(row[3]),
                length=int(row[4]),
                mismatch=int(row[5]),
                qstart=int(row[6]),
                qend=int(row[7]),
                sstart=int(row[8]),
                sseq=row[9],
                sstrand=row[10],
                send=int(row[11]),
            )
            for row in csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        ]


# --- Bowtie ------------------------------------------------------------------------------


def create_bowtie_index(
    tools: Tools, contigs: Path, index: Path, threads: int, *, no_reference: bool = False
) -> None:
    flags = ["-r"] if no_reference else []
    run_tool([tools.bowtie_build, "--threads", str(threads), *flags, "-f", contigs, index])


def run_bowtie(
    tools: Tools, index: Path, oligos: Path, output: Path, params: RunParameters, threads: int
) -> None:
    """Align against one index and append the hits to ``output``."""
    stringency = Stringency.for_mismatches(params.max_mismatches)
    partial_output = output.with_suffix(".part")
    run_tool(
        [
            tools.bowtie,
            "-f",
            "-a",
            *("-p", str(threads)),
            *("-n", str(params.max_mismatches)),
            *("-l", str(stringency.bowtie_seed_length)),
            *("-e", str(stringency.bowtie_max_quality_sum)),
            index,
            oligos,
            partial_output,
        ]
    )
    with output.open("a") as handle:
        handle.write(partial_output.read_text())


def parse_bowtie(output: Path, params: RunParameters) -> list[Alignment]:
    with output.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        alignments = (_bowtie_to_alignment(row, params) for row in rows)
        return [alignment for alignment in alignments if alignment is not None]


def _bowtie_to_alignment(row: list[str], params: RunParameters) -> Alignment | None:
    oligo_id, strand, contig, offset, read = row[:5]
    mismatches = row[7]
    mismatch_count = mismatches.count(":")
    limit = params.max_probe_mismatches if is_probe(oligo_id) else params.max_primer_mismatches
    if mismatch_count > limit:
        return None

    length = len(read)
    leftmost = int(offset) + 1
    rightmost = leftmost + length - 1
    forward = strand == "+"
    return Alignment(
        qseqid=oligo_id,
        sseqid=contig,
        nident=length - mismatch_count,
        qlen=length,
        length=length,
        mismatch=mismatch_count,
        qstart=1,
        qend=length,
        sstart=leftmost if forward else rightmost,
        sseq=_resolve_bowtie_mismatches(read, mismatches, forward=forward),
        sstrand="plus" if forward else "minus",
        send=rightmost if forward else leftmost,
    )


def _resolve_bowtie_mismatches(read: str, mismatches: str, *, forward: bool) -> str:
    """Rebuild the contig sequence from the read and ``offset:reference>read`` entries."""
    sequence = list(read if forward else reverse_complement(read))
    for mismatch in filter(None, mismatches.split(",")):
        position, bases = mismatch.split(":", 1)
        sequence[int(position)] = bases[0] if forward else reverse_complement(bases[0])
    return "".join(sequence)


# --- Aho-Corasick ------------------------------------------------------------------------


def mismatch_variants(sequence: str, mismatches: int) -> Iterator[str]:
    """Yield every sequence with exactly ``mismatches`` substitutions."""
    for positions in combinations(range(len(sequence)), mismatches):
        for bases in product("ACGT", repeat=mismatches):
            if any(sequence[i] == base for i, base in zip(positions, bases, strict=True)):
                continue
            variant = list(sequence)
            for i, base in zip(positions, bases, strict=True):
                variant[i] = base
            yield "".join(variant)


def build_automaton(oligos: Mapping[str, str], params: RunParameters) -> ahocorasick.Automaton:
    """Index all oligos with all their mismatch variants on both strands.

    Each word maps to every (oligo ID, strand) it may stem from, as similar oligos share variants.
    """
    words: defaultdict[str, list[tuple[str, str]]] = defaultdict(list)
    for oligo_id, sequence in oligos.items():
        probe = is_probe(oligo_id)
        limit = params.max_probe_mismatches if probe else params.max_primer_mismatches
        forward = sequence.upper()
        for strand, target in (("plus", forward), ("minus", reverse_complement(forward))):
            for mismatches in range(limit + 1):
                for variant in mismatch_variants(target, mismatches):
                    words[variant].append((oligo_id, strand))
    automaton = ahocorasick.Automaton()
    for word, sources in words.items():
        automaton.add_word(word, (len(word), sources))
    automaton.make_automaton()
    return automaton


def search_automaton(
    automaton: ahocorasick.Automaton, oligos: Mapping[str, str], contigs: Path, threads: int
) -> list[Alignment]:
    haystacks = [(entry.id, str(entry.seq).upper()) for entry in SeqIO.parse(contigs, "fasta")]
    search = partial(_search_contig, automaton, oligos)
    alignments = [hit for hits in parallel_map(search, haystacks, threads) for hit in hits]
    return sorted(alignments, key=lambda hit: (hit.qseqid, str(hit.mismatch)))


def _search_contig(
    automaton: ahocorasick.Automaton, oligos: Mapping[str, str], haystack: tuple[str, str]
) -> list[Alignment]:
    contig, sequence = haystack
    alignments = []
    for last_index, (length, sources) in automaton.iter(sequence):
        leftmost, rightmost = last_index - length + 2, last_index + 1
        target = sequence[leftmost - 1 : rightmost]
        for oligo_id, strand in sources:
            forward = strand == "plus"
            hit = target if forward else reverse_complement(target)
            mismatches = sum(a != b for a, b in zip(hit, oligos[oligo_id].upper(), strict=True))
            alignments.append(
                Alignment(
                    qseqid=oligo_id,
                    sseqid=contig,
                    nident=length - mismatches,
                    qlen=length,
                    length=length,
                    mismatch=mismatches,
                    qstart=1,
                    qend=length,
                    sstart=leftmost if forward else rightmost,
                    sseq=hit,
                    sstrand=strand,
                    send=rightmost if forward else leftmost,
                )
            )
    return alignments
