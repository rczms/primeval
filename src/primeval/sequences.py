"""Oligo and contig import, naming conventions and sequence lookups.

The names built here are taken apart again further down the pipeline:

* oligo ID:   ``<package>^<name>[_mut<N>][_probe]``
* contig ID:  ``<fasta basename>__contigname__<original id>``
"""

import logging
import re
import subprocess
from dataclasses import dataclass
from itertools import product
from pathlib import Path

from Bio import SeqIO
from Bio.Data import IUPACData
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from primeval.external import run_tool

logger = logging.getLogger(__name__)

CONTIG_SEPARATOR = "__contigname__"
PROBE_SUFFIX = "_probe"

_DISALLOWED_NAME_CHARS = re.compile(r"[^0-9a-zA-Z()'_\+-]+")
_AMBIGUOUS_BASES = re.compile(r"[MRWSYKVHDBN]")

# package name -> oligo name -> sequence
type Packages = dict[str, dict[str, str]]


@dataclass(frozen=True, slots=True)
class OligoSet:
    packages: Packages
    records: list[SeqRecord]


def is_probe(oligo_id: str) -> bool:
    return oligo_id.endswith(PROBE_SUFFIX)


def strip_probe_suffix(name: str) -> str:
    return name.rsplit(PROBE_SUFFIX, 1)[0]


def variant_base_name(name: str) -> str:
    """Return the probe name without variant number, e.g. ``x`` for ``x_mut3_probe``."""
    return re.sub(r"_mut[0-9]+$", "", strip_probe_suffix(name))


def reverse_complement(sequence: str) -> str:
    return str(Seq(sequence).reverse_complement())


def expand_ambiguous_dna(sequence: str) -> list[str]:
    """Return every concrete sequence described by an IUPAC sequence."""
    values = IUPACData.ambiguous_dna_values
    return ["".join(bases) for bases in product(*(values[base] for base in sequence))]


def mismatch_visualization(seq_a: str, seq_b: str) -> str:
    """Show matches as ``=`` and mismatches as ``(a/b)``."""
    if len(seq_a) != len(seq_b):
        return "Error"
    return "".join(
        "=" if a == b else f"({a}/{b})" for a, b in zip(seq_a.upper(), seq_b.upper(), strict=True)
    )


def load_oligos(folder: Path, *, probes: bool) -> OligoSet:
    """Load all packages (one FASTA file each), expanding degenerate oligos."""
    suffix = PROBE_SUFFIX if probes else ""
    packages: Packages = {}
    records: list[SeqRecord] = []
    for path in sorted(folder.glob("*.fasta")):
        package = path.name.rsplit(".fasta", 1)[0]
        oligos = packages[package] = {}
        for entry in SeqIO.parse(path, "fasta"):
            name = _DISALLOWED_NAME_CHARS.sub("_", entry.description)
            sequence = str(entry.seq)
            if _AMBIGUOUS_BASES.search(sequence):
                variants = {
                    f"{name}_mut{number}": variant
                    for number, variant in enumerate(expand_ambiguous_dna(sequence), start=1)
                }
            else:
                variants = {name: sequence}
            if duplicates := oligos.keys() & variants.keys():
                raise ValueError(f"Duplicate oligo names in {path.name}: {sorted(duplicates)}")
            oligos.update(variants)
            records.extend(
                SeqRecord(Seq(variant), id=f"{package}^{variant_name}{suffix}", description="")
                for variant_name, variant in variants.items()
            )
    return OligoSet(packages, records)


def contig_records(path: Path) -> list[SeqRecord]:
    """Read a FASTA file, prefixing every contig ID with the file name."""
    base_name = path.name.replace(".fasta", "")
    return [
        SeqRecord(entry.seq, id=f"{base_name}{CONTIG_SEPARATOR}{entry.id}", description="")
        for entry in SeqIO.parse(path, "fasta")
    ]


@dataclass(frozen=True, slots=True)
class ContigStore:
    """Random access to the merged contigs, falling back to the prebuilt genomes."""

    samtools: str
    contigs: Path
    prebuilt_genomes: Path

    def index(self) -> None:
        run_tool([self.samtools, "faidx", self.contigs])

    def fetch(self, contig: str, start: int, end: int, strand: int = 1) -> str:
        genome = self.prebuilt_genomes / f"{contig.split(CONTIG_SEPARATOR, 1)[0]}.fasta"
        region = f"{contig}:{start}-{end}"
        for path in (self.contigs, genome):
            result = subprocess.run(
                [self.samtools, "faidx", path, region],
                capture_output=True,
                text=True,
                check=False,
            )
            _, separator, body = result.stdout.partition("\n")
            if result.returncode == 0 and separator:
                sequence = body.replace("\n", "").replace("\r", "").upper()
                return sequence if strand == 1 else reverse_complement(sequence)
        raise RuntimeError(f"Failed retrieving {region}: {result.stderr.strip()}")
