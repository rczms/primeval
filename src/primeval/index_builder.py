"""Building prebuilt genome indexes for the Bowtie specificity check."""

import logging

from Bio import SeqIO

from primeval.search import create_bowtie_index
from primeval.sequences import ContigStore, contig_records
from primeval.settings import Settings

logger = logging.getLogger(__name__)


def build_indexes(settings: Settings) -> list[str]:
    """Index every FASTA file in ``prebuilt/input`` and return the database names."""
    root = settings.prebuilt_dir
    genomes, bowtie = root / "genomes", root / "bowtie"
    genomes.mkdir(parents=True, exist_ok=True)
    bowtie.mkdir(parents=True, exist_ok=True)
    names = []
    for source in sorted((root / "input").glob("*.fasta")):
        logger.info("Importing %s", source.name)
        name = source.name.replace(".fasta", "")
        genome = genomes / source.name
        SeqIO.write(contig_records(source), genome, "fasta")
        ContigStore(settings.tools.samtools, genome, genomes).index()
        create_bowtie_index(
            settings.tools, genome, bowtie / name, settings.threads, no_reference=True
        )
        names.append(name)
    return names
