"""The PRIMEval pipeline: import, search, normalise, pair, collapse."""

import logging
import shutil
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from primeval import search
from primeval.amplicons import find_amplicons, probe_table
from primeval.dimers import cross_dimer_sheets, hairpin_sheets, write_workbook
from primeval.hits import Hit, find_hits, hits_table
from primeval.params import Method, RunParameters
from primeval.search import Alignment
from primeval.sequences import ContigStore, OligoSet, contig_records, load_oligos
from primeval.settings import Settings
from primeval.wobble import collapse_amplicons, collapse_probes

logger = logging.getLogger(__name__)

# Called as report(step, running, finished); step names are part of the frontend protocol.
type Reporter = Callable[[str, int, int], None]


def log_progress(step: str, running: int, finished: int) -> None:
    if running:
        logger.info("%s ...", step)
    elif finished:
        logger.info("%s done", step)


class Pipeline:
    def __init__(
        self,
        run_dir: Path,
        params: RunParameters,
        settings: Settings,
        report: Reporter = log_progress,
    ) -> None:
        self.params = params
        self.settings = settings
        self.report = report
        self.input_dir = run_dir / "input"
        self.output_dir = run_dir / "output"
        self.tmp_dir = run_dir / "tmp"
        self.oligo_file = self.output_dir / "oligos.fasta"
        self.contigs = ContigStore(
            samtools=settings.tools.samtools,
            contigs=self.tmp_dir / "merged_contigs.fasta",
            prebuilt_genomes=settings.prebuilt_dir / "genomes",
        )
        self.primers = OligoSet({}, [])
        self.probes = OligoSet({}, [])
        self.oligos: dict[str, str] = {}

    @contextmanager
    def _step(self, name: str) -> Iterator[None]:
        self.report(name, 1, 0)
        yield
        self.report(name, 0, 1)

    def run(self) -> None:
        self._prepare_folders()
        self.report("PreparingFolders", 0, 1)
        with self._step("ImportingSequences"):
            self._import_sequences()
        if self.params.dimer_check:
            with self._step("DimerCheck"):
                self._check_dimers()
        alignments = self._search()
        with self._step("SplittingOutputFiles"):
            pass  # Kept for the frontend; work is split up by the process pool.
        with self._step("ProcessingOutputFiles"):
            hits = find_hits(
                alignments, self.oligos, self.contigs, self.params, self.settings.threads
            )
            self._write_csv(hits_table(hits), "all_hits.csv")
        if self.params.probes_only:
            with self._step("ProcessingProbesOnly"):
                probes = probe_table(hits, self.oligos)
                self._write_csv(probes, "results.csv")
                self._write_csv(collapse_probes(probes), "results_wobbled.csv")
        else:
            self._process_amplicons(hits)

    def _prepare_folders(self) -> None:
        for folder in (self.output_dir, self.tmp_dir):
            if folder.exists():
                shutil.rmtree(folder)
            folder.mkdir(parents=True)

    def _import_sequences(self) -> None:
        if not self.params.probes_only:
            self.primers = load_oligos(self.input_dir / "primers", probes=False)
        self.probes = load_oligos(self.input_dir / "probes", probes=True)
        records = self.primers.records + self.probes.records
        self.oligos = {str(record.id): str(record.seq) for record in records}
        SeqIO.write(records, self.oligo_file, "fasta")

        contigs = [
            record
            for path in sorted((self.input_dir / "contigs").glob("*.fasta"))
            for record in contig_records(path)
        ]
        SeqIO.write(contigs, self.contigs.contigs, "fasta")
        self.contigs.index()

    def _check_dimers(self) -> None:
        params, threads = self.params, self.settings.threads
        write_workbook(
            self.output_dir / "results_dimers.xlsx",
            [
                *cross_dimer_sheets(self.primers.packages, params.primer_conditions, threads),
                *hairpin_sheets(self.primers.packages, params.primer_conditions, threads),
                *hairpin_sheets(self.probes.packages, params.probe_conditions, threads),
            ],
        )

    def _search(self) -> list[Alignment]:
        match self.params.method:
            case Method.BLAST:
                return self._search_blast()
            case Method.BOWTIE:
                return self._search_bowtie()
            case Method.AHO_CORASICK:
                return self._search_aho_corasick()

    def _search_blast(self) -> list[Alignment]:
        tools = self.settings.tools
        database = self.tmp_dir / "blastdb" / "user_db"
        output = self.tmp_dir / "blast_results.txt"
        with self._step("CreatingBLASTDB"):
            search.create_blast_db(tools, self.contigs.contigs, database)
        with self._step("RunningBLAST"):
            search.run_blast(
                tools, database, self.oligo_file, output, self.params, self.settings.threads
            )
        return search.parse_blast(output)

    def _search_bowtie(self) -> list[Alignment]:
        tools, threads = self.settings.tools, self.settings.threads
        index = self.tmp_dir / "bowtie_index" / "bindex"
        index.parent.mkdir()
        output = self.tmp_dir / "bowtie_results.txt"
        with self._step("CreatingBowtieIndex"):
            search.create_bowtie_index(tools, self.contigs.contigs, index, threads)
        with self._step("RunningBowtie"):
            indexes = [self.settings.prebuilt_dir / "bowtie" / db for db in self._requested_dbs()]
            if self.contigs.contigs.stat().st_size > 0:
                indexes.insert(0, index)
            for path in indexes:
                search.run_bowtie(tools, path, self.oligo_file, output, self.params, threads)
        with self._step("ConvertingBowtieHits"):
            return search.parse_bowtie(output, self.params)

    def _requested_dbs(self) -> list[str]:
        requested = [db for db in self.params.dbs if db]
        if unknown := set(requested) - set(self.settings.prebuilt_dbs):
            logger.warning("Ignoring unknown prebuilt databases: %s", sorted(unknown))
        return [db for db in requested if db in self.settings.prebuilt_dbs]

    def _search_aho_corasick(self) -> list[Alignment]:
        with self._step("AddOligosToAhoCorasickAutomaton"):
            automaton = search.build_automaton(self.oligos, self.params)
        with self._step("RunningAhoCorasickStringSearch"):
            return search.search_automaton(
                automaton, self.oligos, self.contigs.contigs, self.settings.threads
            )

    def _process_amplicons(self, hits: list[Hit]) -> None:
        with self._step("ProcessingHits"):
            results = find_amplicons(
                hits, self.oligos, self.contigs, self.params, self.settings.threads
            )
        with self._step("SaveAllResults"):
            self._write_csv(results, "results.csv")
        with self._step("ParseWobbledResults"):
            wobbled = collapse_amplicons(results)
        with self._step("SaveWobbledResults"):
            self._write_csv(wobbled, "results_wobbled.csv")
        with self._step("CleanUpFolders"):
            shutil.rmtree(self.tmp_dir)
        self.report("Run", 0, 1)

    def _write_csv(self, table: pd.DataFrame, name: str) -> None:
        table.to_csv(self.output_dir / name, index=False, sep=";")
