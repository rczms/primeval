# PRIMEval

PRIMEval evaluates PCR primers and probes in silico. It aligns oligos to contigs or genomes, pairs primer hits into amplicons, attaches the probes binding to them and reports mismatches, melting temperatures and free energies.

It runs standalone from the command line, or as the job daemon behind a web frontend (not part of this repository).

## Citation

If you use PRIMEval in your research, please cite:

> Conzemius R, Hendling M, Pabinger S, Barišić I. PRIMEval: Optimization and screening of multiplex oligonucleotide assays. *Scientific Reports* 9, 19286 (2019). https://doi.org/10.1038/s41598-019-55883-4

### Source code at the time of publication

This repository now contains version 2, a modernized package with bug fixes. The publication describes version 1, which is preserved in commit [`c163a72`](https://github.com/rczms/primeval/tree/c163a72517bd1028cb91d55d1143e0f286be68aa) (May 2019):

```bash
git clone https://github.com/rczms/primeval.git primeval-v1
cd primeval-v1
git checkout c163a72517bd1028cb91d55d1143e0f286be68aa
```

Or [download it as a ZIP file](https://github.com/rczms/primeval/archive/c163a72517bd1028cb91d55d1143e0f286be68aa.zip).

Version 1 needs library versions from 2019 (see [Development](#development)) and the paths of the external tools filled in in `PRIMeval.py`. `PRIMeval_local.py` does not start as published, because its call in line 142 lacks the probe concentration and annealing temperature. See [Changes from version 1](#changes-from-version-1) for what is different in version 2.

## Quick start

```bash
docker build -t primeval:2.0.0 .

# Input: work/runs/<run-id>/input/{primers,probes,contigs}/*.fasta
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/work:/data" primeval:2.0.0 \
    run --run-id 999 --method bowtie --primer-mismatches 2 --probe-mismatches 1
```

Results are written to `work/runs/<run-id>/output/`:

| File | Content |
| --- | --- |
| `all_hits.csv` | every primer and probe hit |
| `results.csv` | amplicons (or probe hits with `--probes-only`), one row per oligo variant |
| `results_wobbled.csv` | the same, with the variants of degenerate oligos merged into ranges |
| `results_dimers.xlsx` | cross dimers and hairpins (daemon runs with `dimerCheck` only) |

`--method` is `blast` (default), `bowtie` or `aho-corasick`. See `primeval run --help` for all options.

### Input rules

- Each FASTA file is a *package*. Primers only pair within their package unless `--cross-check` is given.
- The probes for `primers/X.fasta` must be in `probes/X_probes.fasta`.
- Degenerate (IUPAC) oligos are expanded into all their variants.

## Specificity check against prebuilt genomes

Put genomes into `work/prebuilt/input/*.fasta` and index them once:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/work:/data" primeval:2.0.0 build-index
```

Set the `PRIMEVAL_PREBUILT_DBS` value it prints in the environment of later runs and request databases with `--method bowtie --dbs genomeX,genomeY`. Other databases are ignored with a warning.

## Daemon

```bash
cp .env.example .env   # fill in the frontend URLs and key
docker compose up --build --detach
```

This starts Redis and `primeval serve`, which polls the frontend for runs, computes them and uploads the results. If one of its processes dies, the daemon exits and Compose restarts it.

## Configuration

| Variable | Default | |
| --- | --- | --- |
| `PRIMEVAL_WORKDIR` | current directory, `/data` in Docker | holds `runs/`, `downloads/`, `prebuilt/` |
| `PRIMEVAL_THREADS` | available CPUs | processes and aligner threads |
| `PRIMEVAL_PREBUILT_DBS` | none | prebuilt indexes that runs may request |
| `PRIMEVAL_BLASTN`, `_MAKEBLASTDB`, `_BOWTIE`, `_BOWTIE_BUILD`, `_SAMTOOLS` | found on `PATH` | paths of the external tools |
| `PRIMEVAL_API_KEY`, `PRIMEVAL_DOWNLOAD_URL`, `PRIMEVAL_UPDATE_URL`, `PRIMEVAL_UPLOAD_URL` | required by `serve` | web frontend |
| `PRIMEVAL_REDIS_URL` | `redis://localhost:6379/0` | job queue |

## Development

```bash
uv sync
uv run pytest                      # skips tests that need the external tools
docker build --target test .       # lint, types and all tests, with the external tools
```

Python packages are locked in `uv.lock`, the aligners in `docker/tools-*.lock` (regenerate with `docker/lock-tools.sh`) and base images by digest.

`tests/golden/` holds the output of the original 2019 code (commit `c163a72`) on `tests/data/`, produced with Python 3.7, pandas 0.25, Biopython 1.74, primer3-py 0.6.0, BLAST 2.9.0, Bowtie 1.2.3 and samtools 1.9.

Three bug fixes changed some of these files since:

- Aho-Corasick search reports all oligos sharing a sequence or variant: all tables of `aho_mm1_cross`, `aho_mm2` and `aho_probes`.
- Degenerate probes are merged, and `MismatchesProbe` is empty if the merged variants differ: `results_wobbled.csv` of `aho_mm1_cross`, `aho_mm2`, `bowtie_mm2`, `bowtie_mm3_cross` and `bowtie_prebuilt`.
- Variants of one degenerate probe no longer count as "More than 1 probe binding to amplicon.": `results.csv` and `results_wobbled.csv` of the same five scenarios.

### Melting temperatures compared with version 1

primer3-py 2.4.0 corrected three mismatch parameters, so Tm and dG of some oligos that bind with mismatches differ from version 1, by more than 10 °C in extreme cases. Hits and amplicons are not affected, as they do not depend on Tm.

## Changes from version 1

| Version 1 | Version 2 |
| --- | --- |
| `PRIMeval_local.py --runid 1 --primermismatches 2` | `primeval run --run-id 1 --primer-mismatches 2` |
| `--probemismatches`, `--maxproductsize` | `--probe-mismatches`, `--max-product-size` |
| `--crosscheck True`, `--probesonly True` | `--cross-check`, `--probes-only` |
| `server.py` | `primeval serve` |
| `build_index.py` | `primeval build-index` |
| constants in the source | `PRIMEVAL_*` variables |
