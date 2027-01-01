# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

See `README.md` for what PRIMEval does, its commands, configuration and input rules.

## Commands

```bash
uv sync
uv run ruff format && uv run ruff check && uv run mypy
uv run pytest                                            # golden tests skip without the aligners
uv run pytest tests/test_units.py::test_cli_defaults     # single test
docker build --target test .                             # everything, including golden tests
```

A skipped golden test proves nothing about results. After any change to the pipeline, build the Docker `test` target. To run a single golden test there:

```bash
docker build --target test -t primeval-test . &&
docker run --rm primeval-test pytest -k "golden and bowtie_mm2"
```

## Golden files

`tests/golden/` is the output of the original 2019 code and must not be regenerated from the current code. If a change is meant to alter results, say so explicitly and update the affected files deliberately. For BLAST scenarios only, row order is ignored, because `blastn` itself orders ties differently since 2.9.

## Architecture

`pipeline.Pipeline.run()` is the only orchestrator, used by both the CLI and the daemon; they differ in the `report` callback. Step names passed to it are the status protocol of the web frontend (`/<run>/PRIMEval/<step>/<running>/<finished>/`) and are covered by the golden `events.json`, so do not rename, reorder or drop them. `SplittingOutputFiles` does no work any more and exists only for this reason.

1. `sequences.py` imports oligos and contigs.
2. `search.py` runs BLAST, Bowtie 1 or the in-process Aho-Corasick search. All produce `Alignment` rows in BLAST tabular layout.
3. `hits.py` turns alignments into `Hit`s, applying the separate primer and probe mismatch limits.
4. `amplicons.py` pairs hits into products and attaches probes.
5. `wobble.py` merges the variants of degenerate oligos.

`dimers.py` is an independent side branch. `server.py` runs two rq workers and two polling loops as child processes; the jobs themselves are in `remote.py`. Child processes do not inherit state (Python 3.14 does not plainly fork), so they read settings from the environment.

### Naming conventions that are parsed back apart

- Oligo ID `<package>^<name>[_mut<N>][_probe]`: `_probe` is how primers and probes are told apart, `_mut<N>` is what `wobble.py` and `dimers.py` group by.
- Contig ID `<fasta basename>__contigname__<original id>`: the basename also locates the prebuilt genome file a hit came from.
- Probe package must equal `<primer package>_probes`.

### Inherited behaviour, kept on purpose

- Flags in `params.txt` count as true only if they are the string `"True"`, not a YAML boolean.
- The Aho-Corasick automaton stores one oligo per word, so if two oligos share a sequence or mismatch variant only the last one is reported.
- The dimer matrix strips only the first digit of `_mut<N>`, so variants 10 and up are not merged.
- Amplicons are merged into `results_wobbled.csv` only if a primer is degenerate; a degenerate probe alone is not merged.
- primer3 failures appear as `NaN` cells (and a logged warning), not as errors.
