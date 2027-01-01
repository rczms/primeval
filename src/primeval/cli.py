"""Command line interface."""

import argparse
import logging
import sys
from collections.abc import Sequence

from primeval import __version__
from primeval.logs import configure_logging
from primeval.params import Method, RunParameters, ThermoConditions
from primeval.settings import Settings


def _run(options: argparse.Namespace) -> int:
    from primeval.pipeline import Pipeline

    settings = Settings.from_env()
    params = RunParameters(
        method=Method(options.method),
        max_primer_mismatches=options.primer_mismatches,
        max_probe_mismatches=options.probe_mismatches,
        max_product_size=options.max_product_size,
        primer_conditions=ThermoConditions(50, 1.5, 1.75, 300, 25),
        probe_conditions=ThermoConditions(
            10, 0, 0, options.probe_concentration, options.probe_annealing_temp
        ),
        cross_check=options.cross_check,
        probes_only=options.probes_only,
        dbs=tuple(options.dbs.split(",")),
    )
    Pipeline(settings.runs_dir / options.run_id, params, settings).run()
    return 0


def _serve(options: argparse.Namespace) -> int:
    from primeval.server import serve

    return serve()


def _build_index(options: argparse.Namespace) -> int:
    from primeval.index_builder import build_indexes

    names = build_indexes(Settings.from_env())
    print(f"PRIMEVAL_PREBUILT_DBS={','.join(names)}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="primeval", description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("-v", "--verbose", action="store_true", help="show debug messages")
    commands = parser.add_subparsers(required=True, metavar="COMMAND")

    run = commands.add_parser(
        "run",
        help="align primers and probes to contigs",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    run.add_argument("--run-id", default="999", help="folder below runs/ holding the input")
    run.add_argument(
        "--method", choices=[*Method], default=Method.BLAST.value, help="search method"
    )
    run.add_argument(
        "--primer-mismatches", type=int, default=0, help="total mismatches allowed in a primer"
    )
    run.add_argument(
        "--probe-mismatches", type=int, default=0, help="total mismatches allowed in a probe"
    )
    run.add_argument("--max-product-size", type=int, default=1000, help="maximum product size")
    run.add_argument(
        "--probe-concentration", type=float, default=300, help="probe concentration in nM"
    )
    run.add_argument(
        "--probe-annealing-temp", type=float, default=25, help="probe annealing temperature in °C"
    )
    run.add_argument("--cross-check", action="store_true", help="also match oligos across packages")
    run.add_argument(
        "--probes-only", action="store_true", help="only check the probes, ignore primers"
    )
    run.add_argument(
        "--dbs", default="", help="comma-separated prebuilt databases (bowtie method only)"
    )
    run.set_defaults(handler=_run)

    serve = commands.add_parser("serve", help="process runs of the web frontend")
    serve.set_defaults(handler=_serve)

    build_index = commands.add_parser(
        "build-index", help="index the genomes in prebuilt/input for the specificity check"
    )
    build_index.set_defaults(handler=_build_index)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    options = build_parser().parse_args(argv)
    configure_logging(logging.DEBUG if options.verbose else logging.INFO)
    return int(options.handler(options))


if __name__ == "__main__":
    sys.exit(main())
