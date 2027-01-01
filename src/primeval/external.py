"""Invocation of external command line tools."""

import logging
import subprocess
from collections.abc import Sequence
from pathlib import Path

logger = logging.getLogger(__name__)


def run_tool(command: Sequence[str | Path]) -> None:
    """Run a tool without a shell.

    A non-zero exit status is logged but not raised: a run without own contigs (prebuilt
    genomes only) legitimately makes the indexers fail on an empty FASTA file.
    """
    logger.debug("Running %s", command)
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        logger.warning("%s exited with status %d", command[0], result.returncode)
