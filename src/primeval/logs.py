"""Logging setup shared by the command line and the daemon's child processes."""

import logging


def configure_logging(level: int) -> None:
    logging.basicConfig(level=level, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    # Retry messages contain the full URL, which includes the API key for downloads.
    logging.getLogger("urllib3").setLevel(logging.ERROR)
