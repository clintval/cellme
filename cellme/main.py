import logging
import shlex
import sys
from collections.abc import Callable

import defopt
from rich.console import Console
from rich.logging import RichHandler
from rich.text import Text
from rich_argparse import RawTextRichHelpFormatter

from cellme.builds import GenomeBuild
from cellme.cbioportal import CellLineError
from cellme.depmap import ReleaseTableError
from cellme.sources import SourceOptionError
from cellme.sources import SourceUnavailableError
from cellme.tools.truth_track import truth_track
from cellme.vcf import TruthTrackError

_tools: list[Callable[..., None]] = [
    truth_track,
]


_PLAIN_FORMAT: str = "%(asctime)s %(name)s:%(funcName)s:%(lineno)s [%(levelname)s]: %(message)s"
"""The log format used when standard error is redirected, which keeps one line per record."""


def _stderr() -> Console:
    """Return a console on standard error that never wraps, so messages stay on one line."""
    return Console(stderr=True, soft_wrap=True, highlight=False)


def setup_logging(level: str = "INFO") -> None:
    """
    Set up logging to standard error, in color when it is a terminal.

    A terminal gets rich's aligned, colored records. A redirected standard error
    gets plain one-line records instead, so log files stay easy to grep.
    """
    if sys.stderr.isatty():
        handler: logging.Handler = RichHandler(
            console=Console(stderr=True),
            show_path=False,
            log_time_format="[%Y-%m-%d %H:%M:%S]",
            omit_repeated_times=False,
        )
        logging.basicConfig(level=level, format="%(message)s", handlers=[handler], force=True)
    else:
        logging.basicConfig(level=level, format=_PLAIN_FORMAT, force=True)


def _print_error(error: Exception, hint: str | None = None) -> None:
    """Print a failure, and an optional hint, to standard error."""
    console = _stderr()
    console.print(Text.assemble(("Error: ", "bold red"), str(error)))
    if hint:
        console.print(Text(hint, style="yellow"))


def run() -> None:
    """Set up logging, then hand over to defopt for running the command line tool."""
    setup_logging()
    logger = logging.getLogger("cellme")
    logger.info(f"Executing: {shlex.join(sys.argv)!r}")
    (command,) = _tools
    try:
        # Parse --build through GenomeBuild so its hidden GRCh aliases are accepted
        # while the help text still advertises only the canonical hg38 / hg19 keys.
        defopt.run(
            command,
            argv=sys.argv[1:],
            version=True,
            parsers={GenomeBuild: GenomeBuild},
            argparse_kwargs={"formatter_class": RawTextRichHelpFormatter},
        )
    except (CellLineError, ReleaseTableError, SourceOptionError, SourceUnavailableError) as error:
        _print_error(error)
        raise SystemExit(1) from error
    except TruthTrackError as error:
        hint = None
        if error.opt_out_flag:
            hint = f"Pass {error.opt_out_flag} to drop such variants with a warning instead."
        _print_error(error, hint)
        raise SystemExit(1) from error
    logger.info("Finished executing successfully.")
