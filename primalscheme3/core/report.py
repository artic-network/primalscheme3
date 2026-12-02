"""
What happened in a run, as data: the checks primer sites and primer pairs
failed (the log's tables), warnings, and the error if the run failed.
Written to work/report.json on every run and returned to library callers.
"""

import json
import pathlib
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import asdict, dataclass, field
from importlib.metadata import version

from primalscheme3.core.config import Config
from primalscheme3.core.errors import UsageError
from primalscheme3.core.logger import setup_rich_logger
from primalscheme3.core.mismatches import MatchDB
from primalscheme3.core.progress_tracker import ProgressManager

REPORT_VERSION = 1
REPORT_FILENAME = "report.json"

STATUS_RUNNING = "running"
STATUS_SUCCESS = "success"
STATUS_FAILED = "failed"

NO_KMERS = "NO_KMERS"
NO_PRIMERPAIRS = "NO_PRIMERPAIRS"
NO_FIRST_PRIMERPAIR = "NO_FIRST_PRIMERPAIR"
BACKGROUND_IGNORED = "BACKGROUND_IGNORED"
CONFIG_KEY_IGNORED = "CONFIG_KEY_IGNORED"
REGION_NOT_MAPPED = "REGION_NOT_MAPPED"
REGION_NOT_COVERED = "REGION_NOT_COVERED"
NO_REPLACEMENT = "NO_REPLACEMENT"


@dataclass
class RunReport:
    mode: str
    version: str = field(default_factory=lambda: version("primalscheme3"))
    report_version: int = REPORT_VERSION
    status: str = STATUS_RUNNING
    error: dict | None = None
    messages: list[dict] = field(default_factory=list)
    msas: dict[str, dict] = field(default_factory=dict)
    pair_checks: dict | None = None
    primer_counts: dict | None = None
    regions: list[dict] | None = None
    repair: dict | None = None

    def add_message(
        self, level: str, code: str, message: str, chrom: str | None = None
    ) -> None:
        self.messages.append(
            {"level": level, "code": code, "chrom": chrom, "message": message}
        )

    def msa(self, name: str) -> dict:
        return self.msas.setdefault(name, {})

    def fail(self, exc: BaseException) -> None:
        self.status = STATUS_FAILED
        self.error = {
            "type": type(exc).__name__,
            "message": getattr(exc, "message", None) or str(exc),
            "user_error": isinstance(exc, UsageError),
        }

    def finish(self) -> None:
        if self.status == STATUS_RUNNING:
            self.status = STATUS_SUCCESS

    def to_dict(self) -> dict:
        return asdict(self)

    def write(self, output_dir: pathlib.Path) -> None:
        work_dir = pathlib.Path(output_dir) / "work"
        if work_dir.is_dir():
            (work_dir / REPORT_FILENAME).write_text(
                json.dumps(self.to_dict(), sort_keys=True, indent=2) + "\n"
            )


@contextmanager
def run_lifecycle(mode: str, output_dir: pathlib.Path) -> Iterator[RunReport]:
    """
    Create a RunReport, finalise its status on exit, and write work/report.json
    on both success and failure (if work/ exists).
    """
    report = RunReport(mode=mode)
    try:
        yield report
        report.finish()
    except Exception as exc:
        report.fail(exc)
        raise
    finally:
        report.write(output_dir)


def prepare_run_dir(
    output_dir: pathlib.Path,
    force: bool,
    config: Config,
    report: RunReport,
    pm: ProgressManager | None,
) -> tuple[pathlib.Path, object, ProgressManager]:
    """
    Validate and create output_dir + work/, initialise the run logger, record
    any ignored config keys, and default pm when None.
    """
    out = pathlib.Path(output_dir).absolute()
    if out.is_dir() and not force:
        raise UsageError(f"{out} already exists, please use --force to override")

    pathlib.Path.mkdir(out, exist_ok=True)
    pathlib.Path.mkdir(out / "work", exist_ok=True)

    logger = setup_rich_logger(str(out / "work" / "file.log"))
    report_ignored_config(report, config, logger)
    for change in config.recorded_changes():
        logger.debug(f"Config param updated: {change}")
    if pm is None:
        pm = ProgressManager()
    return out, logger, pm


def create_matchdb(
    msa_paths: list[str], config: Config, logger, report: RunReport
) -> MatchDB:
    """
    Build MatchDB for the run, recording BACKGROUND_IGNORED if background
    genomes are provided while use_matchdb is disabled.
    """
    match_db = MatchDB(
        msa_paths if config.use_matchdb else [],
        config.background_genomes if config.use_matchdb else [],
        config,
    )
    if config.background_genomes and not config.use_matchdb:
        logger.warning("Background genomes are ignored as the mismatch db is off")
        report.add_message(
            "warning",
            BACKGROUND_IGNORED,
            "Background genomes are ignored as the mismatch db is off",
        )
    logger.info(match_db.describe())
    return match_db


def report_ignored_config(report: RunReport, config: Config, logger) -> None:
    for key in config.ignored_kwargs():
        message = f"Config option '{key}' is not recognised and was ignored"
        logger.warning(message)
        report.add_message("warning", CONFIG_KEY_IGNORED, message)


def report_msa_digest(report: RunReport, msa_obj) -> None:
    report.msa(msa_obj.name).update(
        {
            "chromname": msa_obj._chrom_name,
            "n_seqs": int(msa_obj.array.shape[0]),
            "n_cols": int(msa_obj.array.shape[1]),
            "digest": msa_obj.digest_summary,
            "n_primerpairs": len(getattr(msa_obj, "primerpairs", [])),
        }
    )


def bedline_primer_counts(bedlines, n_pools: int = 0) -> dict:
    """
    Number of primer bedlines in each 1-indexed pool and in total
    """
    max_pool = max((bl.pool for bl in bedlines), default=0)
    per_pool = {str(p): 0 for p in range(1, max(n_pools, max_pool) + 1)}
    for bl in bedlines:
        key = str(bl.pool)
        per_pool[key] = per_pool.get(key, 0) + 1
    return {
        "total": sum(per_pool.values()),
        "per_pool": per_pool,
    }


def report_multiplex(report: RunReport, multiplex) -> None:
    report.pair_checks = multiplex.check_summary()
    report.primer_counts = multiplex.primer_counts()
    for msa_index, msa_obj in multiplex._msa_dict.items():
        gaps = multiplex.get_coverage_gaps(msa_index)
        msa_pps = [x for x in multiplex._last_pp_added if x.msa_index == msa_index]
        report.msa(msa_obj.name).update(
            {
                "coverage": multiplex.get_coverage_percent(msa_index),
                "n_amplicons": len(msa_pps),
                "n_primers": sum(len(pp.all_seqs()) for pp in msa_pps),
                "n_gaps": len(gaps),
                "gaps": [[int(start), int(stop)] for start, stop in gaps],
            }
        )
