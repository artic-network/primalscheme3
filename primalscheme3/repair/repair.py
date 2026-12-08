import hashlib
import json
import pathlib
from dataclasses import dataclass, field
from enum import Enum

import primalbedtools.bedfiles as bf
from primalschemers import FKmer, RKmer, do_pool_interact  # type: ignore

# Core imports
from primalscheme3.core.bedfiles import read_bedlines_to_bedprimerpairs
from primalscheme3.core.config import (
    METADATA_KEYS,
    PRIMER_COUNT_ATTR_STRING,
    Config,
    MappingType,
    config_changes,
)
from primalscheme3.core.errors import UsageError
from primalscheme3.core.mapping import check_for_end_on_gap, fix_end_on_gap
from primalscheme3.core.msa import MSA, digest_kwargs
from primalscheme3.core.primer_visual import (
    MISMATCH_TSV_HEADER,
    mismatch_heatmap_html,
    mismatch_tsv_rows,
    primer_mismatches,
)
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.core.report import (
    RunReport,
    bedline_primer_counts,
    prepare_run_dir,
    run_lifecycle,
)
from primalscheme3.core.seq_functions import primer_edit_dist

# Tags on a return_all digest's statuses and errors that are not failures
LOW_FREQ = "LowFreq"
IGNORED = "Ignored"
# If every digested sequence at a site differs by more than this fraction of
# its 3' overlap from every existing primer in the cloud, coordinates are
# likely shifted (e.g. reference mismatch or leading N padding).
MAX_CLOUD_DIVERGENCE = 0.35


def cloud_divergence(found_seqs, existing_seqs) -> float | None:
    """Smallest 3'-anchored mismatch fraction between any found and existing primer."""
    dists = [
        primer_edit_dist(seq, existing) / min(len(seq), len(existing))
        for seq in found_seqs
        for existing in existing_seqs
        if seq and existing
    ]
    return min(dists) if dists else None


def required_n_pools(primerpairs, min_pools: int) -> int:
    """
    Number of pool buckets needed to index every primerpair by its (0-indexed)
    ``pool`` attribute.

    Sized by the highest pool index present, not the count of distinct pools, so
    sparse / non-contiguous pool numbering (e.g. pools {0, 2}) does not under-size
    the list and cause an IndexError when indexing ``pools[pp.pool]``.
    """
    max_pool = max((pp.pool for pp in primerpairs), default=-1)
    return max(min_pools, max_pool + 1)


class NewPrimerStatus(Enum):
    VALID = "valid"
    PRESENT = "present"
    FAILED = "failed"
    EXISTING = "existing"


def covering_primer(seq: str, primer_seqs) -> str | None:
    """Return the existing primer that shares ``seq``'s 3' end (exact match
    preferred, otherwise 3'-suffix match), or None if none covers it."""
    if seq in primer_seqs:
        return seq
    for p in primer_seqs:
        if seq.endswith(p) or p.endswith(seq):
            return p
    return None


def covered_by(seq: str, primer_seqs) -> bool:
    """Whether an existing primer has the same 3' end as ``seq``: equal, or
    one is a 3'-suffix of the other. Primers are 5'->3' with the 3' end last,
    for LEFT and RIGHT alike."""
    return covering_primer(seq, primer_seqs) is not None


def log_seq(
    level,
    report_seq: str,
    count: float,
    status: NewPrimerStatus,
    reason: str,
    colour: str,
):
    level(
        f"{report_seq}\t{round(count, 4)}\t[{colour}]{status.value}[/{colour}]: {reason}"
    )


@dataclass
class RepairSummary:
    added: list[tuple[str, str, float]] = field(default_factory=list)
    failed: list[tuple[str, str, float, str]] = field(default_factory=list)
    minor_alleles: list[tuple[str, str, float]] = field(default_factory=list)
    mismatched_sites: list[str] = field(default_factory=list)

    def to_dict(self, chromname: str) -> dict:
        return {
            "chromname": chromname,
            "added": [
                {"site": site, "seq": seq, "count": count}
                for site, seq, count in self.added
            ],
            "failed": [
                {"site": site, "seq": seq, "count": count, "reason": reason}
                for site, seq, count, reason in self.failed
            ],
            "minor_alleles": [
                {"site": site, "seq": seq, "count": count}
                for site, seq, count in self.minor_alleles
            ],
            "mismatched_sites": list(self.mismatched_sites),
        }


def report_check(
    seq: str,
    count: float,
    statuses: list[str],
    current_primer_seqs: set[str],
    seqs_bytes_in_pools: list[list[bytes]],
    pool: int,
    dimerscore: float,
    logger,
    config: Config,
    site_name: str = "",
    summary: RepairSummary | None = None,
) -> bool:
    """
    Report whether ``seq`` can be added to the primer, and why not. Returns
    True if it should be added. ``statuses`` are the digest's verdicts on the
    sequence (failed checks, plus the LowFreq tag).
    """
    report_seq = seq.rjust(config.primer_size_max + 5, " ")
    failures = [s for s in statuses if s != LOW_FREQ]

    # Already covered: an existing primer shares this 3' end (one is a
    # 3'-suffix of the other), i.e. the same site walked to another length
    matched = covering_primer(seq, current_primer_seqs)
    if matched is not None:
        log_seq(
            logger.info, report_seq, count, NewPrimerStatus.PRESENT, "In scheme", "blue"
        )
        if matched != seq:
            logger.debug(
                f"{report_seq}\tcovered by existing {matched} (0 mismatches, length differs)"
            )
        return False

    # Every check the sequence fails
    if failures:
        reason = ", ".join(failures)
        log_seq(
            logger.warning,
            report_seq,
            count,
            NewPrimerStatus.FAILED,
            reason,
            "red",
        )
        if summary is not None:
            summary.failed.append((site_name, seq, count, reason))
        return False

    # Below min_base_freq
    if LOW_FREQ in statuses:
        log_seq(
            logger.warning,
            report_seq,
            count,
            NewPrimerStatus.FAILED,
            "Minor allele",
            "red",
        )
        if summary is not None:
            summary.minor_alleles.append((site_name, seq, count))
        return False

    # Dimer with itself or the primers in its pool
    seq_bytes = seq.encode()
    if do_pool_interact([seq_bytes], [seq_bytes], dimerscore):
        log_seq(
            logger.warning,
            report_seq,
            count,
            NewPrimerStatus.FAILED,
            "Self-dimer interaction",
            "red",
        )
        if summary is not None:
            summary.failed.append((site_name, seq, count, "Self-dimer interaction"))
        return False

    if do_pool_interact([seq_bytes], seqs_bytes_in_pools[pool], dimerscore):
        log_seq(
            logger.warning,
            report_seq,
            count,
            NewPrimerStatus.FAILED,
            "Interaction with pool",
            "red",
        )
        if summary is not None:
            summary.failed.append((site_name, seq, count, "Interaction with pool"))
        return False

    log_seq(
        logger.info, report_seq, count, NewPrimerStatus.VALID, "Can be added", "green"
    )
    if summary is not None:
        summary.added.append((site_name, seq, count))
    return True


def fprimer_msa_end(ref_to_msa: dict[int, int], ref_end: int) -> int | None:
    """MSA exclusive end index for a forward primer, excluding any reference gap immediately after ref_end - 1."""
    if ref_end not in ref_to_msa:
        return None
    if check_for_end_on_gap(ref_to_msa, ref_end):
        return fix_end_on_gap(ref_to_msa, ref_end)
    return ref_to_msa[ref_end]


def log_unmatched_existing(
    existing_seqs, matched: set[str], config: Config, logger
) -> None:
    """Log existing cloud primers that were not matched in the repair MSA."""
    for seq in existing_seqs:
        if seq not in matched:
            report_seq = seq.rjust(config.primer_size_max + 5, " ")
            log_seq(
                logger.info,
                report_seq,
                0.0,
                NewPrimerStatus.EXISTING,
                "Not in MSA",
                "cyan",
            )


def check_side(
    pp,
    side: str,
    msa_pos: int | None,
    kmer_at,
    existing,
    kmer_cls,
    seqs_bytes_in_pools: list[list[bytes]],
    config: Config,
    logger,
    mismatched_sites: list[str] | None = None,
    summary: RepairSummary | None = None,
):
    """Report every sequence at one primer site; return the primer with
    the valid new sequences added."""
    name = f"{pp.amplicon_prefix}_{pp.amplicon_number}_{side}"
    logger.info(f"Checking {name}")
    kmer = kmer_at.get(msa_pos) if msa_pos is not None else None
    if kmer is None:
        logger.critical(f"{name}: no sequences at this site in the MSA")
        if summary is not None:
            summary.failed.append(
                (name, "", 0.0, "No sequences at this site in the MSA")
            )
        log_unmatched_existing(existing.seqs(), set(), config, logger)
        return existing

    # Genomes with no usable sequence here, and why
    for tags, count in kmer.errors():
        logger.warning(f"{name}: {', '.join(tags)} in {count:g} genomes")
    for status in kmer.kmer_statuses():
        logger.warning(f"{name}: {status} between the sequences found here")

    current = set(existing.seqs())
    divergence = cloud_divergence(kmer.seqs(), current)
    if divergence is not None and divergence > MAX_CLOUD_DIVERGENCE:
        logger.critical(
            f"[bold red]{name}: primers found at this site do not match the existing "
            f"cloud ({divergence:.0%} mismatch) — possible reference/index mismatch[/bold red]"
        )
        if mismatched_sites is not None:
            mismatched_sites.append(name)
        if summary is not None:
            summary.mismatched_sites.append(name)
    new_seqs, new_counts = [], []
    matched_existing: set[str] = set()
    statuses = kmer.statuses() or [[] for _ in kmer.seqs()]
    for seq, count, tags in zip(kmer.seqs(), kmer.counts(), statuses, strict=True):
        if (matched := covering_primer(seq, current)) is not None:
            matched_existing.add(matched)
        if report_check(
            seq=seq,
            count=count,
            statuses=tags,
            current_primer_seqs=current,
            seqs_bytes_in_pools=seqs_bytes_in_pools,
            pool=pp.pool,
            dimerscore=config.dimer_score,
            logger=logger,
            config=config,
            site_name=name,
            summary=summary,
        ):
            new_seqs.append(seq)
            new_counts.append(count)
            seqs_bytes_in_pools[pp.pool].append(seq.encode())
    log_unmatched_existing(existing.seqs(), matched_existing, config, logger)
    if not new_seqs:
        return existing

    # Add the new sequences to the primer
    old_counts = existing.counts()
    counts = None if old_counts is None else [*old_counts, *new_counts]
    pos = existing.end if kmer_cls is FKmer else existing.start
    return kmer_cls(
        [*existing.seqs_bytes(), *(s.encode() for s in new_seqs)], pos, counts
    )


def log_repair_summary(
    summary: RepairSummary,
    chrom_name: str,
    bed_path: pathlib.Path,
    config_path: pathlib.Path,
    logger,
    plot_path: pathlib.Path | None = None,
) -> None:
    """Log added primers, any sites that still need primers but failed, and output paths."""
    logger.info(f"Repair summary for [blue]{chrom_name}[/blue]:")
    if summary.added:
        sites = list(dict.fromkeys(site for site, _, _ in summary.added))
        logger.info(
            f"  Added [green]{len(summary.added)}[/green] primer(s) across "
            f"{len(sites)} site(s): {', '.join(sites)}"
        )
    else:
        logger.info("  Added 0 new primers")

    if summary.minor_alleles:
        logger.info(
            f"  Skipped {len(summary.minor_alleles)} minor allele(s) below min_base_freq"
        )

    if summary.failed:
        logger.error(
            f"[bold red]  Failed: {len(summary.failed)} needed primer(s) could NOT be "
            f"added to primer.bed:[/bold red]"
        )
        for site_name, seq, count, reason in summary.failed:
            if seq:
                logger.error(
                    f"    [red]- {site_name}: {seq} ({count:g} genomes) — {reason}[/red]"
                )
            else:
                logger.error(f"    [red]- {site_name}: {reason}[/red]")
        logger.warning(
            "  Sites above are NOT covered by the repaired bedfile; "
            "consider replace-primerpair or adjusting parameters."
        )
    else:
        logger.info(
            "  [green]All variants above min_base_freq are covered (0 failures)[/green]"
        )

    logger.info(f"Wrote repaired bedfile: {bed_path}")
    if plot_path is not None:
        logger.info(f"Wrote primer mismatch plot: {plot_path}")
    logger.info(f"Wrote updated config: {config_path}")


def build_repaired_bedlines(
    orig_bedlines: list[bf.BedLine],
    added_by_group: dict[tuple[str, int, str], list[tuple[str, float, int]]],
    new_prefix: str,
) -> list[bf.BedLine]:
    """Preserve every original BedLine verbatim (keeping UUID prefixes, suffixes,
    and attributes) and append new BedLines after each site's existing primers
    using ``new_prefix`` and the next unused numeric suffix."""
    last_index: dict[tuple[str, int, str], int] = {}
    group_lines: dict[tuple[str, int, str], list[bf.BedLine]] = {}
    for i, bl in enumerate(orig_bedlines):
        key = (bl.chrom, bl.amplicon_number, bl.primer_class_str)
        last_index[key] = i
        group_lines.setdefault(key, []).append(bl)

    out: list[bf.BedLine] = []
    for i, bl in enumerate(orig_bedlines):
        out.append(bl)
        key = (bl.chrom, bl.amplicon_number, bl.primer_class_str)
        if i != last_index.get(key) or key not in added_by_group:
            continue
        chrom, amp_num, side = key
        existing_group = group_lines[key]
        existing_names = {b.primername for b in existing_group}
        next_idx = (
            max(
                (
                    b.primer_suffix
                    for b in existing_group
                    if isinstance(b.primer_suffix, int)
                ),
                default=0,
            )
            + 1
        )
        has_pc = any(PRIMER_COUNT_ATTR_STRING in b.attributes for b in existing_group)
        pool = existing_group[0].pool
        for seq, count, anchor in added_by_group[key]:
            while (
                primername := f"{new_prefix}_{amp_num}_{side}_{next_idx}"
            ) in existing_names:
                next_idx += 1
            existing_names.add(primername)
            if side == "LEFT":
                start, end, strand = max(0, anchor - len(seq)), anchor, "+"
            else:
                start, end, strand = anchor, anchor + len(seq), "-"
            attrs = {PRIMER_COUNT_ATTR_STRING: f"{count:g}"} if has_pc else None
            out.append(
                bf.BedLine(
                    chrom=chrom,
                    start=start,
                    end=end,
                    primername=primername,
                    pool=pool,
                    strand=strand,
                    sequence=seq,
                    attributes=attrs,
                )
            )
    return out


def repair(
    config_path: pathlib.Path | None,
    msa_path: pathlib.Path,
    bedfile_path: pathlib.Path,
    output_dir: pathlib.Path,
    force: bool,
    pm: ProgressManager | None,
    min_base_freq: float | None = None,
    offline_plots: bool = True,
) -> RunReport:
    """
    Repairs a primer scheme against a new MSA. Returns the run's report, which
    is also written to work/report.json, on failure too.
    """
    with run_lifecycle("repair", output_dir) as report:
        _repair(
            config_path,
            msa_path,
            bedfile_path,
            output_dir,
            force,
            pm,
            report,
            min_base_freq=min_base_freq,
            offline_plots=offline_plots,
        )
    return report


def _repair(
    config_path: pathlib.Path | None,
    msa_path: pathlib.Path,
    bedfile_path: pathlib.Path,
    output_dir: pathlib.Path,
    force: bool,
    pm: ProgressManager | None,
    report: RunReport,
    min_base_freq: float | None = None,
    offline_plots: bool = True,
) -> None:
    # Read in the config file (or fall back to default Config when omitted)
    if config_path is not None:
        with open(config_path) as f:
            file_cfg = json.load(f)
    else:
        file_cfg = {}

    msa_data = dict(file_cfg.get("msa_data") or {})

    # Parse params from the config
    config = Config(**file_cfg)
    if min_base_freq is not None:
        config.min_base_freq = min_base_freq
    base_cfg = {k: file_cfg[k] for k in METADATA_KEYS if k in file_cfg}
    base_cfg.update(config.to_dict())
    base_cfg["msa_data"] = msa_data

    OUTPUT_DIR, logger, pm = prepare_run_dir(output_dir, force, config, report, pm)
    for change in config_changes(file_cfg, config):
        logger.debug(f"Config param updated: {change}")

    # Read in the bedfile, preserving original BedLines and headers verbatim
    bed_headers, orig_bedlines = bf.BedLineParser.from_file(bedfile_path)
    all_primerpairs, _ = read_bedlines_to_bedprimerpairs(bedfile_path)
    bedfile_chroms: set[str] = {pp.chrom_name for pp in all_primerpairs}  # type: ignore

    if None in bedfile_chroms:
        raise UsageError("Invalid bedfile. Chrom name has been parsed to None")

    # Read in the MSA file
    msa_obj = MSA(
        name=msa_path.stem,
        path=msa_path,
        msa_index=0,
        logger=logger,
        progress_manager=pm,
        config=config,
    )

    # Search for the required chroms in msa._seq_dict
    msa_seq_names_to_index = {id: i for i, id in enumerate(msa_obj._seq_dict.keys())}
    names_in_both = bedfile_chroms.intersection(msa_seq_names_to_index.keys())
    if len(names_in_both) == 0:
        raise UsageError(
            f"BedFile Chrom names ({', '.join(bedfile_chroms)}) not found in MSA seq IDs"
        )
    elif len(names_in_both) > 1:
        raise UsageError(
            f"Multiple BedFile Chrom names ({', '.join(names_in_both)}) found in MSA seq IDs"
        )

    # Change the MSA chrom to the correct ref
    msa_obj.set_reference_genome(msa_seq_names_to_index[names_in_both.pop()])

    logger.info(
        f"Read in MSA: [blue]{msa_path.name}[/blue] ({msa_obj._chrom_name})\t"
        f"seqs:[green]{msa_obj.array.shape[0]}[/green]\t"
        f"cols:[green]{msa_obj.array.shape[1]}[/green]"
    )

    # Update the base_cfg with the new msa
    # Create MSA checksum
    with open(msa_path, "rb") as f:
        msa_checksum = hashlib.file_digest(f, "md5").hexdigest()

    current_msa_index = max((int(x) for x in base_cfg["msa_data"].keys()), default=-1)
    base_cfg["msa_data"][str(current_msa_index + 1)] = {
        "msa_name": msa_obj.name,
        "msa_path": str("work/" + msa_path.name),
        "msa_chromname": msa_obj._chrom_name,
        "msa_uuid": msa_obj._uuid,
        "msa_checksum": msa_checksum,
    }
    # Copy the MSA file to the work dir
    local_msa_path = OUTPUT_DIR / "work" / msa_path.name
    msa_obj.write_msa_to_file(local_msa_path)

    # Get the primerpairs for this new MSA
    primerpairs_in_msa = [
        pp for pp in all_primerpairs if pp.chrom_name == msa_obj._chrom_name
    ]

    if len(primerpairs_in_msa) == 0:
        logger.critical(
            f"No primerpairs found for {msa_obj._chrom_name} in {bedfile_path}",
        )
        raise UsageError(
            f"No primerpairs found for {msa_obj._chrom_name} in {bedfile_path}"
        )

    # Get all the seqs in each pool
    n_pools = required_n_pools(all_primerpairs, config.n_pools)
    seqs_bytes_in_pools = [[] for _ in range(n_pools)]
    for pp in all_primerpairs:
        seqs_bytes_in_pools[pp.pool].extend(
            [*pp.fprimer.seqs_bytes(), *pp.rprimer.seqs_bytes()]
        )

    # Digest at the existing primer sites (MSA coordinates), returning every
    # sequence with the checks it fails, rather than only passing primers
    msa_obj.create_digester(local_msa_path, config.ncores, remap=False)

    ref_to_msa = msa_obj._ref_to_msa
    fp_sites = {
        pp.fprimer.end: fprimer_msa_end(ref_to_msa, pp.fprimer.end)
        for pp in primerpairs_in_msa
    }
    rp_sites = {
        pp.rprimer.start: ref_to_msa.get(pp.rprimer.start) for pp in primerpairs_in_msa
    }
    fkmers, rkmers, logs = msa_obj._digester.digest(
        findexes=sorted({i for i in fp_sites.values() if i is not None}),
        rindexes=sorted({i for i in rp_sites.values() if i is not None}),
        thermo_check=True,
        return_all=True,
        **digest_kwargs(config),
    )
    for line in logs:
        logger.debug(line)
    fkmer_at = {fk.end: fk for fk in fkmers}
    rkmer_at = {rk.start: rk for rk in rkmers}

    summary = RepairSummary()
    added_by_group: dict[tuple[str, int, str], list[tuple[str, float, int]]] = {}
    for pp in primerpairs_in_msa:
        for side, msa_pos, kmer_at, existing, kmer_cls, anchor in (
            (
                "LEFT",
                fp_sites[pp.fprimer.end],
                fkmer_at,
                pp.fprimer,
                FKmer,
                pp.fprimer.end,
            ),
            (
                "RIGHT",
                rp_sites[pp.rprimer.start],
                rkmer_at,
                pp.rprimer,
                RKmer,
                pp.rprimer.start,
            ),
        ):
            prev_added = len(summary.added)
            updated = check_side(
                pp,
                side,
                msa_pos,
                kmer_at,
                existing,
                kmer_cls,
                seqs_bytes_in_pools,
                config,
                logger,
                summary=summary,
            )
            if side == "LEFT":
                pp.fprimer = updated
            else:
                pp.rprimer = updated
            new_entries = summary.added[prev_added:]
            if new_entries:
                key = (
                    str(pp.chrom_name),
                    pp.amplicon_number,
                    side,
                )
                added_by_group.setdefault(key, []).extend(
                    (seq, count, anchor) for _, seq, count in new_entries
                )

    if summary.mismatched_sites:
        preview = ", ".join(summary.mismatched_sites[:5])
        suffix = (
            f" (and {len(summary.mismatched_sites) - 5} more)"
            if len(summary.mismatched_sites) > 5
            else ""
        )
        logger.critical(
            f"[bold red]WARNING: {len(summary.mismatched_sites)} primer site(s) had primers "
            f"unrelated to the existing cloud: {preview}{suffix}. "
            "Check that the repair MSA reference matches the original scheme coordinates "
            "(e.g. no leading N padding or coordinate shift).[/bold red]"
        )

    # Write out the new bedfile, keeping original names, headers and other chromosomes
    repaired_bedlines = build_repaired_bedlines(
        orig_bedlines, added_by_group, new_prefix=msa_obj._uuid
    )
    primer_counts = bedline_primer_counts(repaired_bedlines, n_pools=n_pools)
    report.primer_counts = primer_counts
    base_cfg["primer_counts"] = primer_counts
    header_lines = [
        h.strip() if h.startswith("#") else f"# {h.strip()}"
        for h in (bed_headers or ["# artic-bed-version v3.0"])
    ]
    bed_out = OUTPUT_DIR / "primer.bed"
    bed_out.write_text(
        "\n".join([*header_lines, *(bl.to_bed().strip() for bl in repaired_bedlines)])
        + "\n"
    )
    base_cfg["primer.bed.md5"] = hashlib.md5(bed_out.read_bytes()).hexdigest()

    # Amplicon and primertrimmed files should not have changed. Can be copied from the input dir
    # Not sure how to handle the amplicon names, as the primerstem has changed?
    ## Keep original names for now

    # Write the config, with the new MSA's entry
    config_out = OUTPUT_DIR / "config.json"
    config_out.write_text(json.dumps(base_cfg, sort_keys=True, indent=2) + "\n")

    # Write the primer mismatch plot and TSV against the repaired bedfile
    plot_out: pathlib.Path | None = OUTPUT_DIR / "primer.html"
    try:
        mismatches = primer_mismatches(
            array=msa_obj.array.copy(),
            seqdict=msa_obj._seq_dict,
            bedfile=bed_out,
            mapping=MappingType.FIRST,
        )
        plot_out.write_text(
            mismatch_heatmap_html(mismatches, offline_plots=offline_plots)
        )
        (OUTPUT_DIR / "work" / "primer_mismatches.tsv").write_text(
            MISMATCH_TSV_HEADER + "\n" + mismatch_tsv_rows(mismatches)
        )
    except UsageError as exc:
        logger.warning(f"Skipping primer mismatch plot: {exc}")
        plot_out = None

    report.repair = summary.to_dict(msa_obj._chrom_name)

    log_repair_summary(
        summary,
        msa_obj._chrom_name,
        bed_out,
        config_out,
        logger,
        plot_path=plot_out,
    )
