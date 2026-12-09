import hashlib
import json
import pathlib
from enum import Enum

# Interaction checker
import primalbedtools.bedfiles as bf

from primalscheme3.core.bedfiles import read_bedlines_to_bedprimerpairs
from primalscheme3.core.classes import PrimerPair
from primalscheme3.core.config import Config, config_changes
from primalscheme3.core.errors import UsageError
from primalscheme3.core.mismatches import background_checksums
from primalscheme3.core.msa import MSA
from primalscheme3.core.multiplex import Multiplex, PrimerPairCheck
from primalscheme3.core.outputs import write_outputs
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.core.regions import (
    RegionParser,
    add_covered_region_attributes,
    read_region_bedfile,
    uncovered_region_positions,
)
from primalscheme3.core.report import (
    NO_PRIMERPAIRS,
    NO_REPLACEMENT,
    STATUS_FAILED,
    RunReport,
    create_matchdb,
    prepare_run_dir,
    report_msa_digest,
    report_multiplex,
    run_lifecycle,
)


class ReplaceRunModes(Enum):
    AddBest = "addbest"
    ListAll = "listall"


def inserts_overlap(a: PrimerPair, b: PrimerPair) -> bool:
    return a.fprimer.end < b.rprimer.start and b.fprimer.end < a.rprimer.start


def find_neighbours(
    wanted_pp: PrimerPair, primerpairs: list[PrimerPair]
) -> tuple[list[PrimerPair], list[PrimerPair]]:
    """
    Returns the (left, right) amplicons in other pools whose inserts overlap the wanted_pp insert
    """
    left = []
    right = []
    for pp in primerpairs:
        if (
            pp is wanted_pp
            or pp.msa_index != wanted_pp.msa_index
            or pp.pool == wanted_pp.pool
            or pp.fprimer.end > pp.rprimer.start
            or not inserts_overlap(pp, wanted_pp)
        ):
            continue
        if pp.fprimer.end < wanted_pp.fprimer.end:
            left.append(pp)
        elif pp.rprimer.start > wanted_pp.rprimer.start:
            right.append(pp)
    return left, right


def overlaps_a_neighbour(pp: PrimerPair, neighbours: list[PrimerPair]) -> bool:
    return any(inserts_overlap(pp, n) for n in neighbours)


def replace(
    config: Config,
    primerbed: pathlib.Path,
    primername: str,
    msapath: pathlib.Path,
    pm: ProgressManager | None,
    output: pathlib.Path,
    force: bool,
    mode: ReplaceRunModes,
    mask_old_sites: bool = False,
    region_bedfile: pathlib.Path | None = None,
    enforce_overlaps: bool = True,
    file_config: dict | None = None,
    offline_plots: bool = True,
) -> RunReport:
    """
    Replaces a primerpair, or lists all its replacements. Returns the run's
    report, which is also written to work/report.json, on failure too. Its
    status is "failed" when no replacement could be found.
    """
    with run_lifecycle("replace", output) as report:
        _replace(
            config,
            primerbed,
            primername,
            msapath,
            pm,
            output,
            force,
            mode,
            mask_old_sites,
            region_bedfile,
            enforce_overlaps,
            file_config,
            offline_plots,
            report,
        )
    return report


def _replace(
    config: Config,
    primerbed: pathlib.Path,
    primername: str,
    msapath: pathlib.Path,
    pm: ProgressManager | None,
    output: pathlib.Path,
    force: bool,
    mode: ReplaceRunModes,
    mask_old_sites: bool,
    region_bedfile: pathlib.Path | None,
    enforce_overlaps: bool,
    file_config: dict | None,
    offline_plots: bool,
    report: RunReport,
) -> None:
    OUTPUT_DIR, logger, pm = prepare_run_dir(output, force, config, report, pm)
    if file_config is not None:
        for change in config_changes(file_config, config):
            logger.debug(f"Config param updated: {change}")

    # Update the amplicon size
    logger.info(
        f"Updated min/max amplicon size to {config.amplicon_size_min}/{config.amplicon_size_max}"
    )

    # Read in the bedfile
    bedprimerpairs, headers = read_bedlines_to_bedprimerpairs(primerbed)
    chroms = {bpp.chrom_name for bpp in bedprimerpairs}

    # Read in the MSA
    MSA_INDEX = 0
    msa = MSA(
        name=msapath.stem,
        path=msapath,
        msa_index=MSA_INDEX,
        logger=logger,
        progress_manager=pm,
        config=config,
    )
    local_msa_path = OUTPUT_DIR / "work" / msapath.name
    msa.write_msa_to_file(local_msa_path)
    with open(local_msa_path, "rb") as f:
        msa_checksum = hashlib.file_digest(f, "md5").hexdigest()

    msa_data = dict(file_config.get("msa_data") or {}) if file_config else {}
    if not msa_data:
        msa_data["0"] = {
            "msa_name": msa.name,
            "msa_path": f"work/{msapath.name}",
            "msa_chromname": msa._chrom_name,
            "msa_uuid": msa._uuid,
            "msa_checksum": msa_checksum,
        }

    # Assign all primers with matching chroms to the msa_index
    correct_msa_bpp = 0
    for bpp in bedprimerpairs:
        if bpp.chrom_name == msa._chrom_name:
            correct_msa_bpp += 1
            bpp.msa_index = MSA_INDEX
        # else default is -1

    if correct_msa_bpp == 0:
        raise UsageError(
            f"Chroms found in bedfile ({', '.join([c for c in chroms if c is not None])}) do not match MSA chromname ({msa._chrom_name})."
        )

    bedprimerpairs.sort(key=lambda x: (x.chrom_name, x.amplicon_number))

    # Extract the stem from the primername
    try:
        prefix, ampliconnumber = primername.split("_")[:2]
        primerstem = f"{ampliconnumber}_{prefix}"
    except ValueError:
        raise UsageError(
            f"ERROR: {primername} cannot be parsed using _ as delim"
        ) from None

    # Find primernumber from bedfile
    wanted_pp = None
    for pp in bedprimerpairs:
        if pp.msa_index == MSA_INDEX and pp.match_primer_stem(primerstem):
            wanted_pp = pp
    if wanted_pp is None:
        raise UsageError(
            f"ERROR: {primername} not found in bedfile for chrom {msa._chrom_name}"
        )
    else:
        logger.info("Found amplicon to replace:")
        logger.info(wanted_pp.to_bed())

    # Create the multiplex object.
    msa_dict = {wanted_pp.msa_index: msa}
    match_db = create_matchdb([str(msapath)], config, logger, report)
    match_db.prescreen_msas({}, bedprimerpairs)
    multiplex = Multiplex(config, match_db, msa_dict)

    # Add all primers into the multiplex
    for bpp in bedprimerpairs:
        multiplex.add_primer_pair_to_pool(bpp, bpp.pool, bpp.msa_index)

    # Remove the wanted_pp
    multiplex.remove_primerpair(wanted_pp)
    multiplex.recalculate_coverage()

    required_positions = []
    regions = None
    if region_bedfile is not None:
        regions = [
            RegionParser.from_list(line) for line in read_region_bedfile(region_bedfile)
        ]
        required_positions = uncovered_region_positions(
            [r for r in regions if r.chromname == msa._chrom_name],
            multiplex._coverage[wanted_pp.msa_index],
            wanted_pp.fprimer.end,
            wanted_pp.rprimer.start,
        )
        if required_positions:
            logger.info(
                f"Replacement must cover region positions {required_positions[0]}:{required_positions[-1] + 1}"
            )
        else:
            logger.info("No region coverage is lost by removing the amplicon")

    max_ref_index = max(msa._ref_to_msa)
    findexes = [
        *range(
            msa._ref_to_msa[
                max(0, wanted_pp.rprimer.start - (config.amplicon_size_max * 2))
            ],
            msa._ref_to_msa[wanted_pp.rprimer.start],
        )
    ]
    rindexes = [
        *range(
            msa._ref_to_msa[wanted_pp.fprimer.end],
            msa._ref_to_msa[
                min(
                    max_ref_index,
                    wanted_pp.fprimer.end + config.amplicon_size_max * 2,
                )
            ],
        )
    ]

    # Targeted digestion leads to a mismatch of the indexes.
    # Digest the MSA into FKmers and RKmers
    msa.digest_rs(
        config, (findexes, rindexes), output_dir=OUTPUT_DIR
    )  ## Primer are remapped at this point.

    # See if to hard mask old primer sites
    unwanted_f_ends = {wanted_pp.fprimer.end}
    unwanted_r_starts = {wanted_pp.rprimer.start}

    if mask_old_sites:
        unwanted_f_ends = unwanted_f_ends.union(
            range(min(wanted_pp.fprimer.starts()), wanted_pp.fprimer.end)
        )
        unwanted_r_starts = unwanted_r_starts.union(
            range(wanted_pp.rprimer.start, max(wanted_pp.rprimer.ends()))
        )

    # Remove the primers from old scheme
    msa.fkmers = [fk for fk in msa.fkmers if fk.end not in unwanted_f_ends]
    msa.rkmers = [rk for rk in msa.rkmers if rk.start not in unwanted_r_starts]

    logger.info(f"Digested into {len(msa.fkmers)} FKmers and {len(msa.rkmers)} RKmers")

    # Generate all primerpairs then interaction check
    msa.generate_primerpairs(
        amplicon_size_max=config.amplicon_size_max,
        amplicon_size_min=config.amplicon_size_min,
        dimerscore=config.dimer_score,
    )

    logger.info(f"Generated {len(msa.primerpairs)} possible amplicons")
    report_msa_digest(report, msa)
    if len(msa.primerpairs) == 0:
        message = "Failed to generate amplicons. Please increase amplicon size."
        logger.critical(message)
        report.add_message("error", NO_PRIMERPAIRS, message, chrom=msa.name)
        report.status = STATUS_FAILED
        return

    left_neighbours, right_neighbours = find_neighbours(wanted_pp, bedprimerpairs)
    if enforce_overlaps:
        logger.info(
            f"Found {len(left_neighbours)} left and {len(right_neighbours)} right neighbouring amplicons"
        )

    n_screened = match_db.prescreen_msas(msa_dict)
    logger.info(f"Screened {n_screened:,} primer 3' ends for mispriming")

    valid_pp = []
    for pp in msa.primerpairs:
        if required_positions and not (
            pp.fprimer.end <= required_positions[0]
            and pp.rprimer.start > required_positions[-1]
        ):
            result = PrimerPairCheck.NO_REGION_COVERAGE
            multiplex.check_counts[result] += 1
        elif enforce_overlaps and not (
            (not left_neighbours or overlaps_a_neighbour(pp, left_neighbours))
            and (not right_neighbours or overlaps_a_neighbour(pp, right_neighbours))
        ):
            result = PrimerPairCheck.NO_NEIGHBOUR_OVERLAP
            multiplex.check_counts[result] += 1
        else:
            result = multiplex.check_primerpair_can_be_added(pp, wanted_pp.pool)

        if result == PrimerPairCheck.OK:
            pp.amplicon_number = wanted_pp.amplicon_number
            pp.pool = wanted_pp.pool
            pp.msa_index = wanted_pp.msa_index
            valid_pp.append(pp)

    for table in multiplex.check_tables():
        logger.info(table)

    if len(valid_pp) == 0:
        hint = ""
        if multiplex.check_counts[PrimerPairCheck.NO_NEIGHBOUR_OVERLAP]:
            hint = " Increase the amplicon size or disable overlap enforcement."
        message = f"No valid primerpairs can be added.{hint}"
        logger.critical(message)
        report.pair_checks = multiplex.check_summary()
        report.add_message("error", NO_REPLACEMENT, message, chrom=msa.name)
        report.status = STATUS_FAILED
        return

    # Most uncovered bases gained, then least redundant coverage, then fewest seqs
    coverage = multiplex._coverage[wanted_pp.msa_index]
    valid_pp.sort(
        key=lambda pp: (
            -(~coverage[pp.fprimer.end : pp.rprimer.start]).sum(),
            coverage[pp.fprimer.end : pp.rprimer.start].sum(),
            len(pp.all_seqs()),
        )
    )

    cfg_dict = config.to_dict()
    cfg_dict["msa_data"] = msa_data
    cfg_dict["pair_checks"] = multiplex.check_summary()
    cfg_dict["background_data"] = background_checksums(config.background_genomes)

    if mode == ReplaceRunModes.ListAll:
        report.pair_checks = cfg_dict["pair_checks"]
        lines: list[str] = []
        for i, pp in enumerate(valid_pp, 1):
            lines.append(f"# PrimerPair Option: {i}\n")
            _, bedlines = bf.BedLineParser.from_str(pp.to_bed())
            if regions is not None:
                add_covered_region_attributes(bedlines, [pp], regions)
            lines.append("".join(bl.to_bed() for bl in bedlines))
        primer_bed_str = "".join(lines)
        (OUTPUT_DIR / "primer.bed").write_text(primer_bed_str)
        cfg_dict["primer.bed.md5"] = hashlib.md5(primer_bed_str.encode()).hexdigest()
        (OUTPUT_DIR / "config.json").write_text(
            json.dumps(cfg_dict, sort_keys=True, indent=2) + "\n"
        )
        return

    multiplex.add_primer_pair_to_pool(
        valid_pp[0], valid_pp[0].pool, valid_pp[0].msa_index
    )
    logger.info(f"Added following primerpair to scheme. \n{valid_pp[0].to_bed()}")
    report_multiplex(report, multiplex)
    write_outputs(
        multiplex,
        OUTPUT_DIR,
        cfg_dict,
        logger,
        offline_plots=offline_plots,
        regions=regions,
        pm=pm,
    )
