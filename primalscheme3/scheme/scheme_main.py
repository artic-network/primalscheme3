import hashlib
import pathlib
from collections import Counter

# Interaction checker
from primalscheme3.core.bedfiles import (
    read_in_extra_primers,
)
from primalscheme3.core.config import Config
from primalscheme3.core.errors import DigestionFailNoPrimerPairs, UsageError
from primalscheme3.core.mismatches import background_checksums
from primalscheme3.core.msa import MSA
from primalscheme3.core.outputs import write_outputs
from primalscheme3.core.progress_tracker import PROCESS_SCHEME, ProgressManager
from primalscheme3.core.report import (
    NO_FIRST_PRIMERPAIR,
    NO_KMERS,
    NO_PRIMERPAIRS,
    RunReport,
    create_matchdb,
    prepare_run_dir,
    report_msa_digest,
    report_multiplex,
    run_lifecycle,
)
from primalscheme3.scheme.classes import Scheme, SchemeReturn


def schemecreate(
    msa: list[pathlib.Path],
    output_dir: pathlib.Path,
    config: Config,
    pm: ProgressManager | None,
    force: bool = False,
    input_bedfile: pathlib.Path | None = None,
    offline_plots: bool = True,
) -> RunReport:
    """
    Creates a scheme based on multiple sequence alignments (MSA).

    Returns the run's report, which is also written to work/report.json,
    on failure too.

    Args:
        msa (list[pathlib.Path]): A list of paths to MSA files.
        output_dir (pathlib.Path): The directory where the scheme will be saved.
        config (Config): Configuration settings for scheme creation.
        pm (ProgressManager | None): Optional. A progress manager instance for UI feedback.
        force (bool): If True, existing output directories will be overwritten.
        input_bedfile (pathlib.Path | None): Optional. A path to an input BED file for incorporating specific primer pairs.
        offline_plots (bool): If True, plots will be generated for offline use.

    Raises:
        UsageError: If the inputs are invalid, e.g. the output directory already exists and the force flag is not set.
    """
    with run_lifecycle("scheme", output_dir) as report:
        _schemecreate(
            msa, output_dir, config, pm, force, input_bedfile, offline_plots, report
        )
    return report


def _schemecreate(
    msa: list[pathlib.Path],
    output_dir: pathlib.Path,
    config: Config,
    pm: ProgressManager | None,
    force: bool,
    input_bedfile: pathlib.Path | None,
    offline_plots: bool,
    report: RunReport,
) -> None:
    ARG_MSA = msa

    # Create the Config_dict
    cfg_dict = config.to_dict()

    OUTPUT_DIR, logger, pm = prepare_run_dir(output_dir, force, config, report, pm)

    # Create the mismatch db
    logger.info("Creating the Mismatch Database")
    mismatch_db = create_matchdb([str(x) for x in ARG_MSA], config, logger, report)

    # If the bedfile flag is given add the primers into the scheme
    if input_bedfile is not None:
        bedprimerpairs = read_in_extra_primers(input_bedfile, config, logger)

    # Create a dict full of msa data
    msa_data = {}
    msa_dict: dict[int, MSA] = {}

    msa_has_primerpairs_bool = {msa_index: False for msa_index, _ in enumerate(ARG_MSA)}

    for msa_index, msa_path in enumerate(ARG_MSA):
        msa_data[msa_index] = {}

        # Read in the MSA
        msa_obj = MSA(
            name=msa_path.stem,
            path=msa_path,
            msa_index=msa_index,
            logger=logger,
            progress_manager=pm,
            config=config,
        )

        # copy the msa into the output / work dir
        local_msa_path = OUTPUT_DIR / "work" / msa_path.name
        msa_obj.write_msa_to_file(local_msa_path)

        # Create MSA checksum
        with open(local_msa_path, "rb") as f:
            msa_data[msa_index]["msa_checksum"] = hashlib.file_digest(
                f, "md5"
            ).hexdigest()

        logger.info(
            f"Read in MSA: [blue]{msa_obj._chrom_name}[/blue]\t"
            f"seqs:[green]{msa_obj.array.shape[0]}[/green]\t"
            f"cols:[green]{msa_obj.array.shape[1]}[/green]"
        )

        # Add some msa data to the dict
        msa_data[msa_index]["msa_name"] = msa_obj.name
        msa_data[msa_index]["msa_path"] = str(
            "work/" + msa_path.name
        )  # Write local path
        msa_data[msa_index]["msa_chromname"] = msa_obj._chrom_name
        msa_data[msa_index]["msa_uuid"] = msa_obj._uuid

        # Add the msa to the dict
        msa_dict[msa_index] = msa_obj

    # Check for collisions in the MSA._chrom_names names
    if len({msa_obj._chrom_name for msa_obj in msa_dict.values()}) != len(msa_dict):
        logger.critical("Duplicate chrom names found in MSA data. Exiting.")
        raise UsageError("Duplicate chrom names found in MSA data")

    # Read in all MSAs before digestion
    for msa_index, msa_obj in msa_dict.items():
        # Digest the MSA into FKmers and RKmers
        msa_obj.digest_rs(config, None, output_dir=OUTPUT_DIR)  # Default to one core

        # Add the msa to the scheme
        msa_dict[msa_index] = msa_obj

        if len(msa_obj.fkmers) == 0 or len(msa_obj.rkmers) == 0:
            logger.critical(
                f"No valid FKmers or RKmers found for [blue]{msa_obj._chrom_name}[/blue]"
            )
            report_msa_digest(report, msa_obj)
            report.add_message(
                "error",
                NO_KMERS,
                f"No usable primer sites found for {msa_obj._chrom_name}",
                chrom=msa_obj.name,
            )
            continue

        # Generate all primerpairs then interaction check
        msa_obj.generate_primerpairs(
            amplicon_size_max=config.amplicon_size_max,
            amplicon_size_min=config.amplicon_size_min,
            dimerscore=config.dimer_score,
        )
        logger.info(
            f"[blue]{msa_obj._chrom_name}[/blue]: Generated "
            f"[green]{len(msa_obj.primerpairs)}[/green] possible amplicons"
        )

        report_msa_digest(report, msa_obj)
        if len(msa_obj.primerpairs) == 0:
            logger.critical(
                f"No valid primers found for [blue]{msa_obj._chrom_name}[/blue]"
            )
            report.add_message(
                "error",
                NO_PRIMERPAIRS,
                f"No primer pairs could be made for {msa_obj._chrom_name}",
                chrom=msa_obj.name,
            )
        else:
            msa_has_primerpairs_bool[msa_index] = True

    # Add MSA data into cfg
    cfg_dict["msa_data"] = msa_data

    # If all MSAs have no primers, exit
    if not any(msa_has_primerpairs_bool.values()):
        logger.critical("No valid primers found in any MSA")
        raise DigestionFailNoPrimerPairs("No valid primerpairs found in any MSA")

    # Screen every candidate primer's 3' end against the references once
    n_screened = mismatch_db.prescreen_msas(
        msa_dict, bedprimerpairs if input_bedfile is not None else ()
    )  # type: ignore
    logger.info(f"Screened {n_screened:,} primer 3' ends for mispriming")
    for ref_name, n_sites in mismatch_db.site_counts():
        logger.debug(f"{ref_name}: {n_sites:,} binding sites")
    cfg_dict["background_data"] = background_checksums(config.background_genomes)

    # Create the scheme object early
    scheme = Scheme(config=config, matchDB=mismatch_db, msa_dict=msa_dict)

    msa_chrom_to_index: dict[str, int] = {
        msa._chrom_name: msa_index for msa_index, msa in msa_dict.items()
    }
    # Add the bedprimerpairs into the scheme
    if input_bedfile is not None and bedprimerpairs:  # type: ignore
        # if input_bedfile != None then bedprimerpairs is assigned
        for bedpp in bedprimerpairs:
            # Map the primerpair to the msa via chromname
            bedpp.msa_index = msa_chrom_to_index.get(bedpp.chrom_name, -1)  # type: ignore
            scheme.add_primer_pair_to_pool(bedpp, bedpp.pool, bedpp.msa_index)
            logger.debug(
                f"Added {bedpp.amplicon_prefix} from [blue]{input_bedfile.name}[/blue]",
            )

    # Start the Scheme generation
    for msa_index, msa_obj in msa_dict.items():
        # Set up the pm for the MSA
        scheme_pt = pm.create_sub_progress(
            iter=None, chrom=msa_obj.name, process=PROCESS_SCHEME, leave=False
        )
        walk: Counter[str] = Counter()
        scheme_pt.manual_update(n=0, total=msa_obj.array.shape[1], flush=True)

        while True:
            # Provide the coverage to the progress tracker
            coverage = scheme.get_coverage_percent(msa_index)
            scheme_pt.manual_update(count=coverage if coverage is not None else 0)
            # Update the progress tracker to the current state of the walk
            if scheme._last_pp_added:
                scheme_pt.manual_update(n=scheme._last_pp_added[-1].rprimer.region()[1])

            ol_result = scheme.try_ol_primerpairs(msa_obj.primerpairs, msa_index)
            walk[ol_result.name] += 1
            match ol_result:
                case SchemeReturn.ADDED_OL_PRIMERPAIR:
                    last_pp_added = scheme._last_pp_added[-1]
                    logger.info(
                        "Added [green]overlapping[/green] amplicon for "
                        f"[blue]{msa_obj._chrom_name}[/blue]: {last_pp_added.fprimer.region()[0]}\t"
                        f"{last_pp_added.rprimer.region()[1]}\t{last_pp_added.pool + 1}"
                    )
                    continue
                case SchemeReturn.ADDED_FIRST_PRIMERPAIR:
                    last_pp_added = scheme._last_pp_added[-1]
                    logger.info(
                        "Added [green]first[/green] amplicon for "
                        f"[blue]{msa_obj._chrom_name}[/blue]: {last_pp_added.fprimer.region()[0]}\t"
                        f"{last_pp_added.rprimer.region()[1]}\t{last_pp_added.pool + 1}",
                    )
                    continue
                case SchemeReturn.NO_OL_PRIMERPAIR:
                    pass  # Do nothing move on to next step
                case SchemeReturn.NO_FIRST_PRIMERPAIR:
                    logger.warning(
                        f"No valid primerpairs found for [blue]{msa_obj._chrom_name}[/blue]",
                    )
                    report.add_message(
                        "warning",
                        NO_FIRST_PRIMERPAIR,
                        f"No primer pair could be added for {msa_obj._chrom_name}",
                        chrom=msa_obj.name,
                    )
                    break

            # Try to backtrack
            if config.backtrack:
                logger.info("Backtracking...")
                backtrack_result = scheme.try_backtrack(msa_obj.primerpairs, msa_index)
                walk[backtrack_result.name] += 1
                match backtrack_result:
                    case SchemeReturn.ADDED_BACKTRACKED:
                        last_pp_added = scheme._last_pp_added[-1]
                        logger.info(
                            f"Backtracking allowed [green]overlapping[/green] amplicon for [blue]{msa_obj._chrom_name}[/blue]: "
                            f"{last_pp_added.fprimer.region()[0]}\t{last_pp_added.rprimer.region()[1]}\t{last_pp_added.pool + 1}",
                        )
                        continue
                    case SchemeReturn.NO_BACKTRACK:
                        logger.info(
                            f"Could not backtrack for [blue]{msa_obj._chrom_name}[/blue]",
                        )
                        pass  # Do nothing move on to next step

            # Try and add a walking primer
            walk_result = scheme.try_walk_primerpair(msa_obj.primerpairs, msa_index)
            walk[walk_result.name] += 1
            match walk_result:
                case SchemeReturn.ADDED_WALK_PRIMERPAIR:
                    last_pp_added = scheme._last_pp_added[-1]
                    logger.info(
                        f"Added [yellow]walking[/yellow] amplicon for [blue]{msa_obj._chrom_name}[/blue]: "
                        f"{last_pp_added.fprimer.region()[0]}\t{last_pp_added.rprimer.region()[1]}\t{last_pp_added.pool + 1}",
                    )
                case _:
                    break

        if config.circular:
            circular_result = scheme.try_circular(msa_obj)
            walk[circular_result.name] += 1
            match circular_result:
                case SchemeReturn.ADDED_CIRCULAR:
                    last_pp_added = scheme._last_pp_added[-1]
                    logger.info(
                        f"Added [green]circular[/green] amplicon for [blue]{msa_obj._chrom_name}[/blue]: "
                        f"{last_pp_added.fprimer.region()[0]}\t{last_pp_added.rprimer.region()[1]}\t{last_pp_added.pool + 1}",
                    )
                case SchemeReturn.NO_CIRCULAR:
                    logger.info(
                        f"No [red]circular[/red] amplicon for [blue]{msa_obj._chrom_name}[/blue]"
                    )
        # Close the progress tracker
        scheme_pt.manual_update(n=scheme_pt.total)
        scheme_pt.close()
        report.msa(msa_obj.name)["walk"] = dict(walk)

    for table in scheme.check_tables():
        logger.info(table)
    cfg_dict["pair_checks"] = scheme.check_summary()
    report_multiplex(report, scheme)

    # Write output files
    logger.info("Writing output files")
    write_outputs(
        scheme, OUTPUT_DIR, cfg_dict, logger, offline_plots=offline_plots, pm=pm
    )

    logger.info("Completed Successfully")
