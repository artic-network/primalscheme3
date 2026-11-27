import hashlib
import json
import pathlib
from time import sleep

import dnaio

from primalscheme3.core.config import MappingType
from primalscheme3.core.create_report_data import generate_all_plotdata
from primalscheme3.core.create_reports import generate_all_plots_html
from primalscheme3.core.errors import UsageError
from primalscheme3.core.mapping import generate_consensus, generate_reference
from primalscheme3.core.multiplex import Multiplex
from primalscheme3.core.primer_visual import (
    MISMATCH_TSV_HEADER,
    mismatch_heatmap_html,
    mismatch_tsv_rows,
    plot_primer_thermo_profile_html,
    primer_mismatches,
)
from primalscheme3.core.progress_tracker import (
    CHROM_FILE_CREATION,
    PROCESS_OUTPUTS,
    ProgressManager,
)
from primalscheme3.core.regions import Region

OUTPUT_STEPS = 7


def write_outputs(
    multiplex: Multiplex,
    output_dir: pathlib.Path,
    cfg_dict: dict,
    logger,
    offline_plots: bool = False,
    regions: list[Region] | None = None,
    pm: ProgressManager | None = None,
) -> None:
    """
    Writes the primer and amplicon beds, reference, config, qc and plots for a finished multiplex
    """
    config = multiplex.config
    msa_dict = multiplex._msa_dict

    progress = None
    if pm is not None:
        progress = pm.create_sub_progress(
            iter=None,
            chrom=CHROM_FILE_CREATION,
            process=PROCESS_OUTPUTS,
            leave=False,
            bar_format="{l_bar}{bar}",
            unit="%",
        )
        progress.manual_update(n=0, total=OUTPUT_STEPS)

    primer_bed_str = multiplex.to_bed(regions=regions)
    (output_dir / "primer.bed").write_text(primer_bed_str)
    if progress:
        progress.manual_update(n=1, update=True)

    amp_bed_str = multiplex.to_amplicons(trim_primers=False)
    (output_dir / "amplicon.bed").write_text(amp_bed_str)
    (output_dir / "primertrim.amplicon.bed").write_text(
        multiplex.to_amplicons(trim_primers=True)
    )
    if progress:
        progress.manual_update(n=2, update=True)

    with dnaio.FastaWriter(
        output_dir / "reference.fasta", line_length=60
    ) as reference_outfile:
        for msa_obj in msa_dict.values():
            if config.mapping == MappingType.FIRST:
                seq_str = generate_reference(msa_obj.array)
            elif config.mapping == MappingType.CONSENSUS:
                seq_str = generate_consensus(msa_obj.array)
            else:
                raise ValueError("Mapping must be 'first' or 'consensus'")
            reference_outfile.write(
                dnaio.SequenceRecord(name=msa_obj._chrom_name, sequence=seq_str)
            )
    if progress:
        progress.manual_update(n=3, update=True)

    cfg_dict["primer.bed.md5"] = hashlib.md5(primer_bed_str.encode()).hexdigest()
    cfg_dict["amplicon.bed.md5"] = hashlib.md5(amp_bed_str.encode()).hexdigest()
    cfg_dict["reference.fasta.md5"] = hashlib.md5(
        (output_dir / "reference.fasta").read_bytes()
    ).hexdigest()
    # Set during downsampling, after cfg_dict was taken
    cfg_dict["primer_scorer_model"] = config.primer_scorer_model
    cfg_dict["primer_scorer_model_sha256"] = config.primer_scorer_model_sha256
    primer_counts = multiplex.primer_counts()
    cfg_dict["primer_counts"] = primer_counts
    pool_summary = ", ".join(
        f"pool {pool}: {count}" for pool, count in primer_counts["per_pool"].items()
    )
    logger.info(f"Primers: {primer_counts['total']} total ({pool_summary})")
    (output_dir / "config.json").write_text(
        json.dumps(cfg_dict, sort_keys=True, indent=2) + "\n"
    )
    if progress:
        progress.manual_update(n=4, update=True)

    qc_data = {}
    for msa_index, msa_obj in msa_dict.items():
        qc_data[msa_obj.name] = {
            "coverage": multiplex.get_coverage_percent(msa_index),
            "n_amplicons": len(
                [x for x in multiplex._last_pp_added if x.msa_index == msa_index]
            ),
            "n_gaps": len(multiplex.get_coverage_gaps(msa_index)),
        }
    (output_dir / "work" / "qc.json").write_text(
        json.dumps(qc_data, sort_keys=True, indent=2) + "\n"
    )

    (output_dir / "work" / "primer_thermo.html").write_text(
        plot_primer_thermo_profile_html(
            output_dir / "primer.bed",
            config,
            offline_plots=offline_plots,
        )
    )

    plot_data = generate_all_plotdata(
        list(msa_dict.values()),
        output_dir / "work",
        last_pp_added=multiplex._last_pp_added,
    )
    if progress:
        progress.manual_update(n=5, update=True)

    (output_dir / "plot.html").write_text(
        generate_all_plots_html(plot_data, output_dir, offline_plots=offline_plots)
    )
    if progress:
        progress.manual_update(n=6, update=True)

    mismatch_rows = []
    with open(output_dir / "primer.html", "w") as outfile:
        for i, msa_obj in enumerate(msa_dict.values()):
            try:
                mismatches = primer_mismatches(
                    array=msa_obj.array,
                    seqdict=msa_obj._seq_dict,
                    bedfile=output_dir / "primer.bed",
                    mapping=config.mapping,
                )
            except UsageError:
                logger.warning(
                    f"No Primers found for {msa_obj._chrom_name}. Skipping Plot!"
                )
                continue
            outfile.write(
                mismatch_heatmap_html(
                    mismatches,
                    offline_plots=True if offline_plots and i == 0 else False,
                )
            )
            mismatch_rows.append(mismatch_tsv_rows(mismatches))
    (output_dir / "work" / "primer_mismatches.tsv").write_text(
        MISMATCH_TSV_HEADER + "\n" + "".join(mismatch_rows)
    )

    if progress:
        progress.manual_update(n=OUTPUT_STEPS, update=True)
        sleep(0.5)  # Sleep to allow the progress bar to finish
        progress.close()
