#!/usr/bin/python3
import argparse
import json
import pathlib
from importlib.metadata import version
from typing import Annotated

import typer

# Module imports
from primalscheme3.core.config import (
    DEFAULTS,
    Config,
    MappingType,
    config_options,
    load_cli_config,
)
from primalscheme3.core.downsample import downsample_scheme
from primalscheme3.core.msa import parse_msa
from primalscheme3.core.primer_visual import (
    bedfile_plot_html,
    primer_dct_heatmap,
    primer_mismatch_heatmap,
)
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.core.report import STATUS_FAILED
from primalscheme3.interaction.interaction import (
    visualise_interactions,
)
from primalscheme3.mispriming.mispriming import mispriming_search
from primalscheme3.panel.panel_main import PanelRunModes, panelcreate
from primalscheme3.repair.repair import repair
from primalscheme3.replace.replace import ReplaceRunModes, replace

# Import main functions
from primalscheme3.scheme.scheme_main import schemecreate

## Commands are in the format of
# {pclass}-{mode}
# pclass = panel or scheme

# Example to create a scheme
# scheme-create

# To repair a scheme
# scheme-repair

# To create a panel
# panel-create


def check_path_is_file(value: str | pathlib.Path) -> pathlib.Path:
    if isinstance(value, str):
        value = pathlib.Path(value)
    if not value.is_file():
        raise argparse.ArgumentTypeError(f"No file found at: '{str(value.absolute())}'")
    return value


# Create the main app
app = typer.Typer(name="primalscheme3", no_args_is_help=True)


def check_output_dir(output: pathlib.Path, force: bool):
    if output.exists() and not force:
        raise typer.BadParameter(
            f"--output '{output}' directory already exists. Use --force to overwrite"
        )


def typer_callback_version(value: bool):
    if value:
        version_str = typer.style(
            version("primalscheme3"), fg=typer.colors.GREEN, bold=True
        )
        typer.echo("PrimalScheme3 version: " + version_str)
        raise typer.Exit()


@app.callback()
def primalscheme3(
    value: Annotated[bool, typer.Option] = typer.Option(
        False, "--version", callback=typer_callback_version
    ),
):
    pass


@app.command(
    no_args_is_help=True,
    short_help="Design a tiling amplicon primer scheme across one or more MSAs",
)
def scheme_create(
    msa: Annotated[
        list[pathlib.Path],
        typer.Option(
            help="The MSA to design against. To use multiple MSAs, use multiple --msa flags. (--msa 1.fasta --msa 2.fasta)",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    output: Annotated[
        pathlib.Path,
        typer.Option(
            help="The output directory",
            resolve_path=True,
        ),
    ],
    config: Annotated[
        pathlib.Path | None,
        typer.Option(
            "--config",
            help="Path to a config.json from a previous run (CLI flags override it)",
            exists=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
        ),
    ] = None,
    amplicon_size: Annotated[
        int | None,
        typer.Option(
            help="The size of an amplicon. Min / max size are ± 10 percent [100<=x<=2000]",
            min=100,
            max=2000,
            show_default=str(DEFAULTS.amplicon_size),
        ),
    ] = None,
    bedfile: Annotated[
        pathlib.Path | None,
        typer.Option(
            help="An existing bedfile to add primers to",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ] = None,
    min_overlap: Annotated[
        int | None,
        typer.Option(
            help="min amount of overlap between primers",
            min=0,
            show_default=str(DEFAULTS.min_overlap),
        ),
    ] = None,
    n_pools: Annotated[
        int | None,
        typer.Option(
            help="Number of pools to use",
            min=1,
            show_default=str(DEFAULTS.n_pools),
        ),
    ] = None,
    dimer_score: Annotated[
        float | None,
        typer.Option(
            help="Threshold for dimer interaction",
            show_default=str(DEFAULTS.dimer_score),
        ),
    ] = None,
    min_base_freq: Annotated[
        float | None,
        typer.Option(
            help="Min freq to be included,[0<=x<=1]",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.min_base_freq),
        ),
    ] = None,
    mapping: Annotated[
        MappingType | None,
        typer.Option(
            help="How should the primers in the bedfile be mapped",
            show_default=DEFAULTS.mapping.value,
        ),
    ] = None,
    circular: Annotated[
        bool | None,
        typer.Option(
            "--circular/--no-circular",
            help="Should a circular amplicon be added",
            show_default=str(DEFAULTS.circular),
        ),
    ] = None,
    backtrack: Annotated[
        bool | None,
        typer.Option(
            "--backtrack/--no-backtrack",
            help="Should the algorithm backtrack",
            show_default=str(DEFAULTS.backtrack),
        ),
    ] = None,
    ignore_n: Annotated[
        bool | None,
        typer.Option(
            "--ignore-n/--no-ignore-n",
            help="Should N in the input genomes be ignored",
            show_default=str(DEFAULTS.ignore_n),
        ),
    ] = None,
    force: Annotated[
        bool, typer.Option(help="Override the output directory")
    ] = DEFAULTS.force,
    input_bedfile: Annotated[
        pathlib.Path | None,
        typer.Option(
            help="Path to a primer.bedfile containing the pre-calculated primers"
        ),
    ] = DEFAULTS.input_bedfile,
    high_gc: Annotated[
        bool | None,
        typer.Option(
            "--high-gc/--no-high-gc",
            help="Use high GC primers",
            show_default=str(DEFAULTS.high_gc),
        ),
    ] = None,
    offline_plots: Annotated[
        bool,
        typer.Option(
            "--offline-plots/--online-plots",
            help="Offline plots includes 3Mb of dependencies, so they can be viewed offline",
        ),
    ] = True,
    use_matchdb: Annotated[
        bool | None,
        typer.Option(
            "--use-matchdb/--no-use-matchdb",
            help="Create and use a mispriming database",
            show_default=str(DEFAULTS.use_matchdb),
        ),
    ] = None,
    background_genomes: Annotated[
        list[pathlib.Path] | None,
        typer.Option(
            "--background",
            help="FASTA (plain or gzipped) of a genome to screen primers against for mispriming products. Can be given multiple times",
            exists=True,
            dir_okay=False,
            readable=True,
        ),
    ] = None,
    ncores: Annotated[
        int | None,
        typer.Option(
            help="Number of CPU cores to use during digestion",
            min=1,
            show_default=str(DEFAULTS.ncores),
        ),
    ] = None,
    use_annealing: Annotated[
        bool | None,
        typer.Option(
            "--use-annealing/--use-tm",
            help="Using annealing proportion rather than Tm to calculate primers",
            show_default=str(DEFAULTS.use_annealing),
        ),
    ] = None,
    # Downsample params
    downsample: Annotated[
        bool | None,
        typer.Option(
            "--downsample/--no-downsample",
            help="EXPERIMENTAL: Reduce number of primers in a cloud, keeping those needed to cover the genomes within --downsample-max-dct (predicted ΔCt)",
            show_default=str(DEFAULTS.downsample),
        ),
    ] = None,
    downsample_target: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Proportion of genomes each downsampled cloud must cover (if using downsampling)",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.downsample_target),
        ),
    ] = None,
    downsample_max_dct: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Lowest predicted ΔCt at which a primer still covers a genome (if using downsampling)",
            max=0.0,
            show_default=str(DEFAULTS.downsample_max_dct),
        ),
    ] = None,
    downsample_always_add_prop: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Always keep primers found in at least this proportion of genomes (if using downsampling)",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.downsample_always_add_prop),
        ),
    ] = None,
    primer_scorer_model: Annotated[
        str | None,
        typer.Option(
            help="EXPERIMENTAL: Primer scorer model for downsampling: a bundled model id, or the path to a model's .json manifest",
            show_default=DEFAULTS.primer_scorer_model,
        ),
    ] = None,
):
    """
    Designs a whole-genome tiling overlap primer scheme across one or more
    input MSAs, pooling amplicons to avoid primer-dimers and off-target
    mispriming, and writes BED files, reference FASTA, config, and QC plots.
    """
    # Priority: CLI flags > user --config > defaults
    cfg, _ = load_cli_config(config, locals())

    # Check the output directory
    check_output_dir(output, force)

    # Set up the progress manager
    pm = ProgressManager()
    schemecreate(
        msa=msa,
        output_dir=output,
        config=cfg,
        pm=pm,
        force=force,
        input_bedfile=input_bedfile,
        offline_plots=offline_plots,
    )


@app.command(
    no_args_is_help=True,
    short_help="Find or substitute a replacement primer pair for one amplicon",
)
def replace_primerpair(
    primername: Annotated[
        str, typer.Argument(help="The name of the primer to replace")
    ],
    primerbed: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The bedfile containing the primer to replace",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    msa: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The msa used to create the original primer scheme",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    amplicon_size_max: Annotated[
        int,
        typer.Option(
            help="The max size of an amplicon [100<=x<=2000]", min=100, max=2000
        ),
    ],
    amplicon_size_min: Annotated[
        int,
        typer.Option(
            help="The min size of an amplicon. [100<=x<=2000]", min=100, max=2000
        ),
    ],
    config_path: Annotated[
        pathlib.Path,
        typer.Option(
            "--config-path",
            "--config",
            help="The config.json used to create the original primer scheme",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    output: Annotated[
        pathlib.Path,
        typer.Option(
            help="The output directory",
            resolve_path=True,
        ),
    ],
    mode: Annotated[
        ReplaceRunModes,
        typer.Option(
            help="Select what run mode",
        ),
    ] = ReplaceRunModes.ListAll.value,  # type: ignore
    force: Annotated[
        bool, typer.Option(help="Override the output directory")
    ] = DEFAULTS.force,
    mask_old_sites: Annotated[
        bool,
        typer.Option(
            help="If True prevents replacement primers from spanning old primer regions."
        ),
    ] = True,
):
    """
    Designs replacement primer pairs for a single amplicon in an existing
    primer.bed against its MSA while checking pool dimers and mispriming. Use
    --mode listall to write candidate options to primer.bed, or --mode addbest
    to substitute the top-ranked replacement and regenerate all scheme outputs.
    """

    # Read in the config file
    with open(config_path) as file:
        _cfg: dict = json.load(file)
    # CLI params take priority over the config file
    config = Config(**{**config_options(_cfg), **config_options(locals())})

    # Check the output directory
    check_output_dir(output, force)

    # Set up the progress manager
    pm = ProgressManager()

    report = replace(
        primername=primername,
        config=config,
        primerbed=primerbed,
        msapath=msa,
        pm=pm,
        output=output,
        force=force,
        mode=mode,
        mask_old_sites=mask_old_sites,
        file_config=_cfg,
    )
    if report.status == STATUS_FAILED:
        raise typer.Exit(code=1)


@app.command(
    no_args_is_help=True,
    short_help="Design a targeted or sparse multiplex primer panel across MSAs",
)
def panel_create(
    msa: Annotated[
        list[pathlib.Path],
        typer.Option(
            help="Paths to the MSA files", exists=True, readable=True, resolve_path=True
        ),
    ],
    output: Annotated[
        pathlib.Path,
        typer.Option(
            help="The output directory",
            resolve_path=True,
        ),
    ],
    config: Annotated[
        pathlib.Path | None,
        typer.Option(
            "--config",
            help="Path to a config.json from a previous run (CLI flags override it)",
            exists=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
        ),
    ] = None,
    region_bedfile: Annotated[
        pathlib.Path | None,
        typer.Option(
            help="Path to the bedfile containing the wanted regions",
            readable=True,
            dir_okay=False,
            file_okay=True,
            exists=True,
        ),
    ] = None,
    input_bedfile: Annotated[
        pathlib.Path | None,
        typer.Option(
            help="Path to a primer.bedfile containing the pre-calculated primers",
            readable=True,
            dir_okay=False,
            file_okay=True,
            exists=True,
        ),
    ] = None,
    mode: Annotated[
        PanelRunModes | None,
        typer.Option(
            help="Select what run mode",
            show_default=PanelRunModes.REGION_ONLY.value,
        ),
    ] = None,
    amplicon_size: Annotated[
        int | None,
        typer.Option(
            help="The size of an amplicon",
            show_default=str(DEFAULTS.amplicon_size),
        ),
    ] = None,
    n_pools: Annotated[
        int | None,
        typer.Option(
            help="Number of pools to use",
            min=1,
            show_default=str(DEFAULTS.n_pools),
        ),
    ] = None,
    dimer_score: Annotated[
        float | None,
        typer.Option(
            help="Threshold for dimer interaction",
            show_default=str(DEFAULTS.dimer_score),
        ),
    ] = None,
    min_base_freq: Annotated[
        float | None,
        typer.Option(
            help="Min freq to be included,[0<=x<=1]",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.min_base_freq),
        ),
    ] = None,
    mapping: Annotated[
        MappingType | None,
        typer.Option(
            help="How should the primers in the bedfile be mapped",
            show_default=DEFAULTS.mapping.value,
        ),
    ] = None,
    max_amplicons: Annotated[
        int | None, typer.Option(help="Max number of amplicons to create", min=1)
    ] = None,
    max_amplicons_msa: Annotated[
        int | None, typer.Option(help="Max number of amplicons for each MSA", min=1)
    ] = None,
    max_amplicons_region_group: Annotated[
        int | None,
        typer.Option(help="Max number of amplicons for each region", min=1),
    ] = None,
    force: Annotated[bool, typer.Option(help="Override the output directory")] = False,
    high_gc: Annotated[
        bool | None,
        typer.Option(
            "--high-gc/--no-high-gc",
            help="Use high GC primers",
            show_default=str(DEFAULTS.high_gc),
        ),
    ] = None,
    offline_plots: Annotated[
        bool,
        typer.Option(
            "--offline-plots/--online-plots",
            help="Offline plots includes 3Mb of dependencies, so they can be viewed offline",
        ),
    ] = True,
    use_matchdb: Annotated[
        bool | None,
        typer.Option(
            "--use-matchdb/--no-use-matchdb",
            help="Create and use a mispriming database",
            show_default=str(DEFAULTS.use_matchdb),
        ),
    ] = None,
    background_genomes: Annotated[
        list[pathlib.Path] | None,
        typer.Option(
            "--background",
            help="FASTA (plain or gzipped) of a genome to screen primers against for mispriming products. Can be given multiple times",
            exists=True,
            dir_okay=False,
            readable=True,
        ),
    ] = None,
    ncores: Annotated[
        int | None,
        typer.Option(
            help="Number of CPU cores to use during digestion",
            min=1,
            show_default=str(DEFAULTS.ncores),
        ),
    ] = None,
    use_annealing: Annotated[
        bool | None,
        typer.Option(
            "--use-annealing/--use-tm",
            help="Using annealing proportion rather than Tm to calculate primers",
            show_default=str(DEFAULTS.use_annealing),
        ),
    ] = None,
    # Downsample params
    downsample: Annotated[
        bool | None,
        typer.Option(
            "--downsample/--no-downsample",
            help="EXPERIMENTAL: Reduce number of primers in a cloud, keeping those needed to cover the genomes within --downsample-max-dct (predicted ΔCt)",
            show_default=str(DEFAULTS.downsample),
        ),
    ] = None,
    downsample_target: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Proportion of genomes each downsampled cloud must cover (if using downsampling)",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.downsample_target),
        ),
    ] = None,
    downsample_max_dct: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Lowest predicted ΔCt at which a primer still covers a genome (if using downsampling)",
            max=0.0,
            show_default=str(DEFAULTS.downsample_max_dct),
        ),
    ] = None,
    downsample_always_add_prop: Annotated[
        float | None,
        typer.Option(
            help="EXPERIMENTAL: Always keep primers found in at least this proportion of genomes (if using downsampling)",
            min=0.0,
            max=1.0,
            show_default=str(DEFAULTS.downsample_always_add_prop),
        ),
    ] = None,
    primer_scorer_model: Annotated[
        str | None,
        typer.Option(
            help="EXPERIMENTAL: Primer scorer model for downsampling: a bundled model id, or the path to a model's .json manifest",
            show_default=DEFAULTS.primer_scorer_model,
        ),
    ] = None,
):
    """
    Designs a non-tiling multiplex primer panel across one or more MSAs.
    Supports targeting user-supplied regions (--mode region-only), maximising
    coverage of high-entropy regions (--mode entropy), or spacing amplicons
    evenly across each genome (--mode equal).
    """
    # Priority: CLI flags > user --config > defaults
    cfg, file_cfg = load_cli_config(config, locals())

    resolved_mode = mode
    if resolved_mode is None:
        raw_mode = file_cfg.get("mode")
        if raw_mode in {m.value for m in PanelRunModes}:
            resolved_mode = PanelRunModes(raw_mode)
        else:
            resolved_mode = PanelRunModes.REGION_ONLY

    resolved_max_amplicons = (
        max_amplicons if max_amplicons is not None else file_cfg.get("max_amplicons")
    )
    resolved_max_amplicons_msa = (
        max_amplicons_msa
        if max_amplicons_msa is not None
        else file_cfg.get("max_amplicons_msa")
    )
    resolved_max_amplicons_region_group = (
        max_amplicons_region_group
        if max_amplicons_region_group is not None
        else file_cfg.get("max_amplicons_region_group")
    )

    # Check the output directory
    check_output_dir(output, force)

    # Set up the progress manager
    pm = ProgressManager()

    panelcreate(
        msa=msa,
        output_dir=output,
        region_bedfile=region_bedfile,
        input_bedfile=input_bedfile,
        mode=resolved_mode,
        config=cfg,
        pm=pm,
        max_amplicons=resolved_max_amplicons,
        max_amplicons_msa=resolved_max_amplicons_msa,
        max_amplicons_region_group=resolved_max_amplicons_region_group,
        force=force,
        offline_plots=offline_plots,
    )


@app.command(
    no_args_is_help=True,
    short_help="Report thermodynamic primer-dimer interactions within each pool",
)
def interactions(
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="Path to the bedfile",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    threshold: Annotated[
        float,
        typer.Option(
            help="Only show interactions more severe (Lower score) than this value",
        ),
    ] = -26.0,
):
    """
    Screens all primers in a primer.bed for intra-pool primer-dimer
    interactions below --threshold (dG) and prints interacting primer pairs.
    """
    visualise_interactions(bedfile, threshold)


@app.command(
    no_args_is_help=True,
    short_help="Screen a bedfile for off-target binding and products in background FASTAs",
)
def mispriming(
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="Path to the bedfile",
            exists=True,
            readable=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    background: Annotated[
        list[pathlib.Path],
        typer.Option(
            "--background",
            help="FASTAs (plain or gzipped) to search. Each record is searched independently in its own ungapped 0-based coordinates ('-' gaps stripped). Only records whose sequence ID matches the bedfile chrom at the expected ungapped position are marked on_target; non-reference records in an MSA are treated as separate contigs so their intended amplicons are reported as products",
            exists=True,
            readable=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    all_hits: Annotated[
        bool,
        typer.Option(
            "--all-hits",
            help="Report every binding site (0-based ungapped 3' end coordinate per contig), rather than the products",
        ),
    ] = False,
    kmer_size: Annotated[
        int,
        typer.Option(
            help="Length of the primers' 3' end that must match", min=1, max=32
        ),
    ] = DEFAULTS.primer_size_min,
    fuzzy: Annotated[
        bool, typer.Option(help="Allow one mismatch in the 3' end kmer")
    ] = DEFAULTS.mismatch_fuzzy,
    product_size: Annotated[
        int | None,
        typer.Option(
            help="Report products shorter than this. Defaults to twice the longest amplicon in the bedfile",
            min=1,
        ),
    ] = None,
    output: Annotated[
        pathlib.Path | None,
        typer.Option(help="Write the TSV here, rather than stdout", dir_okay=False),
    ] = None,
):
    """
    Searches background FASTAs for where a bedfile's primers bind, and the
    products primers in each pool would amplify. Every FASTA record is scanned
    ungapped as an independent contig (0-based 3' end coordinates); intended
    amplicons are only suppressed where contig ID and ungapped position match
    the bedfile (non-reference genomes in an MSA are reported as products).
    """
    tsv = mispriming_search(
        bedfile=bedfile,
        background_paths=background,
        kmer_size=kmer_size,
        fuzzy=fuzzy,
        max_size=product_size,
        all_hits=all_hits,
    )
    if output is None:
        typer.echo(tsv, nl=False)
    else:
        output.write_text(tsv)


@app.command(
    no_args_is_help=True,
    short_help="Add variant primers at existing sites to cover new mutations in an MSA",
)
def repair_mode(
    bedfile: Annotated[
        pathlib.Path,
        typer.Option(
            help="Path to the bedfile",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    msa: Annotated[
        pathlib.Path,
        typer.Option(
            help="An MSA, with the reference.fasta, aligned to any new genomes with mutations",
            exists=True,
            readable=True,
            resolve_path=True,
        ),
    ],
    output: Annotated[
        pathlib.Path, typer.Option(help="The output directory", dir_okay=True)
    ],
    config: Annotated[
        pathlib.Path | None,
        typer.Option(
            "--config",
            help="Path to the config.json (optional; uses default parameters if omitted)",
            exists=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
        ),
    ] = None,
    force: Annotated[bool, typer.Option(help="Override the output directory")] = False,
    min_base_freq: Annotated[
        float | None,
        typer.Option(
            help="Min frequency for a variant to be added [0<=x<=1]. Defaults to config.json",
            min=0.0,
            max=1.0,
        ),
    ] = None,
    offline_plots: Annotated[
        bool,
        typer.Option(
            "--offline-plots/--online-plots",
            help="Offline plots includes 3Mb of dependencies, so they can be viewed offline",
        ),
    ] = True,
):
    """
    Checks existing primer sites against a new MSA containing the original
    reference and variant genomes, adds valid pool-compatible primers for
    uncovered mutations (with a new repair UUID while keeping existing primer
    names unchanged), and writes an updated primer.bed, primer.html, and
    config.json.
    """
    # Set up the progress manager
    pm = ProgressManager()

    repair(
        config_path=config,
        bedfile_path=bedfile,
        force=force,
        pm=pm,
        output_dir=output,
        msa_path=msa,
        min_base_freq=min_base_freq,
        offline_plots=offline_plots,
    )


@app.command(
    no_args_is_help=True,
    short_help="Plot a per-genome primer mismatch heatmap for a bedfile and MSA",
)
def visualise_primer_mismatches(
    msa: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The MSA used to design the scheme",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The bedfile containing the primers",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    output: Annotated[
        pathlib.Path,
        typer.Option(help="Output location of the plot", dir_okay=False, writable=True),
    ] = pathlib.Path("primer.html"),
    include_seqs: Annotated[
        bool,
        typer.Option(help="Reduces plot filesize, by excluding primer sequences"),
    ] = True,
    offline_plots: Annotated[
        bool,
        typer.Option(
            help="Includes 3Mb of dependencies into the plots, so they can be viewed offline"
        ),
    ] = True,
):
    """
    Generates an interactive HTML heatmap of minimum base mismatches between
    each primer cloud in a primer.bed and every genome in an MSA (grouping
    mixed-UUID and hemi-nested alternates per site).
    """

    array, seqdict = parse_msa(msa)

    with open(output, "w") as outfile:
        outfile.write(
            primer_mismatch_heatmap(
                array=array,
                seqdict=seqdict,
                bedfile=bedfile,
                offline_plots=offline_plots,
                include_seqs=include_seqs,
            )
        )


@app.command(
    no_args_is_help=True,
    short_help="Plot predicted primer mismatch ΔCt penalties for a bedfile and MSA",
)
def visualise_primer_dct(
    msa: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The MSA used to design the scheme",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The bedfile containing the primers",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    model: Annotated[
        str,
        typer.Option(
            help="Primer scorer model: a bundled model id, or the path to a model's .json manifest",
        ),
    ] = DEFAULTS.primer_scorer_model,
    output: Annotated[
        pathlib.Path,
        typer.Option(help="Output location of the plot", dir_okay=False, writable=True),
    ] = pathlib.Path("primer_dct.html"),
    include_seqs: Annotated[
        bool,
        typer.Option(help="Reduces plot filesize, by excluding primer sequences"),
    ] = True,
    offline_plots: Annotated[
        bool,
        typer.Option(
            help="Includes 3Mb of dependencies into the plots, so they can be viewed offline"
        ),
    ] = True,
):
    """
    Generates an interactive HTML heatmap of predicted PCR ΔCt penalties
    between each primer cloud in a primer.bed and every genome in an MSA
    using a primer scorer model.
    """
    config = Config(primer_scorer_model=model)

    array, seqdict = parse_msa(msa)

    with open(output, "w") as outfile:
        outfile.write(
            primer_dct_heatmap(
                array=array,
                seqdict=seqdict,
                bedfile=bedfile,
                config=config,
                offline_plots=offline_plots,
                include_seqs=include_seqs,
            )
        )


@app.command(
    no_args_is_help=True,
    short_help="Plot amplicon layout and primer positions along a reference genome",
)
def visualise_bedfile(
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The bedfile containing the primers",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    ref_id: Annotated[str, typer.Option(help="The reference genome ID")],
    ref_path: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The reference.fasta file containing the --ref-id genome",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    output: Annotated[
        pathlib.Path,
        typer.Option(help="Output location of the plot", dir_okay=False, writable=True),
    ] = pathlib.Path("bedfile.html"),
):
    """
    Generates an interactive HTML plot of amplicon spans, pools, and primer
    positions from a primer.bed against a reference genome FASTA.
    """
    import dnaio

    refs = []
    ref_genome: str | None = None

    # Find the wanted file
    with dnaio.open(ref_path, mode="r") as ref_file:
        for record in ref_file:
            refs.append(record.id)

            # See if wanted genome
            if record.id == ref_id:
                ref_genome = record.sequence

    if ref_genome is None:
        raise typer.BadParameter(
            f"Reference genome ID '{ref_id}' not found in '{ref_path}'. Options: {', '.join(refs)}"
        )

    with open(output, "w") as outfile:
        outfile.write(
            bedfile_plot_html(bedfile=bedfile, ref_name=ref_id, ref_seq=ref_genome)
        )


@app.command(
    no_args_is_help=True,
    hidden=True,
    short_help="Downsample primer clouds in an existing bedfile using predicted ΔCt",
)
def downsample_existing_scheme(
    bedfile: Annotated[
        pathlib.Path,
        typer.Argument(
            help="The bedfile containing the primers",
            readable=True,
            exists=True,
            dir_okay=False,
            resolve_path=True,
        ),
    ],
    config: Annotated[
        pathlib.Path | None,
        typer.Option(
            "--config",
            help="Path to a config.json from a previous run (CLI flags override it)",
            exists=True,
            dir_okay=False,
            readable=True,
            resolve_path=True,
        ),
    ] = None,
    downsample_target: Annotated[
        float | None,
        typer.Option(min=0, max=1, show_default=str(DEFAULTS.downsample_target)),
    ] = None,
    downsample_max_dct: Annotated[
        float | None,
        typer.Option(
            help="Lowest ΔCt at which a primer still covers a variant",
            show_default=str(DEFAULTS.downsample_max_dct),
        ),
    ] = None,
    primer_scorer_model: Annotated[
        str | None,
        typer.Option(
            help="Primer scorer model: a bundled model id, or the path to a model's .json manifest",
            show_default=DEFAULTS.primer_scorer_model,
        ),
    ] = None,
    visualise: Annotated[
        bool,
        typer.Option(help="Will print graph visualisations of downsampling"),
    ] = False,
):
    """Reduces primer cloud size in an existing primer.bed while keeping genome coverage within --downsample-max-dct using the primer scorer's ΔCt predictions, writing the downsampled BED to stdout."""

    cfg, _ = load_cli_config(config, locals())
    cfg.downsample = True

    print(downsample_scheme(bedfile, cfg, visualise).to_str(), end="")


if __name__ == "__main__":
    app()
