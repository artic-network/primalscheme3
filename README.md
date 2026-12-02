# Primalscheme3

[![CI](https://github.com/ChrisgKent/primalscheme3/actions/workflows/pytest.yml/badge.svg)](https://github.com/ChrisgKent/primalscheme3/actions/workflows/pytest.yml) [![Generic badge](https://img.shields.io/badge/DOI-10.1101/2024.12.20.629611-blue.svg)](https://doi.org/10.1101/2024.12.20.629611)

This is a command-line interface tool that generates a primer scheme from a Multiple Sequence Alignment (MSA) file, utilising degenerate primers to handle variation in the genomes.

## Installation

Via pip!
```
pip install primalscheme3
```

From source 
```         
git clone https://github.com/artic-network/primalscheme3
cd primalscheme3
uv sync
uv run primalscheme3
```

For calling primalscheme3 from Python, see [Using primalscheme3 as a library](docs/library.md).

# `PrimalScheme3`

> **Repeating a run with `--config`:** `scheme-create`, `panel-create`, `repair-mode` (where `--config` is optional), and `replace-primerpair` (`--config` / `--config-path`) all follow **`CLI flags > --config file > defaults`** precedence. Run-specific fields (`output`, `force`, `version`, `input_bedfile`, `background_genomes`) are not inherited from `--config`, derived bounds are recomputed when `--amplicon-size` or `--high-gc` is overridden, and every modified parameter is logged to `work/file.log` as `Config param updated: key: old -> new`.

**Usage**:

```console
$ primalscheme3 [OPTIONS] COMMAND [ARGS]...
```

**Options**:

* `--version`
* `--install-completion`: Install completion for the current shell.
* `--show-completion`: Show completion for the current shell, to copy it or customize the installation.
* `--help`: Show this message and exit.

**Commands**:

* `scheme-create`: Design a tiling amplicon primer scheme across one or more MSAs
* `replace-primerpair`: Find or substitute a replacement primer pair for one amplicon
* `panel-create`: Design a targeted or sparse multiplex primer panel across MSAs
* `interactions`: Report thermodynamic primer-dimer interactions within each pool
* `mispriming`: Screen a bedfile for off-target binding and products in background FASTAs
* `repair-mode`: Add variant primers at existing sites to cover new mutations in an MSA
* `visualise-primer-mismatches`: Plot a per-genome primer mismatch heatmap for a bedfile and MSA
* `visualise-primer-dct`: Plot predicted primer mismatch ΔCt penalties for a bedfile and MSA
* `visualise-bedfile`: Plot amplicon layout and primer positions along a reference genome

## `primalscheme3 scheme-create`

Designs a whole-genome tiling overlap primer scheme across one or more
input MSAs, pooling amplicons to avoid primer-dimers and off-target
mispriming, and writes BED files, reference FASTA, config, and QC plots.

**Usage**:

```console
$ primalscheme3 scheme-create [OPTIONS]
```

**Options**:

* `--msa <path>`: The MSA to design against. To use multiple MSAs, use multiple --msa flags. (--msa 1.fasta --msa 2.fasta)  [required]
* `--output <path>`: The output directory  [required]
* `--config <file>`: Path to a config.json from a previous run (CLI flags override it)
* `--amplicon-size <int range>`: The size of an amplicon. Min / max size are ± 10 percent [100&lt;=x&lt;=2000]  [default: (400); 100&lt;=x&lt;=2000]
* `--bedfile <path>`: An existing bedfile to add primers to
* `--min-overlap <int range>`: min amount of overlap between primers  [default: (10); x&gt;=0]
* `--n-pools <int range>`: Number of pools to use  [default: (2); x&gt;=1]
* `--dimer-score <float>`: Threshold for dimer interaction  [default: (-26.0)]
* `--min-base-freq <float range>`: Min freq to be included,[0&lt;=x&lt;=1]  [default: (0.0); 0.0&lt;=x&lt;=1.0]
* `--mapping <first|consensus>`: How should the primers in the bedfile be mapped  [default: (first)]
* `--circular / --no-circular`: Should a circular amplicon be added  [default: (False)]
* `--backtrack / --no-backtrack`: Should the algorithm backtrack  [default: (False)]
* `--ignore-n / --no-ignore-n`: Should N in the input genomes be ignored  [default: (False)]
* `--force / --no-force`: Override the output directory  [default: no-force]
* `--input-bedfile <path>`: Path to a primer.bedfile containing the pre-calculated primers
* `--high-gc / --no-high-gc`: Use high GC primers  [default: (False)]
* `--offline-plots / --online-plots`: Offline plots includes 3Mb of dependencies, so they can be viewed offline  [default: offline-plots]
* `--use-matchdb / --no-use-matchdb`: Create and use a mispriming database  [default: (True)]
* `--background <file>`: FASTA (plain or gzipped) of a genome to screen primers against for mispriming products. Can be given multiple times
* `--ncores <int range>`: Number of CPU cores to use during digestion  [default: (1); x&gt;=1]
* `--use-annealing / --use-tm`: Using annealing proportion rather than Tm to calculate primers  [default: (False)]
* `--downsample / --no-downsample`: EXPERIMENTAL: Reduce number of primers in a cloud, keeping those needed to cover the genomes within --downsample-max-dct (predicted ΔCt)  [default: (False)]
* `--downsample-target <float range>`: EXPERIMENTAL: Proportion of genomes each downsampled cloud must cover (if using downsampling)  [default: (0.99); 0.0&lt;=x&lt;=1.0]
* `--downsample-max-dct <float range>`: EXPERIMENTAL: Lowest predicted ΔCt at which a primer still covers a genome (if using downsampling)  [default: (-2.0); x&lt;=0.0]
* `--downsample-always-add-prop <float range>`: EXPERIMENTAL: Always keep primers found in at least this proportion of genomes (if using downsampling)  [default: (0.25); 0.0&lt;=x&lt;=1.0]
* `--primer-scorer-model <str>`: EXPERIMENTAL: Primer scorer model for downsampling: a bundled model id, or the path to a model&#x27;s .json manifest  [default: (q5_dct_v1)]
* `--help`: Show this message and exit.

## `primalscheme3 replace-primerpair`

Designs replacement primer pairs for a single amplicon in an existing
primer.bed against its MSA while checking pool dimers and mispriming. Use
--mode listall to write candidate options to primer.bed, or --mode addbest
to substitute the top-ranked replacement and regenerate all scheme outputs.

**Usage**:

```console
$ primalscheme3 replace-primerpair [OPTIONS] {primername} {primerbed} {msa}
```

**Arguments**:

* `primername`: The name of the primer to replace  [required]
* `primerbed`: The bedfile containing the primer to replace  [required]
* `msa`: The msa used to create the original primer scheme  [required]

**Options**:

* `--amplicon-size-max <int range>`: The max size of an amplicon [100&lt;=x&lt;=2000]  [100&lt;=x&lt;=2000; required]
* `--amplicon-size-min <int range>`: The min size of an amplicon. [100&lt;=x&lt;=2000]  [100&lt;=x&lt;=2000; required]
* `--config-path, --config <path>`: The config.json used to create the original primer scheme  [required]
* `--output <path>`: The output directory  [required]
* `--mode <addbest|listall>`: Select what run mode  [default: listall]
* `--force / --no-force`: Override the output directory  [default: no-force]
* `--mask-old-sites / --no-mask-old-sites`: If True prevents replacement primers from spanning old primer regions.  [default: mask-old-sites]
* `--help`: Show this message and exit.

## `primalscheme3 panel-create`

Designs a non-tiling multiplex primer panel across one or more MSAs.
Supports targeting user-supplied regions (--mode region-only), maximising
coverage of high-entropy regions (--mode entropy), or spacing amplicons
evenly across each genome (--mode equal).

**Usage**:

```console
$ primalscheme3 panel-create [OPTIONS]
```

**Options**:

* `--msa <path>`: Paths to the MSA files  [required]
* `--output <path>`: The output directory  [required]
* `--config <file>`: Path to a config.json from a previous run (CLI flags override it)
* `--region-bedfile <file>`: Path to the bedfile containing the wanted regions
* `--input-bedfile <file>`: Path to a primer.bedfile containing the pre-calculated primers
* `--mode <entropy|region-only|equal>`: Select what run mode  [default: (region-only)]
* `--amplicon-size <int>`: The size of an amplicon  [default: (400)]
* `--n-pools <int range>`: Number of pools to use  [default: (2); x&gt;=1]
* `--dimer-score <float>`: Threshold for dimer interaction  [default: (-26.0)]
* `--min-base-freq <float range>`: Min freq to be included,[0&lt;=x&lt;=1]  [default: (0.0); 0.0&lt;=x&lt;=1.0]
* `--mapping <first|consensus>`: How should the primers in the bedfile be mapped  [default: (first)]
* `--max-amplicons <int range>`: Max number of amplicons to create  [x&gt;=1]
* `--max-amplicons-msa <int range>`: Max number of amplicons for each MSA  [x&gt;=1]
* `--max-amplicons-region-group <int range>`: Max number of amplicons for each region  [x&gt;=1]
* `--force / --no-force`: Override the output directory  [default: no-force]
* `--high-gc / --no-high-gc`: Use high GC primers  [default: (False)]
* `--offline-plots / --online-plots`: Offline plots includes 3Mb of dependencies, so they can be viewed offline  [default: offline-plots]
* `--use-matchdb / --no-use-matchdb`: Create and use a mispriming database  [default: (True)]
* `--background <file>`: FASTA (plain or gzipped) of a genome to screen primers against for mispriming products. Can be given multiple times
* `--ncores <int range>`: Number of CPU cores to use during digestion  [default: (1); x&gt;=1]
* `--use-annealing / --use-tm`: Using annealing proportion rather than Tm to calculate primers  [default: (False)]
* `--downsample / --no-downsample`: EXPERIMENTAL: Reduce number of primers in a cloud, keeping those needed to cover the genomes within --downsample-max-dct (predicted ΔCt)  [default: (False)]
* `--downsample-target <float range>`: EXPERIMENTAL: Proportion of genomes each downsampled cloud must cover (if using downsampling)  [default: (0.99); 0.0&lt;=x&lt;=1.0]
* `--downsample-max-dct <float range>`: EXPERIMENTAL: Lowest predicted ΔCt at which a primer still covers a genome (if using downsampling)  [default: (-2.0); x&lt;=0.0]
* `--downsample-always-add-prop <float range>`: EXPERIMENTAL: Always keep primers found in at least this proportion of genomes (if using downsampling)  [default: (0.25); 0.0&lt;=x&lt;=1.0]
* `--primer-scorer-model <str>`: EXPERIMENTAL: Primer scorer model for downsampling: a bundled model id, or the path to a model&#x27;s .json manifest  [default: (q5_dct_v1)]
* `--help`: Show this message and exit.

## `primalscheme3 interactions`

Screens all primers in a primer.bed for intra-pool primer-dimer
interactions below --threshold (dG) and prints interacting primer pairs.

**Usage**:

```console
$ primalscheme3 interactions [OPTIONS] {bedfile}
```

**Arguments**:

* `bedfile`: Path to the bedfile  [required]

**Options**:

* `--threshold <float>`: Only show interactions more severe (Lower score) than this value  [default: -26.0]
* `--help`: Show this message and exit.

## `primalscheme3 mispriming`

Searches background FASTAs for where a bedfile&#x27;s primers bind, and the
products primers in each pool would amplify. Every FASTA record is scanned
ungapped as an independent contig (0-based 3&#x27; end coordinates); intended
amplicons are only suppressed where contig ID and ungapped position match
the bedfile (non-reference genomes in an MSA are reported as products).

**Usage**:

```console
$ primalscheme3 mispriming [OPTIONS] {bedfile}
```

**Arguments**:

* `bedfile`: Path to the bedfile  [required]

**Options**:

* `--background <file>`: FASTAs (plain or gzipped) to search. Each record is searched independently in its own ungapped 0-based coordinates (&#x27;-&#x27; gaps stripped). Only records whose sequence ID matches the bedfile chrom at the expected ungapped position are marked on_target; non-reference records in an MSA are treated as separate contigs so their intended amplicons are reported as products  [required]
* `--all-hits`: Report every binding site (0-based ungapped 3&#x27; end coordinate per contig), rather than the products
* `--kmer-size <int range>`: Length of the primers&#x27; 3&#x27; end that must match  [default: 19; 1&lt;=x&lt;=32]
* `--fuzzy / --no-fuzzy`: Allow one mismatch in the 3&#x27; end kmer  [default: fuzzy]
* `--product-size <int range>`: Report products shorter than this. Defaults to twice the longest amplicon in the bedfile  [x&gt;=1]
* `--output <file>`: Write the TSV here, rather than stdout
* `--help`: Show this message and exit.

## `primalscheme3 repair-mode`

Checks existing primer sites against a new MSA containing the original
reference and variant genomes, adds valid pool-compatible primers for
uncovered mutations (with a new repair UUID while keeping existing primer
names unchanged), and writes an updated primer.bed, primer.html, and
config.json.

**Usage**:

```console
$ primalscheme3 repair-mode [OPTIONS]
```

**Options**:

* `--bedfile <path>`: Path to the bedfile  [required]
* `--msa <path>`: An MSA, with the reference.fasta, aligned to any new genomes with mutations  [required]
* `--output <path>`: The output directory  [required]
* `--config <file>`: Path to the config.json (optional; uses default parameters if omitted)
* `--force / --no-force`: Override the output directory  [default: no-force]
* `--min-base-freq <float range>`: Min frequency for a variant to be added [0&lt;=x&lt;=1]. Defaults to config.json  [0.0&lt;=x&lt;=1.0]
* `--offline-plots / --online-plots`: Offline plots includes 3Mb of dependencies, so they can be viewed offline  [default: offline-plots]
* `--help`: Show this message and exit.

## `primalscheme3 visualise-primer-mismatches`

Generates an interactive HTML heatmap of minimum base mismatches between
each primer cloud in a primer.bed and every genome in an MSA (grouping
mixed-UUID and hemi-nested alternates per site).

**Usage**:

```console
$ primalscheme3 visualise-primer-mismatches [OPTIONS] {msa} {bedfile}
```

**Arguments**:

* `msa`: The MSA used to design the scheme  [required]
* `bedfile`: The bedfile containing the primers  [required]

**Options**:

* `--output <file>`: Output location of the plot  [default: primer.html]
* `--include-seqs / --no-include-seqs`: Reduces plot filesize, by excluding primer sequences  [default: include-seqs]
* `--offline-plots / --no-offline-plots`: Includes 3Mb of dependencies into the plots, so they can be viewed offline  [default: offline-plots]
* `--help`: Show this message and exit.

## `primalscheme3 visualise-primer-dct`

Generates an interactive HTML heatmap of predicted PCR ΔCt penalties
between each primer cloud in a primer.bed and every genome in an MSA
using a primer scorer model.

**Usage**:

```console
$ primalscheme3 visualise-primer-dct [OPTIONS] {msa} {bedfile}
```

**Arguments**:

* `msa`: The MSA used to design the scheme  [required]
* `bedfile`: The bedfile containing the primers  [required]

**Options**:

* `--model <str>`: Primer scorer model: a bundled model id, or the path to a model&#x27;s .json manifest  [default: q5_dct_v1]
* `--output <file>`: Output location of the plot  [default: primer_dct.html]
* `--include-seqs / --no-include-seqs`: Reduces plot filesize, by excluding primer sequences  [default: include-seqs]
* `--offline-plots / --no-offline-plots`: Includes 3Mb of dependencies into the plots, so they can be viewed offline  [default: offline-plots]
* `--help`: Show this message and exit.

## `primalscheme3 visualise-bedfile`

Generates an interactive HTML plot of amplicon spans, pools, and primer
positions from a primer.bed against a reference genome FASTA.

**Usage**:

```console
$ primalscheme3 visualise-bedfile [OPTIONS] {bedfile} {ref_path}
```

**Arguments**:

* `bedfile`: The bedfile containing the primers  [required]
* `ref_path`: The reference.fasta file containing the --ref-id genome  [required]

**Options**:

* `--ref-id <str>`: The reference genome ID  [required]
* `--output <file>`: Output location of the plot  [default: bedfile.html]
* `--help`: Show this message and exit.

