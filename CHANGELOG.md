# Changelog

## 3.5.1 — 2026-12-08

### Fixed
- **`expected_site()` overflow on leading-gap MSAs:** Clamp `kmer.end - 1` with `max(..., 0)` in `primalscheme3/core/mismatches.py` so `FKmer`s at `end == 0` do not trigger `OverflowError` in `PoolHits.find_product`.
- **`panel-create` amplicon size bounds, score precision, and region-group limits:** Pass `amplicon_size_min=config.amplicon_size_min` instead of `config.amplicon_size_max` in `_panelcreate()`, return `float` instead of truncating `int(score)` in `Panel.calc_pp_score()`, and increment `region_group_count` once per overlapped group before enforcing `max_amplicons_group` (resolving the MSA from the added primer pair rather than the rotated `_current_msa_index`).
- **Backtracking & circular tiling edge cases:** Continue instead of falling through to `try_walk_primerpair()` after `SchemeReturn.ADDED_BACKTRACKED`; guard `try_backtrack()` against single-pool schemes, cross-MSA pops, and pre-loaded `BedPrimerPair`s while checking `does_overlap()` across the full pool; and guard empty pools in `try_circular()`.
- **Annealing thermodynamic checks:** Pass `config.formamide_conc` to `calc_annealing()` and check `config.primer_annealing_diff` instead of the hardcoded `ANNEALING_DIFF = 5` in `thermo_check()`.
- **`replace-primerpair` cross-chromosome lookup & CLI exit status:** Restrict stem lookup to `pp.msa_index == MSA_INDEX` and exit with code `1` from the CLI when `report.status == "failed"`.
- **Visualisation (`primer_visual.py`):** Support IUPAC base matching, empty `primer_seq`, and 3′-aligned space padding in `PlotlyText.format_str()`, treat end-padding `" "` at the 3′ anchor as a gap in `get_primers_from_msa()`, and 3′-align ACGT-only genome windows per primer length in `primer_dct_heatmap()`.
- **`repair-mode` self-dimer check:** Reject self-dimerizing candidate primers in `report_check()` even when the target pool is empty.
- **`downsample-existing-scheme` duplicate counts & fallback:** Sum `pc` counts for duplicate primer sequences and keep original bedlines unchanged when a primer cloud fails to reach `downsample_target`.

## 3.5.0 — 2026-12-02

The move to primalschemers 0.3: thermodynamics, the digest's checks and the mispriming check now all run in Rust.

### Added
- **Background genomes for mispriming.** `--background PATH` (`scheme-create`, `panel-create`; repeatable) screens primers against other genomes, such as the host, as well as the MSAs. FASTAs can be plain or gzipped and any size. A pair is rejected only if it would amplify a product (a `+` and a `-` site within `mismatch_product_size`) with itself or its pool. The paths go in `config.json` as `background_genomes`, with each file's md5 under `background_data`.
- **`mispriming` command.** `primalscheme3 mispriming BEDFILE --background FASTA` (repeatable) searches each bedfile primer's 3′ terminal kmer (`--kmer-size`, `--fuzzy/--no-fuzzy`) against `--background` FASTAs and writes a TSV to stdout or `--output`. Each FASTA record is scanned independently with `-` gaps stripped (reporting 0-based ungapped 3′-end coordinates per contig); by default it lists products shorter than `--product-size` (default: twice the bedfile's longest amplicon), suppressing only intended amplicons where `(contig, pos, strand)` matches the bedfile (`on_target=True`, so non-reference records in an MSA are reported as products). `--all-hits` lists every binding site.
- **Primer pair check report.** Scheme, panel, and `replace-primerpair` runs log how many primer pair checks passed or failed on overlap, interaction or mispriming, and which reference each mispriming product was on (formed by the pair alone, or with its pool). The counts go in `config.json` under `pair_checks`.
- **`replace-primerpair` keeps neighbour overlaps.** By default the replacement must overlap at least one amplicon in another pool on each side that has one (`enforce_overlaps=True`), so tiling is kept; library callers can also supply `region_bedfile` to keep region coverage and disable overlap enforcement via `enforce_overlaps=False`. Candidates are ranked first by how many uncovered bases they cover, so at an edge the replacement that recovers the most coverage wins.
- **`replace-primerpair` checks mispriming.** It builds the mismatch database from the MSA and the config's `background_genomes` when `use_matchdb` is set (it previously used an empty one, so the check never fired). It logs the primer pair check table, which now also has `No region coverage` and `No neighbour overlap` rows (shown only when a pair fails them). The counts go in `config.json` under `pair_checks`, with `background_data` as in scheme runs.
- **Config changes are logged and `--config` is supported across run commands.** `scheme-create`, `panel-create`, `repair-mode` (now optional, falling back to default parameters), `replace-primerpair` (`--config` alias for `--config-path`), and `downsample-existing-scheme` accept `--config PATH` to repeat runs with the same settings using strict `CLI > user config > defaults` precedence (stripping run-specific fields like `output`/`force`/`version` and recomputing derived bounds when `--amplicon-size` or `--high-gc` is overridden). All runs log every param that differs from the loaded config (or defaults) to `work/file.log` as `Config param updated: key: old -> new`. Not shown on the console.
- **Covered-region attribute.** When a region bedfile is supplied (`panel-create`, or library calls to `replace(..., region_bedfile=...)`), each primer bedline whose amplicon's primer-trimmed insert intersects a region gets `cr=name1,name2`, with a `# cr=CoveredRegions` header.
- **Run report.** Every run (`scheme-create`, `panel-create`, `replace-primerpair`, `repair-mode`) writes `work/report.json`, on failure too, and the library functions (`schemecreate`, `panelcreate`, `replace`, `repair`) return it as a `RunReport`. It holds the run's `status` (`success` or `failed`), the `error` (type, message, and whether it is a user error), `messages` (warnings with a stable `code`, such as `NO_PRIMERPAIRS` or `REGION_NOT_COVERED`), and the log's tables as data: per MSA the primer-site checks that failed (`digest.checks`), the number of primer pairs, the scheme walk's outcomes, coverage and gaps; `pair_checks`; and for panels each region's coverage. See [Using primalscheme3 as a library](docs/library.md).
- **`Config` is a pydantic model.** Existing code keeps working: options are given, read and set as before (`Config(primer_tm_min=60)`, `config.primer_tm_min`), `to_dict()` and `config.json` are unchanged, and config files from earlier versions load as before. Removed: `Config.<option>` as a way to read a default (use `primalscheme3.core.config.DEFAULTS.<option>`), `Config.assign_kwargs()` (set the options as attributes, or build a new `Config`), and `Config.items()` (use `to_dict()`). What is new:
    - Values are validated when given and when set. A wrong type or an impossible value (`n_pools=0`, `min_base_freq=2`) raises `ConfigError`, which is both a `UsageError` and a `ValueError`. Only limits that no working run could break are enforced; the CLI's narrower ranges still apply only to the CLI.
    - Explicitly passed values for derived primer bounds (`primer_size_min/max`, `primer_gc_min/max`, `mismatch_kmersize`, `primer_annealing_prop`) are respected rather than overwritten by `high_gc`/`use_annealing` presets.
    - `Config.from_json(path)` loads a `config.json`, silently ignoring output metadata keys (`METADATA_KEYS`) while still warning on unknown options.
    - `Config.model_json_schema()` describes every option, its type, default and limits.
    - Requires `pydantic>=2.12,<3`.
- **Primer counts.** `scheme-create`, `panel-create`, `replace-primerpair` (`--mode addbest`), and `repair-mode` record total and per-pool oligo counts under `primer_counts` in `work/report.json` and `config.json` (and log them during output writing).
- **Primer mismatches as a table.** Scheme, panel, replace (`--mode addbest`), and `repair-mode` runs write `work/primer_mismatches.tsv` alongside `primer.html`, with columns `chrom`, `genome`, `primer`, `mismatches`, `best_primer`, `primer_seq` and `genome_seq` (5′-3′ in the primer's orientation). `replace()` also accepts `offline_plots` (defaulting to `True`), preserves `msa_data` / copies the MSA to `work/`, and writes `primer.bed.md5` in `--mode listall`; `repair-mode` preserves prior metadata keys, updates `primer.bed.md5`, and populates `report.repair`; `config.json`, `work/qc.json`, and `work/report.json` are pretty-printed (`indent=2`).
- **Progress string constants and downsampling progress.** `ProgressTracker`'s process and chrom strings (`PROCESS_DIGEST`, `PROCESS_DOWNSAMPLE_FORWARD`, `PROCESS_DOWNSAMPLE_REVERSE`, `PROCESS_PRIMERPAIRS`, `PROCESS_SCHEME`, `PROCESS_OUTPUTS`, `CHROM_FILE_CREATION`) are exposed on `primalscheme3.core.progress_tracker`, and `MSA.digest()` and `downsample_clouds()` report sub-progress through `ProgressManager`.
- **`ProgressManager` contract tests.** `tests/primalweb` pins the imports, progress callbacks, report schema, and outputs relied on by primalweb.

### Changed
- **primer3-py is no longer used.** Every thermodynamic calculation comes from primalschemers 0.3 (≥0.3.2, <0.4): thal for hairpins and dimers (identical to primer3 2.3.0), and the same nearest-neighbour model for primer Tm and annealing, so the Python checks and the Rust digest agree.
- **One Tm standard.** The Python checks (downsampling, `downsample-existing-scheme`, reported Tm) now use the digest's: Tm with 0.8 M formamide (new `formamide_conc` config field), failing at or above `primer_tm_max`. Previously they used primer3's Tm with no formamide, about 2 °C higher, and allowed `primer_tm_max + 2`.
- **The mispriming check runs in Rust** (primalschemers 0.3.2 `MisprimeDB`/`PoolHits`), replacing the Python dict/dbm `MatchDB`. The primers' 3′ terminal kmers are indexed and each reference is streamed once, so the database no longer holds every MSA kmer. All candidate primers are screened in one pass after digestion. Hits are now `(ref, contig, pos, strand)` with `pos` at the primer's 3′ end base, in the kmers' coordinates (previously MSA columns, which didn't match the kmers under `--mapping first`). With the fixes below the check is active again, so schemes can differ from 3.4.0 where primers misprime.
- **Primer lengths:** the digest's Tm model changed (primalschemers 0.1 → 0.3), so at about 13% of positions on the test MSA the digest's walk now stops one base shorter at the 5′ end (same 3′ end). Schemes designed with 3.5.0 differ slightly from 3.4.0.
- **Primers aim for the Tm midpoint** (primalschemers 0.3.2). In Tm mode the digest walks each primer to the middle of the Tm window and keeps the length nearest it, as annealing mode does, instead of stopping at the first base above `primer_tm_min`. Primers are typically a base or two longer. Sites that can't reach the midpoint within `primer_size_max` are kept if they are still in the window.
- **The digest gets the run's conditions and hairpin limit.** `mv_conc`, `dv_conc`, `dntp_conc`, `dna_conc`, `formamide_conc` and `primer_hairpin_th_max` are passed to primalschemers instead of its fixed defaults. The hairpin check now runs in Rust (values identical to before); the Python hairpin pass runs only for unchecked digests.
- **Downsampling uses the Rust digest's verdicts.** It digests with `return_all` and takes each sequence's pass/fail from the digest's statuses, instead of re-checking every sequence in Python. Sequences below `min_base_freq`, and positions the digest rejects outright (e.g. Ns without `--ignore-n`), are excluded as before.
- **Downsampling avoids dimers.** When choosing the next primer for a cloud, candidates that dimerise with a primer already chosen are skipped in favour of the next best. A cloud is rejected only if primers it must keep (above `downsample_always_add_prop`) interact, or no dimer-free selection reaches `downsample_target`. A primer that dimerises with itself is never chosen. Previously the downsampling path skipped the dimer check entirely.
- **`repair-mode` reports every reason.** It digests the existing primer sites with `return_all` and logs each sequence's failed checks (e.g. `LowTm, Hairpin`), minor alleles, how many genomes have no usable sequence and why (e.g. `ContainsN in 2 genomes`), any existing cloud primers not matched in the repair MSA (`existing: Not in MSA`), (at debug level) which existing primer covers a different-length 0-mismatch match, and an end-of-run summary listing added primers, any failed/unrepairable sites (with sequence, genome count, and reason), and the written `primer.bed`, `primer.html`, and `config.json` paths.
- **`repair-mode` writes `primer.html`** using the primer mismatch heatmap against the repaired `primer.bed` (grouping primers at the same site across UUIDs), with `--offline-plots / --online-plots` (defaulting to `--offline-plots`).
- **`repair-mode` respects `config.json`'s `min_base_freq`** instead of hardcoding `0.1`, adds `--min-base-freq` to override it, and writes the effective value to output `config.json`.
- **Downsampling can cover too-long sites.** Sequences that need more than `primer_size_max` bases to reach the Tm target are kept as failing (coverage-only) sequences (primalschemers 0.3.1), so a cloud is no longer rejected because of them.
- **`repair-mode` treats a sequence as already present** when an existing primer shares its 3′ end (one is a 3′-suffix of the other: the same site walked to another length). Previously a prefix match was used.

- **Python 3.14 is supported** (`requires-python >=3.11,<3.15`) and tested in CI. Now possible with primer3-py removed.
- **joblib ≥ 1.6 is required.** Earlier versions emit thousands of NumPy 2.5 deprecation warnings when loading the primer scorer model (on Python 3.14, which uses NumPy 2.5), and a future NumPy could stop them loading it.
- **Typer 0.27 is required** (`>=0.27.3,<0.28`). Typer no longer depends on Click, so neither does primalscheme3: user errors are raised as primalscheme3's own `UsageError` (`core/errors.py`), shown as `Error: …` as before.
- **One output writer.** `scheme-create`, `panel-create` and `replace-primerpair --mode addbest` all write their outputs through `core/outputs.py`. As a result, `replace-primerpair --mode addbest` now also writes `reference.fasta`, the md5s in `config.json`, `work/qc.json` and `work/primer_thermo.html`, and `panel-create` now writes `work/qc.json`. `--mode listall` still writes only the options `primer.bed` and `config.json`.

### Fixed
- Loading a config truncated non-integer values of `primer_hairpin_th_max` and `primer_annealing_tempc` to integers (49.5 became 49). They are kept as given.
- An unaligned MSA raised a bare `ValueError` from the digester before the MSA checks ran. The MSA is now parsed first, so it raises `MSAFileInvalidLength`.
- The output-writing progress overshot its total (`ProgressTracker.manual_update(update=True)` counted each step twice), and a `ProgressManager` subclass that does not call `super().__init__()` no longer fails if `signal()` runs before the first sub-progress.
- `primer.bed.md5` in `config.json` was the md5 of the bed's characters joined by newlines, not of the file. It now matches the file, so the value differs from earlier versions.
- The mispriming check never fired: `mismatch_product_size` defaulted to 0 (since 3.1.0), and no distance is between 0 and 0. It now defaults to `amplicon_size_max`.
- Reverse primers were checked on their 5′ end, not their 3′ end.
- Off-target hits in other MSAs were dropped when a pair joined a pool, and a primer's own site wasn't recognised across gaps.
- Removing a pair from a pool also removed sites it shared with other pairs in the pool.
- A pair's own off-target sites weren't checked against each other, and the first pair in an empty pool wasn't checked at all.
- Primers no longer exceed `primer_size_max`: primalschemers 0.3.1 fixes the digest returning primers one base over it.
- `repair-mode` now adds the valid new primers to `primer.bed` (they were reported but never written), preserves existing primer names (UUID prefixes, suffixes, and attributes), BED headers, and non-target chromosomes verbatim, and appends newly added primers with the repair MSA's `msa_uuid` prefix and the next unused numeric suffix while updating `config.json` with the new MSA's `msa_data` entry.
- `repair-mode`: forward primers ending right before a reference MSA gap now use `fix_end_on_gap` so inserted bases aren't appended; a critical warning is logged when primers found at a site are unrelated to the existing cloud (flagging potential reference/index shifts such as leading `N` padding); pool dimer checks include primers from all chromosomes in the bedfile; empty or missing `msa_data` in `config.json` no longer crashes; chrom/bedfile validation raises `UsageError` instead of calling `exit()`.
- `read_in_extra_primers`: pool count overflow raises `UsageError` instead of calling `sys.exit(1)`.
- `primer_mismatch_heatmap` and `primer_dct_heatmap`: evaluate each distinct 3′ anchor coordinate per primer site so mixed-UUID and hemi-nested primer clouds combine deterministically into a single heatmap column.
- `work/file.log` is written by every run, not only the first in a Python process.
- `python -m primalscheme3` failed with an `ImportError` (since the move to Typer).
- `replace-primerpair`: a bedfile whose chroms don't match the MSA now fails with an error (exit code 2); it logged and exited 0. `--mode listall` returns instead of calling `exit()`.
- `replace-primerpair`: the left search window used the old amplicon's reverse primer instead of the `amplicon_size_max * 2` window and could `KeyError` near the 3′ end of the reference; `--mask-old-sites` built the reverse-primer mask from the forward-primer positions; removing the old amplicon also cleared coverage its neighbours shared (`recalculate_coverage()`), and candidate sorting now prioritises uncovered bases gained.
- `uv sync` on Python 3.14 no longer builds `isal` from source (which needs `nasm`): dnaio, isal, zlib-ng, markupsafe and pyyaml are locked to versions with 3.14 wheels.

### Removed
- The on-disk dbm mismatch database and the `in_memory_db` and unused `editdist_max` config fields. `MatchDB` now takes `(msa_paths, background_paths, config)`.
- The legacy Python digest (`core/digestion.py`, `MSA.digest`); all digestion is in primalschemers.

## 3.4.0 (unreleased, draft)

### Added
- **Experimental ΔCt downsampling** (`scheme-create` / `panel-create` `--downsample`). This reduces the number of primers in each degenerate primer cloud. It keeps the primers needed so that `--downsample-target` of the genomes are amplified within `downsample_max_dct` (default −2.0) of a perfect match, as predicted by a primer scorer model. Primers that fail thermodynamic checks are never kept.
- **Bundled primer scorer model `q5_dct_v1`**. It predicts the ΔCt of a primer with one mismatch to its template (Q5 polymerase; a scikit-learn `HistGradientBoostingRegressor` surrogate of a GAM fitted to qPCR data; held-out fit R² 0.99957).
  - It ships inside the package, so no model file or download is needed.
  - Choose a model with `--primer-scorer-model <id or manifest path>` or `PRIMALSCHEME3_PRIMER_SCORER_MODEL`.
  - Features are always computed at the conditions the model was trained at, whatever the run's settings.
  - The model id and sha256 used are recorded in `config.json` (`primer_scorer_model`, `primer_scorer_model_sha256`).
  - Its manifest records the feature encoding, the training data's sha256, the fit, and golden predictions that CI checks.
  - See `docs/primer-scorer-models.md` for how the model is made, the versioning rules, and how to train a new model.
- **`visualise-primer-dct`**: a heatmap of the predicted mismatch penalty (ΔCt) between each primer and each genome in an MSA.
- **Downsampling options and output**:
  - `scheme-create` and `panel-create` show `--downsample`, `--downsample-target` and `--primer-scorer-model` in `--help` (they were hidden), and add `--downsample-max-dct` and `--downsample-always-add-prop`.
  - The downsampling step runs in parallel with `--ncores`.
  - The optional `downsample_plot` config flag writes a per-cloud graph (SVG) and `downsample_summary.csv` to `work/downsample_plots`.
- **`ps3` command**, a short alias for `primalscheme3`.
- **Docker image** built with uv (multi-stage, runs as a non-root user).
- **`scripts/train_primer_scorer.py`**, which trains a primer scorer model, reports its fit, and bundles it with its manifest. Retraining from the same data and versions is byte-for-byte reproducible (`uv sync --group train`).

### Changed
- **`downsample-existing-scheme`** (hidden) now uses the ΔCt model, the same as `scheme-create --downsample`, in place of annealing. It keeps the bed header and probe lines, and handles amplicons with only LEFT or only RIGHT primers. It also takes `--primer-scorer-model` and `--downsample-max-dct`.
- **Chrom names:** every character outside primalbedtools' `CHROM_REGEX` is now replaced with `_`, not just `/` and `-`.
- **`scheme-replace`:** replacement primers are sorted by coverage, and it now writes `config.json` and the amplicon bed files.
- **Remapping:** `BedPrimerPair`s are remapped on genome-mapped MSAs.
- **Dependencies:**
  - primalschemers ≥ 0.1.13 is required.
  - New runtime dependencies: `scikit-learn` (pinned to 1.8.x, the version the model was saved with), `joblib`, `threadpoolctl` and `scipy`. scikit-learn's wheels bundle their own OpenMP, so nothing extra is needed on macOS.
  - `pandas` and `pyarrow` are needed only for training (`train` dependency group).
- The CLI reference (`docs/cli.md` and the README) has been regenerated.

### Fixed
- **Downsampling:**
  - primers of different lengths in one cloud were not compared;
  - mismatch scoring failed when primers differed in length (`.` padding).
- **Repair mode:** primer pools are sized by the highest pool index, so sparse pool numbering no longer raises an IndexError.
- **`check_for_end_on_gap`:** guarded against index 0.
- **Mismatch database log:** `scheme-create` and `panel-create` always logged `Created: …/work/mismatch.db`, though by default the database is held in memory and no file is written. The log now says whether it was built in memory, written to disk (with its path), or not used (`--no-use-matchdb`).
- **Tm reported for an existing bedfile** (`--bedfile` in `scheme-create` / `panel-create`) was about 4 °C too low, because `PrimerPair.calc_tm` passed the DNA concentration (15) as the dNTP concentration (0.8). This only affected that log message: primer selection always used the correct concentrations. Present since 1.3.1 (the June 2024 Typer refactor).

### Removed
- **`core/thermo_misprime.py`**, which could not be imported.
- **`--primer-scorer-model-path`**, replaced by `--primer-scorer-model`. Old `config.json` files that use `primer_scorer_model_path` still load.

### Known issues
These were already present in 3.3.0. They are covered by `expectedFailure` tests and will be fixed when moving to primalschemers 0.2:
- `repair-mode` reports new primers as valid but does not add them to `primer.bed`, and its `config.json` loses the new `msa_data` entry.
- `repair-mode` treats a primer that is a prefix of an existing one as already in the scheme.
- `work/file.log` is only written by the first run in a Python process.
