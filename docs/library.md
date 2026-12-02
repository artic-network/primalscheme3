# Using primalscheme3 as a library

primalscheme3 can be called from Python, as primalweb does. The imports, progress strings and output files on this page are covered by the contract tests in `tests/primalweb`, so a change to them fails CI.

## Running a scheme

```python
from primalscheme3.core.config import Config
from primalscheme3.core.errors import UsageError
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.scheme.scheme_main import schemecreate

config = Config(amplicon_size=400, n_pools=2, min_base_freq=0.01)
try:
    report = schemecreate(
        msa=[msa_path],
        output_dir=output_dir,
        config=config,
        pm=ProgressManager(),
        offline_plots=False,
    )
except UsageError as exc:
    print(exc.message)
```

| Function | Import |
|---|---|
| `schemecreate` | `primalscheme3.scheme.scheme_main` |
| `panelcreate`, `PanelRunModes` | `primalscheme3.panel.panel_main` |
| `replace`, `ReplaceRunModes` | `primalscheme3.replace.replace` |
| `repair` | `primalscheme3.repair.repair` |
| `mispriming_search` | `primalscheme3.mispriming.mispriming` |

`schemecreate`, `panelcreate`, `replace` and `repair` each return a [`RunReport`](#the-run-report). `output_dir` must not exist unless `force=True`. Runs in separate threads of one process are supported, each with its own output directory.

## Config

`Config` is a pydantic model. `Config(**kwargs)` takes the same options as the CLI, by their Python names (`amplicon_size`, `n_pools`, `min_overlap`, `backtrack`, `high_gc`, `ignore_n`, `circular`, `mapping`, `min_base_freq`, `downsample`, `background_genomes`, ...).

```python
config = Config(amplicon_size=400, primer_tm_min=60)
config.primer_tm_min             # 60.0
config.primer_tm_min = 59
DEFAULTS.n_pools                 # the default, 2
```

- **Validation.** Values are checked and converted when given and when set. An invalid value raises `ConfigError`, which is a `UsageError` (and a `ValueError`). Only limits no working run could break are enforced (`n_pools >= 1`, `0 <= min_base_freq <= 1`, ...); the CLI's narrower ranges are not applied to a `Config` built directly.
- **Unknown keys.** They are not an error, so that an older `config.json` still loads, but unrecognised options are listed by `config.ignored_kwargs()` and each adds a `CONFIG_KEY_IGNORED` warning to the run report. Known output metadata keys in `config.json` (`METADATA_KEYS`, e.g. `msa_data`, `pair_checks`, `primer_counts`, `*.md5`) are ignored silently, and renamed pre-3.0 keys (`LEGACY_OPTIONS`: `minbasefreq`, `npools`, `dimerscore`, `n_cores`, `primer_scorer_model_path`) are translated automatically.
- **Options worked out on creation.** `amplicon_size_min/max` (when 0) and `mismatch_product_size` (when 0, using `amplicon_size_max`) are filled in from the other options. `primer_size_min/max`, `primer_gc_min/max`, `mismatch_kmersize` and `primer_annealing_prop` are derived from `high_gc`, `primer_size_min` and `use_annealing` when omitted; explicitly passed values are kept.
- **Files & CLI overrides.** `config.to_dict()` and `config.json` hold every option by name. `Config.from_json(path)` (or `Config(**json.load(f))`) loads one. `load_cli_config(config_path, cli_values)` merges with priority **CLI > user config > defaults**, strips run-specific keys (`output`, `force`, `version`, `input_bedfile`, `background_genomes`), recomputes derived bounds when parent knobs change, and records modifications on `config.recorded_changes()` for `work/file.log`. `repair()` also accepts `config_path=None` to run with default parameters.
- **Schema.** `Config.model_json_schema()` gives every option's type, default and limits, e.g. for building a form.

## Errors

- `UsageError` (`primalscheme3.core.errors`) and its subclasses (`MSAFileInvalid`, `BEDFileInvalid`, `DigestionFailNoPrimerPairs`, ...) mean the input is the problem. `exc.message` is written for the user.
- Any other exception is an internal error.
- Library calls never exit the process.
- `replace` returns without raising when no replacement can be found. Check `report.status`.

## Progress

Pass a `ProgressManager`, or a subclass that overrides `signal()`. `signal()` is called on every progress change, and the accessors give the current state:

```python
class MyProgress(ProgressManager):
    def signal(self):
        send({
            "chrom": self.chrom(),
            "process": self.process(),
            "n": self.n(),
            "total": self.total(),
            "count": self.count(),
        })
```

| `chrom` | `process` | `n` / `total` | `count` |
|---|---|---|---|
| MSA name (the file's stem) | `Digesting alignment` | 0 / 1 -> 1 / 1 | - |
| MSA name (only when downsampling) | `Downsampling forward primers` | forward clouds processed | - |
| MSA name (only when downsampling) | `Downsampling reverse primers` | reverse clouds processed | - |
| MSA name (the file's stem) | `Generating primer pairs` | forward primer sites tried | primer pairs so far |
| MSA name | `Creating Scheme` | position reached / MSA columns | coverage (%) |
| `file creation` | `Creating output files` | output steps | - |

These strings are the constants `PROCESS_DIGEST`, `PROCESS_DOWNSAMPLE_FORWARD`, `PROCESS_DOWNSAMPLE_REVERSE`, `PROCESS_PRIMERPAIRS`, `PROCESS_SCHEME`, `PROCESS_OUTPUTS` and `CHROM_FILE_CREATION` in `primalscheme3.core.progress_tracker`. All accessors return `None` before the first stage starts.

## Output files

`plot.html`, `primer.html`, `primer.bed`, `amplicon.bed`, `primertrim.amplicon.bed`, `reference.fasta` and `config.json` in the output directory, and `work/file.log`, `work/qc.json`, `work/primer_mismatches.tsv` and `work/report.json`. `work/qc.json` holds `coverage`, `n_amplicons` and `n_gaps` for each MSA name. `work/primer_mismatches.tsv` holds the data of the `primer.html` heatmap, one row per genome and primer site: `chrom`, `genome`, `primer`, `mismatches` (to the closest primer in the cloud), `best_primer`, `primer_seq` and `genome_seq` (5'-3' in the primer's orientation). `mismatches`, `best_primer` and `primer_seq` are empty where the genome has a gap at the site. With `offline_plots=False` the HTML files do not embed Plotly.

## The run report

`work/report.json` is written on every run, including runs that fail after the output directory was created, and is what the entry points return (`report.to_dict()` gives the same content).

```json
{
  "report_version": 1,
  "mode": "scheme",
  "version": "3.5.0",
  "status": "failed",
  "error": {
    "type": "DigestionFailNoPrimerPairs",
    "message": "No valid primerpairs found in any MSA",
    "user_error": true
  },
  "messages": [
    {"level": "error", "code": "NO_KMERS", "chrom": "genome1",
     "message": "No usable primer sites found for genome1"}
  ],
  "msas": {
    "genome1": {
      "chromname": "genome1", "n_seqs": 3, "n_cols": 1000,
      "digest": {
        "n_sites": 1900, "n_usable": 0, "n_rejected": 1900,
        "n_fkmers": 0, "n_rkmers": 0, "downsampled": false,
        "checks": [
          {"check": "LowGC", "section": "thermo", "fails_at": 1900, "only_failure": 1200}
        ]
      },
      "n_primerpairs": 0
    }
  },
  "pair_checks": null,
  "primer_counts": null,
  "regions": null,
  "repair": null
}
```

- `status`: `success` or `failed`.
- `error`: set when the run raised. `user_error` is true for a `UsageError`.
- `messages`: warnings and errors that did not necessarily stop the run. `chrom` is the MSA name, or `null` for the whole run. Codes: `NO_KMERS`, `NO_PRIMERPAIRS`, `NO_FIRST_PRIMERPAIR`, `BACKGROUND_IGNORED`, `CONFIG_KEY_IGNORED`, `REGION_NOT_MAPPED`, `REGION_NOT_COVERED`, `NO_REPLACEMENT`.
- `msas[name].digest`: the log's primer-site table. `checks` has one row per check, most failures first: the rejected sites it fails at, and those where it is the only failure (the sites relaxing that check alone could rescue). `section` is `thermo`, `interaction` or `alignment`.
- `msas[name]`: after a run completes, also `coverage`, `n_amplicons`, `n_primers`, `n_gaps`, `gaps` (`[start, stop]` pairs) and, for schemes, `walk` (how many times each step of the scheme walk added or failed to add an amplicon).
- `pair_checks`: the log's primer pair check table, as in `config.json`.
- `primer_counts`: total and per-pool (1-indexed) oligo counts (`{"total": ..., "per_pool": {"1": ..., "2": ...}}`), also written to `config.json`.
- `regions`: for panels with a region bedfile, each region's `coverage` (%).
- `repair`: for `repair-mode`, `chromname`, `added`, `failed`, `minor_alleles`, and `mismatched_sites`.

`repair-mode` reports its `status`, `error`, `messages`, `primer_counts`, and `repair` (and writes `work/primer_mismatches.tsv` alongside `primer.html`).
