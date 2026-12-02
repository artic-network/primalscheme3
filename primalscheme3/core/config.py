import json
import pathlib
from enum import Enum
from importlib.metadata import version
from types import SimpleNamespace
from typing import Annotated, Any, ClassVar

from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    PrivateAttr,
    ValidationError,
)

from primalscheme3.core.errors import UsageError
from primalscheme3.models import DEFAULT_MODEL


# Written by Andy Smith, modified by: Chris Kent
class MappingType(Enum):
    """
    Enum for the mapping type
    """

    FIRST = "first"
    CONSENSUS = "consensus"


PRIMER_COUNT_ATTR_STRING = "pc"
COVERED_REGION_ATTR_STRING = "cr"

# (min, max)
PRIMER_SIZE_DEFAULT = (19, 36)
PRIMER_SIZE_HIGH_GC = (17, 30)
PRIMER_GC_DEFAULT = (30, 60)
PRIMER_GC_HIGH_GC = (30, 67)
ANNEALING_PROP_DEFAULT = 30.0


def to_text(value: Any) -> Any:
    if isinstance(value, pathlib.Path | int | float) and not isinstance(value, bool):
        return str(value)
    return value


Text = Annotated[str, BeforeValidator(to_text)]


class ConfigError(UsageError, ValueError):
    """A config option has an invalid value"""


# Renamed options still read from older config.json files
LEGACY_OPTIONS = {
    "primer_scorer_model_path": "primer_scorer_model",
    "minbasefreq": "min_base_freq",
    "npools": "n_pools",
    "dimerscore": "dimer_score",
    "n_cores": "ncores",
}

# Non-config provenance and output keys written into config.json alongside Config fields
METADATA_KEYS: frozenset[str] = frozenset(
    {
        "msa_data",
        "background_data",
        "pair_checks",
        "primer_counts",
        "primer.bed.md5",
        "amplicon.bed.md5",
        "reference.fasta.md5",
        "mode",
        "region_bedfile",
        "max_amplicons",
        "max_amplicons_msa",
        "max_amplicons_region_group",
    }
)


def error_message(error: ValidationError) -> str:
    return "; ".join(
        f"{'.'.join(str(loc) for loc in e['loc'][-1:])}: {e['msg']} (got {e['input']!r})"
        for e in error.errors()
    )


class Config(BaseModel):
    """
    PrimalScheme3 configuration. Options are validated when given and when set.
    """

    model_config = ConfigDict(validate_assignment=True, extra="forbid")

    # Run
    output: pathlib.Path = pathlib.Path("./output")
    force: bool = False
    input_bedfile: pathlib.Path | None = None
    version: Text = version("primalscheme3")
    ncores: int = Field(1, ge=1, description="CPU cores used during digestion")

    # Scheme
    n_pools: int = Field(2, ge=1, description="Number of pools")
    min_overlap: int = Field(10, ge=0, description="Min overlap between amplicons")
    mapping: MappingType = MappingType.FIRST
    circular: bool = False
    backtrack: bool = False
    ignore_n: bool = False

    # Amplicon
    amplicon_size: int = Field(400, gt=0, description="Target amplicon size")
    amplicon_size_min: int = Field(
        0, ge=0, description="0 uses 90 percent of amplicon_size"
    )
    amplicon_size_max: int = Field(
        0, ge=0, description="0 uses 110 percent of amplicon_size"
    )

    # Primer
    high_gc: bool = False
    min_base_freq: float = Field(
        0.0, ge=0.0, le=1.0, description="Min frequency for a base to be included"
    )
    # Derived from high_gc when omitted
    primer_size_min: int = Field(PRIMER_SIZE_DEFAULT[0], gt=0)
    primer_size_max: int = Field(PRIMER_SIZE_DEFAULT[1], gt=0)
    primer_gc_min: int = Field(PRIMER_GC_DEFAULT[0], ge=0, le=100)
    primer_gc_max: int = Field(PRIMER_GC_DEFAULT[1], ge=0, le=100)
    primer_max_walk: int = Field(80, ge=0)

    # Downsampling
    downsample: bool = False
    downsample_target: float = Field(0.99, ge=0.0, le=1.0)
    downsample_always_add_prop: float = Field(0.25, ge=0.0, le=1.0)
    downsample_max_dct: float = -2.0
    downsample_plot: bool = Field(
        False,
        description="Write a per-cloud downsample graph SVG and summary CSV to "
        "<output>/work/downsample_plots. Slow and verbose",
    )
    primer_scorer_model: Text = Field(
        DEFAULT_MODEL,
        description="Bundled model id (see primalscheme3.models) or a path to a "
        "model's .json manifest",
    )
    primer_scorer_model_sha256: Text = Field(
        "", description="The sha256 of the model used, recorded on load"
    )

    # Thermo
    primer_tm_min: float = 59.5
    primer_tm_max: float = 62.5
    primer_annealing_tempc: float = 65.0
    primer_annealing_prop: float | None = Field(
        None, description="Defaults from use_annealing when omitted"
    )
    primer_annealing_diff: float = 8.0
    use_annealing: bool = False
    primer_hairpin_th_max: float = 55.0
    primer_homopolymer_max: int = Field(5, ge=1)
    mv_conc: float = Field(100.0, ge=0)
    dv_conc: float = Field(2.0, ge=0)
    dntp_conc: float = Field(0.8, ge=0)
    dna_conc: float = Field(15.0, ge=0)
    formamide_conc: float = Field(
        0.8, ge=0, description="Formamide (mol/l) in the primer Tm"
    )
    dimer_score: float = -26.0

    # Mismatch
    use_matchdb: bool = True
    mismatch_fuzzy: bool = True
    mismatch_kmersize: int = Field(
        PRIMER_SIZE_DEFAULT[0],
        gt=0,
        description="Defaults to primer_size_min when omitted",
    )
    mismatch_product_size: int = Field(0, ge=0, description="0 uses amplicon_size_max")
    background_genomes: list[Text] = Field(
        default_factory=list,
        description="FASTAs screened for mispriming products alongside the MSAs",
    )

    _ignored_options: list[str] = PrivateAttr(default_factory=list)
    _config_changes: list[str] = PrivateAttr(default_factory=list)

    _primer_size_default_min: ClassVar[int] = PRIMER_SIZE_DEFAULT[0]
    _primer_size_default_max: ClassVar[int] = PRIMER_SIZE_DEFAULT[1]
    _primer_size_hgc_min: ClassVar[int] = PRIMER_SIZE_HIGH_GC[0]
    _primer_size_hgc_max: ClassVar[int] = PRIMER_SIZE_HIGH_GC[1]
    _primer_gc_default_min: ClassVar[int] = PRIMER_GC_DEFAULT[0]
    _primer_gc_default_max: ClassVar[int] = PRIMER_GC_DEFAULT[1]
    _primer_gc_hgc_min: ClassVar[int] = PRIMER_GC_HIGH_GC[0]
    _primer_gc_hgc_max: ClassVar[int] = PRIMER_GC_HIGH_GC[1]
    _primer_annealing_prop_default: ClassVar[float] = ANNEALING_PROP_DEFAULT

    def __init__(self, **kwargs: Any) -> None:
        options, ignored = split_options(kwargs)
        try:
            super().__init__(**options)
        except ValidationError as e:
            raise ConfigError(error_message(e)) from e
        self._ignored_options = ignored

    def model_post_init(self, context: Any) -> None:
        if self.amplicon_size_min == 0:
            self.amplicon_size_min = int(self.amplicon_size * 0.9)
        if self.amplicon_size_max == 0:
            self.amplicon_size_max = int(self.amplicon_size * 1.1)

        size_min, size_max = (
            PRIMER_SIZE_HIGH_GC if self.high_gc else PRIMER_SIZE_DEFAULT
        )
        gc_min, gc_max = PRIMER_GC_HIGH_GC if self.high_gc else PRIMER_GC_DEFAULT
        if "primer_size_min" not in self.model_fields_set:
            self.primer_size_min = size_min
        if "primer_size_max" not in self.model_fields_set:
            self.primer_size_max = size_max
        if "primer_gc_min" not in self.model_fields_set:
            self.primer_gc_min = gc_min
        if "primer_gc_max" not in self.model_fields_set:
            self.primer_gc_max = gc_max

        if "mismatch_kmersize" not in self.model_fields_set:
            self.mismatch_kmersize = self.primer_size_min
        if self.mismatch_product_size == 0:
            self.mismatch_product_size = self.amplicon_size_max
        if "primer_annealing_prop" not in self.model_fields_set:
            self.primer_annealing_prop = (
                ANNEALING_PROP_DEFAULT if self.use_annealing else None
            )

    def __setattr__(self, name: str, value: Any) -> None:
        try:
            super().__setattr__(name, value)
        except ValidationError as e:
            raise ConfigError(error_message(e)) from e

    def to_dict(self) -> dict[str, Any]:
        """
        Every option and its value as written to config.json, sorted by name
        """
        values = self.model_dump(mode="json")
        return {key: values[key] for key in sorted(values)}

    def ignored_kwargs(self) -> list[str]:
        """
        The keys given that are not config options, in the order first seen
        """
        return list(self._ignored_options)

    def recorded_changes(self) -> list[str]:
        """
        'key: old -> new' entries recorded when loaded from a user config or CLI overrides
        """
        return list(self._config_changes)

    @classmethod
    def from_json(cls, path: pathlib.Path) -> "Config":
        """Load a Config from a JSON file such as config.json."""
        return cls(**json.loads(pathlib.Path(path).read_text()))


def split_options(values: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """
    Returns the config options in ``values`` and the keys that are not options.
    None values and known config.json metadata keys are ignored silently.
    """
    options: dict[str, Any] = {}
    ignored: list[str] = []
    for key, value in values.items():
        if value is None or key in METADATA_KEYS:
            continue
        key = LEGACY_OPTIONS.get(key, key)
        if key in Config.model_fields:
            options[key] = value
        elif key not in ignored:
            ignored.append(key)
    return options, ignored


# Each option's default as declared, before a new Config works any out
DEFAULTS = SimpleNamespace(
    **{
        name: field.get_default(call_default_factory=True)
        for name, field in Config.model_fields.items()
    }
)


def config_options(values: dict[str, Any]) -> dict[str, Any]:
    """
    The entries of ``values`` that are config options and are not None,
    e.g. from a CLI command's locals()
    """
    return {
        key: value
        for key, value in values.items()
        if value is not None and (key in Config.model_fields or key in LEGACY_OPTIONS)
    }


# Run-specific keys that should not be inherited when repeating a run via --config
RUN_SPECIFIC_KEYS: frozenset[str] = frozenset(
    {
        "output",
        "force",
        "version",
        "input_bedfile",
        "background_genomes",
    }
)


def config_changes(file_cfg: dict, config: Config) -> list[str]:
    """
    Returns 'key: old -> new' for each config param that differs from the loaded config file
    """
    current = json.loads(json.dumps(config.to_dict()))
    return [
        f"{key}: {file_cfg.get(key, 'unset')} -> {value}"
        for key, value in sorted(current.items())
        if file_cfg.get(key) != value
    ]


def load_cli_config(
    config_path: pathlib.Path | None,
    cli_values: dict[str, Any],
    *,
    keep_backgrounds: bool = False,
) -> tuple[Config, dict[str, Any]]:
    """
    Build a Config with priority: CLI overrides > user config.json > defaults.

    Returns (config, raw_file_cfg). Modifications relative to the loaded user
    config (or default Config when no file is given) are attached to
    ``config.recorded_changes()`` so ``prepare_run_dir`` logs them to
    ``work/file.log``.
    """
    cli_opts = config_options(cli_values)

    if config_path is None:
        config = Config(**cli_opts)
        config._config_changes = config_changes(Config().to_dict(), config)
        return config, {}

    try:
        file_cfg = json.loads(pathlib.Path(config_path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ConfigError(f"Failed to read config '{config_path}': {exc}") from exc
    if not isinstance(file_cfg, dict):
        raise ConfigError(f"Config '{config_path}' must contain a JSON object")

    file_opts, file_ignored = split_options(file_cfg)
    drop_keys = (
        RUN_SPECIFIC_KEYS - {"background_genomes"}
        if keep_backgrounds
        else RUN_SPECIFIC_KEYS
    )
    for key in drop_keys:
        file_opts.pop(key, None)

    # Recompute derived bounds when a parent knob is explicitly overridden on CLI
    if "amplicon_size" in cli_opts and cli_opts["amplicon_size"] != file_opts.get(
        "amplicon_size"
    ):
        for derived in (
            "amplicon_size_min",
            "amplicon_size_max",
            "mismatch_product_size",
        ):
            if derived not in cli_opts:
                file_opts.pop(derived, None)

    if "high_gc" in cli_opts and cli_opts["high_gc"] != file_opts.get("high_gc"):
        for derived in (
            "primer_size_min",
            "primer_size_max",
            "primer_gc_min",
            "primer_gc_max",
            "mismatch_kmersize",
        ):
            if derived not in cli_opts:
                file_opts.pop(derived, None)

    if (
        "use_annealing" in cli_opts
        and cli_opts["use_annealing"] != file_opts.get("use_annealing")
        and "primer_annealing_prop" not in cli_opts
    ):
        file_opts.pop("primer_annealing_prop", None)

    merged = {**file_opts, **cli_opts}
    config = Config(**merged)
    for key in file_ignored:
        if key not in config._ignored_options:
            config._ignored_options.append(key)
    config._config_changes = config_changes(file_cfg, config)
    return config, file_cfg


# All bases allowed in the input MSA
IUPAC_ALL_ALLOWED_DNA = {
    "A",
    "G",
    "K",
    "Y",
    "B",
    "S",
    "N",
    "H",
    "C",
    "W",
    "D",
    "R",
    "M",
    "T",
    "V",
    "-",
}

SIMPLE_BASES = {"A", "C", "G", "T"}

AMBIGUOUS_DNA = {
    "M": "AC",
    "R": "AG",
    "W": "AT",
    "S": "CG",
    "Y": "CT",
    "K": "GT",
    "V": "ACG",
    "H": "ACT",
    "D": "AGT",
    "B": "CGT",
}
ALL_DNA: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "M": "AC",
    "R": "AG",
    "W": "AT",
    "S": "CG",
    "Y": "CT",
    "K": "GT",
    "V": "ACG",
    "H": "ACT",
    "D": "AGT",
    "B": "CGT",
}
ALL_DNA_WITH_N: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "M": "AC",
    "R": "AG",
    "W": "AT",
    "S": "CG",
    "Y": "CT",
    "K": "GT",
    "V": "ACG",
    "H": "ACT",
    "D": "AGT",
    "B": "CGT",
    "N": "ACGT",
}
ALL_BASES: set[str] = {
    "A",
    "C",
    "G",
    "T",
    "M",
    "R",
    "W",
    "S",
    "Y",
    "K",
    "V",
    "H",
    "D",
    "B",
}
ALL_BASES_WITH_N: set[str] = {
    "A",
    "C",
    "G",
    "T",
    "M",
    "R",
    "W",
    "S",
    "Y",
    "K",
    "V",
    "H",
    "D",
    "B",
    "N",
}
AMB_BASES = {"Y", "W", "R", "B", "H", "V", "D", "K", "M", "S"}
AMBIGUOUS_DNA_COMPLEMENT = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
    "M": "K",
    "R": "Y",
    "W": "W",
    "S": "S",
    "Y": "R",
    "K": "M",
    "V": "B",
    "H": "D",
    "D": "H",
    "B": "V",
    "X": "X",
    "N": "N",
    "-": "-",
    ".": ".",
}
