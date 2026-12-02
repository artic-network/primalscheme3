import copy
import json
import pathlib
import pickle
import tempfile
import unittest

from primalscheme3.core.config import (
    DEFAULTS,
    Config,
    ConfigError,
    MappingType,
    config_changes,
    config_options,
    load_cli_config,
)
from primalscheme3.core.errors import UsageError

SCHEME_CONFIG = pathlib.Path("tests/test_data/test_scheme/config.json")


class TestConfig(unittest.TestCase):
    def test_blank_config_init(self):
        config = Config()

        amplicon_size = 400

        self.assertEqual(config.amplicon_size, amplicon_size)
        # Check min and max are set correctly
        self.assertEqual(config.amplicon_size_min, int(amplicon_size * 0.9))
        self.assertEqual(config.amplicon_size_max, int(amplicon_size * 1.1))

        # Check Primer size and GC are set correctly
        self.assertFalse(config.high_gc)
        self.assertEqual(config.primer_size_min, config._primer_size_default_min)
        self.assertEqual(config.primer_size_max, config._primer_size_default_max)
        self.assertEqual(config.primer_gc_min, config._primer_gc_default_min)
        self.assertEqual(config.primer_gc_max, config._primer_gc_default_max)

        # Check mismatch kmer size and product size
        self.assertEqual(config.mismatch_kmersize, config.primer_size_min)
        self.assertEqual(config.mismatch_product_size, config.amplicon_size_max)

        # Check defaults
        self.assertFalse(config.circular)
        self.assertFalse(config.backtrack)
        self.assertEqual(config.min_base_freq, 0.0)
        self.assertFalse(config.ignore_n)

    def test_config_high_gc(self):
        config = Config(high_gc=True)

        self.assertTrue(config.high_gc)
        self.assertEqual(config.primer_size_min, config._primer_size_hgc_min)
        self.assertEqual(config.primer_size_max, config._primer_size_hgc_max)
        self.assertEqual(config.primer_gc_min, config._primer_gc_hgc_min)
        self.assertEqual(config.primer_gc_max, config._primer_gc_hgc_max)

    def test_config_custom(self):
        amplicon_size = 1000
        config = Config(amplicon_size=amplicon_size, backtrack=True, circular=True)

        self.assertEqual(config.amplicon_size, amplicon_size)
        self.assertEqual(config.amplicon_size_min, int(amplicon_size * 0.9))
        self.assertEqual(config.amplicon_size_max, int(amplicon_size * 1.1))

        self.assertTrue(config.backtrack)
        self.assertTrue(config.circular)

    def test_explicit_derived_options_are_respected(self):
        config = Config(
            high_gc=True,
            use_annealing=True,
            primer_size_min=18,
            primer_size_max=32,
            primer_gc_min=35,
            primer_gc_max=58,
            mismatch_kmersize=16,
            primer_annealing_prop=25.0,
        )
        self.assertEqual(config.primer_size_min, 18)
        self.assertEqual(config.primer_size_max, 32)
        self.assertEqual(config.primer_gc_min, 35)
        self.assertEqual(config.primer_gc_max, 58)
        self.assertEqual(config.mismatch_kmersize, 16)
        self.assertEqual(config.primer_annealing_prop, 25.0)

        # Omitted sibling fields still receive the high_gc/use_annealing preset
        partial = Config(high_gc=True, primer_gc_max=63)
        self.assertEqual(partial.primer_gc_min, Config._primer_gc_hgc_min)
        self.assertEqual(partial.primer_gc_max, 63)

    def test_to_json(self):
        """
        Check that the to_dict method returns a dictionary
        """
        default_config = Config()

        default_json = default_config.to_dict()
        self.assertIsInstance(default_json, dict)

    def test_values_are_converted(self):
        config = Config(
            amplicon_size="1000", mapping="first", circular="True", output="test"
        )
        self.assertEqual(config.amplicon_size, 1000)
        self.assertEqual(config.mapping, MappingType.FIRST)
        self.assertTrue(config.circular)
        self.assertEqual(config.output, pathlib.Path("test"))
        with self.assertRaises(ValueError):
            Config(mapping="invalid")

    def test_json_round_trip(self):
        config = Config(
            amplicon_size=1000,
            output="test",
            ncores=1,
            high_gc=True,
            n_pools=3,
            min_overlap=20,
            mapping="first",
            circular=True,
            backtrack=True,
            min_base_freq=0.1,
            ignore_n=True,
        )

        json_str = json.dumps(config.to_dict())
        config_dict = json.loads(json_str)
        self.assertEqual(Config(**config_dict).to_dict(), config.to_dict())

    def test_float_thermo_params_not_truncated(self):
        cfg = Config(primer_hairpin_th_max=47.5, primer_annealing_tempc=64.5)
        self.assertEqual(cfg.primer_hairpin_th_max, 47.5)
        self.assertEqual(cfg.primer_annealing_tempc, 64.5)
        reloaded = Config(**json.loads(json.dumps(cfg.to_dict())))
        self.assertEqual(reloaded.primer_hairpin_th_max, 47.5)
        self.assertEqual(reloaded.primer_annealing_tempc, 64.5)


class TestFlatOptions(unittest.TestCase):
    def test_defaults(self):
        config = Config()
        for option, field in Config.model_fields.items():
            with self.subTest(option=option):
                self.assertTrue(hasattr(config, option))
                self.assertEqual(
                    getattr(DEFAULTS, option),
                    field.get_default(call_default_factory=True),
                )
        self.assertEqual(DEFAULTS.amplicon_size_min, 0)
        self.assertEqual(DEFAULTS.primer_gc_max, 60)

    def test_given_as_a_kwarg(self):
        defaults = Config().to_dict()
        for option, value in defaults.items():
            with self.subTest(option=option):
                config = Config(**{option: value})
                self.assertEqual(config.ignored_kwargs(), [])
                self.assertEqual(config.to_dict()[option], value)

    def test_set_as_an_attribute(self):
        values = Config().to_dict()
        for option in Config.model_fields:
            with self.subTest(option=option):
                config = Config()
                setattr(config, option, values[option])
                self.assertEqual(config.to_dict()[option], values[option])

    def test_setting_an_option_does_not_reset_others(self):
        config = Config()
        config.primer_size_min = 20
        config.amplicon_size = 1000
        self.assertEqual(config.primer_size_min, 20)
        self.assertEqual(config.amplicon_size_min, 360)

    def test_to_dict_has_every_option(self):
        written = Config().to_dict()
        self.assertEqual(sorted(written), sorted(Config.model_fields))
        json.dumps(written)

    def test_round_trip(self):
        for kwargs in ({}, {"high_gc": True}, {"use_annealing": True, "n_pools": 3}):
            with self.subTest(kwargs=kwargs):
                written = json.loads(json.dumps(Config(**kwargs).to_dict()))
                self.assertEqual(Config(**written).to_dict(), written)
                self.assertEqual(Config(**written).ignored_kwargs(), [])

    def test_loads_a_written_config(self):
        written = json.loads(SCHEME_CONFIG.read_text())
        config = Config(**written)
        for option in Config.model_fields:
            if option in written and option != "mismatch_product_size":
                with self.subTest(option=option):
                    self.assertEqual(config.to_dict()[option], written[option])
        self.assertTrue(set(config.ignored_kwargs()).isdisjoint(Config.model_fields))
        self.assertEqual(config.primer_size_max, 34)
        self.assertEqual(config.primer_gc_max, 55)
        self.assertEqual(config.mismatch_product_size, config.amplicon_size_max)

    def test_private_defaults(self):
        self.assertEqual(Config._primer_size_default_min, 19)
        self.assertEqual(Config()._primer_size_hgc_max, 30)

    def test_pickle_and_copy(self):
        config = Config(amplicon_size=600, not_an_option=1)
        for clone in (pickle.loads(pickle.dumps(config)), copy.deepcopy(config)):
            self.assertEqual(clone.to_dict(), config.to_dict())
            self.assertEqual(clone.ignored_kwargs(), ["not_an_option"])

    def test_schema(self):
        schema = Config.model_json_schema()
        self.assertEqual(sorted(schema["properties"]), sorted(Config.model_fields))


class TestValidation(unittest.TestCase):
    def test_invalid_kwarg(self):
        for kwargs in ({"n_pools": 0}, {"min_base_freq": 2}, {"amplicon_size": "big"}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ConfigError) as raised:
                Config(**kwargs)
            self.assertIn(next(iter(kwargs)), raised.exception.message)

    def test_error_is_a_usage_error_and_a_value_error(self):
        with self.assertRaises(UsageError):
            Config(n_pools=0)
        with self.assertRaises(ValueError):
            Config(n_pools=0)

    def test_invalid_assignment(self):
        config = Config()
        with self.assertRaises(ConfigError):
            config.n_pools = 0
        with self.assertRaises(ConfigError):
            config.primer_tm_min = "warm"
        with self.assertRaises(ConfigError):
            config.mapping = "invalid"
        self.assertEqual(config.n_pools, 2)

    def test_assignment_is_coerced(self):
        config = Config()
        config.amplicon_size_max = "1200"
        self.assertEqual(config.amplicon_size_max, 1200)
        config.output = "somewhere"
        self.assertEqual(config.output, pathlib.Path("somewhere"))
        config.primer_scorer_model = pathlib.Path("model.json")
        self.assertEqual(config.primer_scorer_model, "model.json")

    def test_legacy_option(self):
        config = Config(
            primer_scorer_model_path="q5_dct_v1",
            minbasefreq=0.05,
            npools=1,
            dimerscore=-28.0,
            n_cores=4,
        )
        self.assertEqual(config.primer_scorer_model, "q5_dct_v1")
        self.assertEqual(config.min_base_freq, 0.05)
        self.assertEqual(config.n_pools, 1)
        self.assertEqual(config.dimer_score, -28.0)
        self.assertEqual(config.ncores, 4)
        self.assertEqual(config.ignored_kwargs(), [])


class TestIgnoredKwargs(unittest.TestCase):
    def test_unknown_keys_are_recorded(self):
        config = Config(amplicon_size=500, not_an_option=1, in_memory_db=True)
        self.assertEqual(config.amplicon_size, 500)
        self.assertEqual(config.ignored_kwargs(), ["not_an_option", "in_memory_db"])

    def test_none_and_known_keys_are_not_recorded(self):
        config = Config(amplicon_size=500, input_bedfile=None, not_an_option=None)
        self.assertEqual(config.ignored_kwargs(), [])

    def test_not_written_to_the_config(self):
        self.assertNotIn("ignored_kwargs", Config(not_an_option=1).to_dict())
        self.assertNotIn("_ignored_kwargs", Config(not_an_option=1).to_dict())

    def test_metadata_keys_ignored_silently_and_from_json(self):
        cfg = Config.from_json(SCHEME_CONFIG)
        self.assertEqual(cfg.primer_size_max, 34)
        self.assertNotIn("msa_data", cfg.ignored_kwargs())
        self.assertNotIn("primer.bed.md5", cfg.ignored_kwargs())
        self.assertIn("editdist_max", cfg.ignored_kwargs())

        custom = Config(primer_counts={"total": 2}, pair_checks={"OK": 1}, unknown=1)
        self.assertEqual(custom.ignored_kwargs(), ["unknown"])


class TestConfigOptions(unittest.TestCase):
    def test_keeps_only_config_options(self):
        values = {"amplicon_size": 500, "msa": ["a.fasta"], "offline_plots": True}
        self.assertEqual(config_options(values), {"amplicon_size": 500})
        self.assertEqual(Config(**config_options(values)).ignored_kwargs(), [])

    def test_keeps_legacy_options(self):
        values = {"primer_scorer_model_path": "q5_dct_v1", "msa_data": {}}
        self.assertEqual(
            config_options(values), {"primer_scorer_model_path": "q5_dct_v1"}
        )


class TestConfigChanges(unittest.TestCase):
    def test_no_changes(self):
        config = Config()
        file_cfg = json.loads(json.dumps(config.to_dict()))
        self.assertEqual(config_changes(file_cfg, Config(**file_cfg)), [])

    def test_changed_and_unset(self):
        config = Config()
        file_cfg = json.loads(json.dumps(config.to_dict()))
        del file_cfg["formamide_conc"]
        config.amplicon_size_max = 1234
        self.assertEqual(
            config_changes(file_cfg, config),
            [
                f"amplicon_size_max: {file_cfg['amplicon_size_max']} -> 1234",
                f"formamide_conc: unset -> {config.formamide_conc}",
            ],
        )


class TestLoadCliConfig(unittest.TestCase):
    def test_priority_cli_over_user_config_over_defaults(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = pathlib.Path(tmp) / "config.json"
            cfg_path.write_text(
                json.dumps(
                    {
                        "amplicon_size": 600,
                        "amplicon_size_min": 540,
                        "amplicon_size_max": 660,
                        "n_pools": 3,
                        "minbasefreq": 0.05,
                        "high_gc": True,
                        "primer_size_min": 17,
                        "primer_size_max": 30,
                        "primer_gc_min": 30,
                        "primer_gc_max": 67,
                        "force": True,
                        "version": "1.0.0",
                        "output": "/old/output",
                        "background_genomes": ["/nonexistent/host.fa"],
                        "editdist_max": 5,
                    }
                )
            )

            cfg, raw = load_cli_config(
                cfg_path,
                {
                    "amplicon_size": 800,
                    "n_pools": None,
                    "min_base_freq": None,
                    "high_gc": False,
                    "output": pathlib.Path(tmp) / "new_out",
                },
            )
            # CLI wins over user-config
            self.assertEqual(cfg.amplicon_size, 800)
            self.assertEqual(cfg.amplicon_size_min, 720)
            self.assertEqual(cfg.amplicon_size_max, 880)
            self.assertFalse(cfg.high_gc)
            self.assertEqual(cfg.primer_size_min, 19)
            self.assertEqual(cfg.primer_gc_max, 60)
            # User-config wins over defaults (including legacy option minbasefreq)
            self.assertEqual(cfg.n_pools, 3)
            self.assertEqual(cfg.min_base_freq, 0.05)
            # Run-specific keys are NOT inherited from old config
            self.assertFalse(cfg.force)
            self.assertNotEqual(cfg.version, "1.0.0")
            self.assertEqual(cfg.background_genomes, [])
            # Unknown key preserved for warning/reporting
            self.assertEqual(cfg.ignored_kwargs(), ["editdist_max"])
            # Modifications recorded for logging
            changes = cfg.recorded_changes()
            self.assertIn("amplicon_size: 600 -> 800", changes)
            self.assertIn("high_gc: True -> False", changes)
            self.assertEqual(raw["n_pools"], 3)

    def test_prepare_run_dir_logs_recorded_changes_to_file_log(self):
        from primalscheme3.core.report import RunReport, prepare_run_dir

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = pathlib.Path(tmp)
            cfg_path = tmp_path / "user_config.json"
            cfg_path.write_text(json.dumps({"amplicon_size": 600, "n_pools": 3}))
            out_dir = tmp_path / "run_out"

            cfg, _ = load_cli_config(
                cfg_path,
                {"amplicon_size": 700, "output": out_dir},
            )
            report = RunReport(mode="scheme", version="3.5.0")
            prepare_run_dir(out_dir, False, cfg, report, None)

            log_text = (out_dir / "work" / "file.log").read_text()
            self.assertIn("Config param updated: amplicon_size: 600 -> 700", log_text)

    def test_cli_scheme_panel_and_repair_config_flags(self):
        from unittest.mock import patch

        from typer.testing import CliRunner

        from primalscheme3.cli import app
        from primalscheme3.panel.panel_classes import PanelRunModes

        runner = CliRunner()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = pathlib.Path(tmp)
            msa = tmp_path / "msa.fasta"
            msa.write_text(">ref\nACGT\n")
            bed = tmp_path / "primer.bed"
            bed.write_text("ref\t0\t4\t1_LEFT\t1\t+\tACGT\n")
            cfg_path = tmp_path / "old_config.json"
            cfg_path.write_text(
                json.dumps(
                    {
                        "amplicon_size": 600,
                        "n_pools": 3,
                        "high_gc": True,
                        "mode": "entropy",
                        "max_amplicons": 12,
                    }
                )
            )

            with patch("primalscheme3.cli.schemecreate") as mock_sc:
                res = runner.invoke(
                    app,
                    [
                        "scheme-create",
                        "--msa",
                        str(msa),
                        "--output",
                        str(tmp_path / "s_out"),
                        "--config",
                        str(cfg_path),
                        "--no-high-gc",
                    ],
                )
                self.assertEqual(res.exit_code, 0, res.output)
                used_cfg = mock_sc.call_args.kwargs["config"]
                self.assertEqual(used_cfg.amplicon_size, 600)
                self.assertEqual(used_cfg.n_pools, 3)
                self.assertFalse(used_cfg.high_gc)
                self.assertIn("high_gc: True -> False", used_cfg.recorded_changes())

            with patch("primalscheme3.cli.panelcreate") as mock_pc:
                res = runner.invoke(
                    app,
                    [
                        "panel-create",
                        "--msa",
                        str(msa),
                        "--output",
                        str(tmp_path / "p_out"),
                        "--config",
                        str(cfg_path),
                        "--n-pools",
                        "4",
                    ],
                )
                self.assertEqual(res.exit_code, 0, res.output)
                self.assertEqual(
                    mock_pc.call_args.kwargs["mode"], PanelRunModes.ENTROPY
                )
                self.assertEqual(mock_pc.call_args.kwargs["max_amplicons"], 12)
                used_cfg = mock_pc.call_args.kwargs["config"]
                self.assertEqual(used_cfg.amplicon_size, 600)
                self.assertEqual(used_cfg.n_pools, 4)
                self.assertTrue(used_cfg.high_gc)

            with patch("primalscheme3.cli.repair") as mock_rp:
                res = runner.invoke(
                    app,
                    [
                        "repair-mode",
                        "--bedfile",
                        str(bed),
                        "--msa",
                        str(msa),
                        "--output",
                        str(tmp_path / "r_out"),
                    ],
                )
                self.assertEqual(res.exit_code, 0, res.output)
                self.assertIsNone(mock_rp.call_args.kwargs["config_path"])


if __name__ == "__main__":
    unittest.main()
