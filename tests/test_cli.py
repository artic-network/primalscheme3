import pathlib
import re
import tempfile
import unittest
from unittest import mock

from typer.testing import CliRunner

from primalscheme3.cli import app

ANSI = re.compile(r"\x1b\[[0-9;]*m")

MSA = "tests/core/test_mismatch.fasta"

DOWNSAMPLE_ARGS = {
    "--downsample-target": 0.95,
    "--downsample-max-dct": -1.5,
    "--downsample-always-add-prop": 0.3,
    "--primer-scorer-model": "q5_dct_v1",
}


class TestDownsampleOptions(unittest.TestCase):
    """scheme-create and panel-create expose the downsampling settings."""

    def test_shown_in_help(self):
        for command in ("scheme-create", "panel-create"):
            result = CliRunner().invoke(
                app, [command, "--help"], env={"COLUMNS": "200"}
            )
            self.assertEqual(result.exit_code, 0, result.output)
            for option in ("--downsample", *DOWNSAMPLE_ARGS):
                with self.subTest(command=command, option=option):
                    self.assertIn(option, ANSI.sub("", result.output))

    def test_passed_to_config(self):
        args = ["--downsample"]
        for option, value in DOWNSAMPLE_ARGS.items():
            args += [option, str(value)]

        for command, target in (
            ("scheme-create", "schemecreate"),
            ("panel-create", "panelcreate"),
        ):
            with (
                self.subTest(command=command),
                tempfile.TemporaryDirectory() as d,
                mock.patch(f"primalscheme3.cli.{target}") as run,
            ):
                out = str(pathlib.Path(d) / "out")
                result = CliRunner().invoke(
                    app, [command, "--msa", MSA, "--output", out, *args]
                )
                self.assertEqual(result.exit_code, 0, result.output)
                config = run.call_args.kwargs["config"]
                self.assertTrue(config.downsample)
                self.assertEqual(config.downsample_target, 0.95)
                self.assertEqual(config.downsample_max_dct, -1.5)
                self.assertEqual(config.downsample_always_add_prop, 0.3)
                self.assertEqual(config.primer_scorer_model, "q5_dct_v1")

    def test_out_of_range_rejected(self):
        for option, value in (
            ("--downsample-max-dct", "1"),
            ("--downsample-target", "1.5"),
            ("--downsample-always-add-prop", "-0.1"),
        ):
            with self.subTest(option=option):
                result = CliRunner().invoke(
                    app,
                    ["scheme-create", "--msa", MSA, "--output", "x", option, value],
                )
                self.assertNotEqual(result.exit_code, 0)


class TestRepairCliOptions(unittest.TestCase):
    BED = "tests/test_data/test_scheme/primer.bed"
    CFG = "tests/test_data/test_scheme/config.json"

    def test_shown_in_help(self):
        result = CliRunner().invoke(
            app, ["repair-mode", "--help"], env={"COLUMNS": "200"}
        )
        self.assertEqual(result.exit_code, 0, result.output)
        plain = ANSI.sub("", result.output)
        self.assertIn("--min-base-freq", plain)
        self.assertIn("--offline-plots", plain)
        self.assertIn("--online-plots", plain)

    def test_min_base_freq_forwarded(self):
        for extra_args, expected in (
            ([], None),
            (["--min-base-freq", "0.1"], 0.1),
        ):
            with (
                self.subTest(extra_args=extra_args),
                tempfile.TemporaryDirectory() as d,
                mock.patch("primalscheme3.cli.repair") as run,
            ):
                out = str(pathlib.Path(d) / "out")
                result = CliRunner().invoke(
                    app,
                    [
                        "repair-mode",
                        "--bedfile",
                        self.BED,
                        "--msa",
                        MSA,
                        "--config",
                        self.CFG,
                        "--output",
                        out,
                        *extra_args,
                    ],
                )
                self.assertEqual(result.exit_code, 0, result.output)
                self.assertEqual(run.call_args.kwargs["min_base_freq"], expected)

    def test_offline_plots_forwarded(self):
        for extra_args, expected in (
            ([], True),
            (["--offline-plots"], True),
            (["--online-plots"], False),
        ):
            with (
                self.subTest(extra_args=extra_args),
                tempfile.TemporaryDirectory() as d,
                mock.patch("primalscheme3.cli.repair") as run,
            ):
                out = str(pathlib.Path(d) / "out")
                result = CliRunner().invoke(
                    app,
                    [
                        "repair-mode",
                        "--bedfile",
                        self.BED,
                        "--msa",
                        MSA,
                        "--config",
                        self.CFG,
                        "--output",
                        out,
                        *extra_args,
                    ],
                )
                self.assertEqual(result.exit_code, 0, result.output)
                self.assertEqual(run.call_args.kwargs["offline_plots"], expected)

    def test_out_of_range_rejected(self):
        for value in ("-0.1", "1.5"):
            with self.subTest(value=value):
                result = CliRunner().invoke(
                    app,
                    [
                        "repair-mode",
                        "--bedfile",
                        self.BED,
                        "--msa",
                        MSA,
                        "--config",
                        self.CFG,
                        "--output",
                        "x",
                        "--min-base-freq",
                        value,
                    ],
                )
                self.assertNotEqual(result.exit_code, 0)


class TestCliHelp(unittest.TestCase):
    COMMANDS = (
        "scheme-create",
        "replace-primerpair",
        "panel-create",
        "interactions",
        "mispriming",
        "repair-mode",
        "visualise-primer-mismatches",
        "visualise-primer-dct",
        "visualise-bedfile",
    )

    def test_root_help_lists_expected_commands(self):
        result = CliRunner().invoke(app, ["--help"], env={"COLUMNS": "200"})
        self.assertEqual(result.exit_code, 0, result.output)
        plain = ANSI.sub("", result.output)
        for cmd in self.COMMANDS:
            with self.subTest(cmd=cmd):
                self.assertIn(cmd, plain)
        self.assertNotIn("downsample-existing-scheme", plain)

    def test_all_subcommands_help(self):
        for cmd in self.COMMANDS:
            with self.subTest(cmd=cmd):
                result = CliRunner().invoke(
                    app, [cmd, "--help"], env={"COLUMNS": "200"}
                )
                self.assertEqual(result.exit_code, 0, result.output)
                if cmd == "mispriming":
                    plain = ANSI.sub("", result.output)
                    self.assertIn("ungapped", plain)
                    self.assertIn("on_target", plain)

    def test_replace_cli_exits_nonzero_on_failed_report(self):
        from unittest import mock

        from primalscheme3.core.report import STATUS_FAILED, RunReport

        with tempfile.TemporaryDirectory() as d:
            td = pathlib.Path(d)
            bed = td / "primer.bed"
            bed.write_text("ref\t0\t20\tabcd_1_LEFT_1\t1\t+\tACGTACGTACGTACGTACGT\n")
            msa = td / "msa.fasta"
            msa.write_text(">ref\n" + "ACGT" * 50 + "\n")
            cfg = td / "config.json"
            cfg.write_text("{}")

            failed_report = RunReport(mode="replace", version="3.5.1")
            failed_report.status = STATUS_FAILED
            with mock.patch("primalscheme3.cli.replace", return_value=failed_report):
                result = CliRunner().invoke(
                    app,
                    [
                        "replace-primerpair",
                        "abcd_1_LEFT_1",
                        str(bed),
                        str(msa),
                        "--amplicon-size-min",
                        "360",
                        "--amplicon-size-max",
                        "440",
                        "--config-path",
                        str(cfg),
                        "--output",
                        str(td / "out"),
                    ],
                )
            self.assertNotEqual(result.exit_code, 0)


if __name__ == "__main__":
    unittest.main()
