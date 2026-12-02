import json
import pathlib
import tempfile
import unittest

from primalscheme3.core.config import Config
from primalscheme3.core.errors import MSAFileInvalid, UsageError
from primalscheme3.core.report import (
    REPORT_VERSION,
    RunReport,
    bedline_primer_counts,
    prepare_run_dir,
    run_lifecycle,
)


class TestRunReport(unittest.TestCase):
    def test_finish_marks_success(self):
        report = RunReport(mode="scheme")
        self.assertEqual(report.status, "running")
        self.assertIsNone(report.primer_counts)
        report.finish()
        self.assertEqual(report.status, "success")
        self.assertIsNone(report.error)

    def test_finish_keeps_a_failure(self):
        report = RunReport(mode="replace")
        report.status = "failed"
        report.finish()
        self.assertEqual(report.status, "failed")

    def test_fail_with_a_user_error(self):
        report = RunReport(mode="scheme")
        report.fail(MSAFileInvalid("bad msa"))
        self.assertEqual(report.status, "failed")
        self.assertEqual(
            report.error,
            {"type": "MSAFileInvalid", "message": "bad msa", "user_error": True},
        )

    def test_fail_with_an_internal_error(self):
        report = RunReport(mode="scheme")
        report.fail(KeyError("missing"))
        self.assertEqual(report.error["type"], "KeyError")
        self.assertFalse(report.error["user_error"])
        self.assertIn("missing", report.error["message"])

    def test_messages(self):
        report = RunReport(mode="scheme")
        report.add_message("warning", "NO_KMERS", "nothing usable", chrom="msa1")
        report.add_message("warning", "CONFIG_KEY_IGNORED", "ignored")
        self.assertEqual(
            report.messages,
            [
                {
                    "level": "warning",
                    "code": "NO_KMERS",
                    "chrom": "msa1",
                    "message": "nothing usable",
                },
                {
                    "level": "warning",
                    "code": "CONFIG_KEY_IGNORED",
                    "chrom": None,
                    "message": "ignored",
                },
            ],
        )

    def test_write(self):
        report = RunReport(mode="panel")
        report.msa("msa1")["coverage"] = 50.0
        report.finish()
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d)
            (out / "work").mkdir()
            report.write(out)
            written = json.loads((out / "work" / "report.json").read_text())
        self.assertEqual(written["report_version"], REPORT_VERSION)
        self.assertEqual(written["mode"], "panel")
        self.assertEqual(written["status"], "success")
        self.assertEqual(written["msas"], {"msa1": {"coverage": 50.0}})

    def test_write_without_a_work_dir(self):
        with tempfile.TemporaryDirectory() as d:
            RunReport(mode="scheme").write(pathlib.Path(d))
            self.assertEqual(list(pathlib.Path(d).iterdir()), [])


class TestBedlinePrimerCounts(unittest.TestCase):
    def test_counts_per_pool_and_total(self):
        class _BL:
            def __init__(self, pool: int):
                self.pool = pool

        self.assertEqual(
            bedline_primer_counts([], n_pools=2),
            {"total": 0, "per_pool": {"1": 0, "2": 0}},
        )
        self.assertEqual(
            bedline_primer_counts([_BL(1), _BL(1), _BL(3)], n_pools=2),
            {"total": 3, "per_pool": {"1": 2, "2": 0, "3": 1}},
        )


class TestRunHelpers(unittest.TestCase):
    def test_run_lifecycle_writes_pretty_report_on_success_and_failure(self):
        with tempfile.TemporaryDirectory() as d:
            out_ok = pathlib.Path(d) / "ok"
            (out_ok / "work").mkdir(parents=True)
            with run_lifecycle("scheme", out_ok) as report:
                self.assertEqual(report.status, "running")
            self.assertEqual(report.status, "success")
            raw = (out_ok / "work" / "report.json").read_text()
            self.assertIn("\n", raw.strip())
            self.assertEqual(json.loads(raw)["status"], "success")

            out_fail = pathlib.Path(d) / "fail"
            (out_fail / "work").mkdir(parents=True)
            with self.assertRaises(UsageError), run_lifecycle("panel", out_fail):
                raise UsageError("bad inputs")
            failed = json.loads((out_fail / "work" / "report.json").read_text())
            self.assertEqual(failed["status"], "failed")
            self.assertTrue(failed["error"]["user_error"])
            self.assertEqual(failed["error"]["message"], "bad inputs")

    def test_prepare_run_dir_existing_requires_force(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(UsageError):
                prepare_run_dir(
                    pathlib.Path(d), False, Config(), RunReport(mode="scheme"), None
                )


if __name__ == "__main__":
    unittest.main()
