import json
import pathlib
import tempfile
import unittest

from primalbedtools.scheme import Scheme

from primalscheme3.core.config import Config
from primalscheme3.core.errors import UsageError
from primalscheme3.replace.replace import ReplaceRunModes, replace


class TestRepairMode(unittest.TestCase):
    input_bedfile = pathlib.Path("tests/test_data/test_scheme/primer.bed").absolute()
    input_config = pathlib.Path("tests/test_data/test_scheme/config.json").absolute()
    input_msa = pathlib.Path(
        "tests/test_data/test_scheme/work/reference.fasta"
    ).absolute()

    def setUp(self) -> None:
        # Read in the config file
        with open(self.input_config) as file:
            _cfg: dict = json.load(file)
        self.config = Config(**_cfg)
        return super().setUp()

    def test_ol_replace(self):
        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-replace"
        ) as tempdir:
            tempdir_path = pathlib.Path(tempdir)

            self.config.amplicon_size_max = 1200

            # Run the program
            report = replace(
                config=self.config,
                primerbed=self.input_bedfile,
                primername="1540b43d_11_RIGHT_1",
                msapath=self.input_msa,
                pm=None,
                output=tempdir_path,
                force=True,
                mode=ReplaceRunModes.AddBest,
            )
            self.assertEqual(report.status, "success")
            self.assertEqual(report.mode, "replace")
            self.assertIn("OK", report.pair_checks)
            self.assertTrue((tempdir_path / "work" / "report.json").exists())

            # Read in the output primerbed file
            out_primer_bed = tempdir_path / "primer.bed"
            self.assertTrue(out_primer_bed.exists())

            out_scheme = Scheme.from_file(str(tempdir_path / "primer.bed"))
            for bl in out_scheme.bedlines:
                self.assertFalse(bl.amplicon_name == "1540b43d_11")

    def test_replace_rejects_primer_on_different_chrom(self):
        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-replace-xchrom"
        ) as tempdir:
            td = pathlib.Path(tempdir)
            other_bed = td / "other.bed"
            other_bed.write_text(
                f"{self.input_bedfile.read_text()}"
                "OTHER_CHROM\t100\t120\tdeadbeef_99_LEFT_1\t1\t+\tACGTACGTACGTACGTACGT\n"
                "OTHER_CHROM\t480\t500\tdeadbeef_99_RIGHT_1\t1\t-\tTGCATGCATGCATGCATGCA\n"
            )
            with self.assertRaises(UsageError):
                replace(
                    config=self.config,
                    primerbed=other_bed,
                    primername="deadbeef_99_LEFT_1",
                    msapath=self.input_msa,
                    pm=None,
                    output=td / "out",
                    force=True,
                    mode=ReplaceRunModes.AddBest,
                )


if __name__ == "__main__":
    unittest.main()
