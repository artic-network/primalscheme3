import hashlib
import json
import logging
import pathlib
import tempfile
import unittest

from primalscheme3.core.bedfiles import read_bedlines_to_bedprimerpairs
from primalscheme3.core.config import Config
from primalscheme3.core.mismatches import MatchDB
from primalscheme3.core.msa import MSA
from primalscheme3.core.multiplex import Multiplex
from primalscheme3.core.outputs import write_outputs
from primalscheme3.core.progress_tracker import ProgressManager

SCHEME_DIR = pathlib.Path("tests/test_data/test_scheme").absolute()


def build_multiplex() -> Multiplex:
    config = Config(**json.loads((SCHEME_DIR / "config.json").read_text()))
    logger = logging.getLogger("test_outputs")
    msa = MSA(
        name="reference",
        path=SCHEME_DIR / "work" / "reference.fasta",
        msa_index=0,
        progress_manager=ProgressManager(),
        config=config,
        logger=logger,
    )
    multiplex = Multiplex(config, MatchDB([], [], config), {0: msa})
    bedprimerpairs, _ = read_bedlines_to_bedprimerpairs(SCHEME_DIR / "primer.bed")
    for bpp in bedprimerpairs:
        bpp.msa_index = 0
        multiplex.add_primer_pair_to_pool(bpp, bpp.pool, 0)
    return multiplex


class TestWriteOutputs(unittest.TestCase):
    def test_writes_all_outputs(self):
        multiplex = build_multiplex()
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            out = pathlib.Path(d)
            (out / "work").mkdir()
            write_outputs(
                multiplex,
                out,
                {},
                logging.getLogger("test_outputs"),
                pm=ProgressManager(),
            )

            for name in (
                "primer.bed",
                "amplicon.bed",
                "primertrim.amplicon.bed",
                "reference.fasta",
                "config.json",
                "plot.html",
                "primer.html",
                "work/qc.json",
                "work/primer_thermo.html",
            ):
                self.assertTrue((out / name).stat().st_size > 0, name)

            qc = json.loads((out / "work" / "qc.json").read_text())
            self.assertIn("reference", qc)
            self.assertEqual(
                set(qc["reference"]), {"coverage", "n_amplicons", "n_gaps"}
            )

            cfg = json.loads((out / "config.json").read_text())
            for name in ("primer.bed", "amplicon.bed", "reference.fasta"):
                self.assertEqual(
                    cfg[f"{name}.md5"],
                    hashlib.md5((out / name).read_bytes()).hexdigest(),
                    name,
                )


if __name__ == "__main__":
    unittest.main()
