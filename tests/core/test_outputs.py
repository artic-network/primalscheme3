import hashlib
import json
import logging
import pathlib
import tempfile
import unittest

import numpy as np

from primalscheme3.core.bedfiles import read_bedlines_to_bedprimerpairs
from primalscheme3.core.config import Config, MappingType
from primalscheme3.core.mapping import generate_reference
from primalscheme3.core.mismatches import MatchDB
from primalscheme3.core.msa import MSA
from primalscheme3.core.multiplex import Multiplex
from primalscheme3.core.outputs import write_outputs
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.core.regions import Region

SCHEME_DIR = pathlib.Path("tests/test_data/test_scheme").absolute()


def build_multiplex(add_primers: bool = True) -> Multiplex:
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
    if add_primers:
        bedprimerpairs, _ = read_bedlines_to_bedprimerpairs(SCHEME_DIR / "primer.bed")
        for bpp in bedprimerpairs:
            bpp.msa_index = 0
            multiplex.add_primer_pair_to_pool(bpp, bpp.pool, 0)
    return multiplex


class TestWriteOutputs(unittest.TestCase):
    def test_writes_all_outputs(self):
        multiplex = build_multiplex()
        multiplex.config.primer_scorer_model_sha256 = "deadbeef"
        orig_array = multiplex._msa_dict[0].array.copy()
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
            self.assertTrue(np.array_equal(multiplex._msa_dict[0].array, orig_array))

            for name in (
                "primer.bed",
                "amplicon.bed",
                "primertrim.amplicon.bed",
                "reference.fasta",
                "config.json",
                "plot.html",
                "primer.html",
                "work/qc.json",
                "work/primer_mismatches.tsv",
                "work/primer_thermo.html",
            ):
                self.assertTrue((out / name).stat().st_size > 0, name)

            tsv_lines = (
                (out / "work" / "primer_mismatches.tsv").read_text().splitlines()
            )
            self.assertEqual(
                tsv_lines[0],
                "chrom\tgenome\tprimer\tmismatches\tbest_primer\tprimer_seq\tgenome_seq",
            )
            self.assertGreater(len(tsv_lines), 1)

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
            self.assertEqual(
                cfg["primer_scorer_model"], multiplex.config.primer_scorer_model
            )
            self.assertEqual(cfg["primer_scorer_model_sha256"], "deadbeef")
            bed_pools = [
                line.split("\t")[4]
                for line in (out / "primer.bed").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            self.assertEqual(cfg["primer_counts"]["total"], len(bed_pools))
            self.assertEqual(
                cfg["primer_counts"]["per_pool"],
                {
                    pool: bed_pools.count(pool)
                    for pool in cfg["primer_counts"]["per_pool"]
                },
            )

    def test_mapping_first_and_invalid_mapping(self):
        multiplex = build_multiplex()
        logger = logging.getLogger("test_outputs")
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            out = pathlib.Path(d)
            (out / "work").mkdir()
            multiplex.config.mapping = MappingType.FIRST
            write_outputs(multiplex, out, {}, logger, pm=None)
            ref_lines = (out / "reference.fasta").read_text().splitlines()
            self.assertTrue(ref_lines[0].startswith(">"))
            self.assertEqual(
                "".join(ref_lines[1:]),
                generate_reference(multiplex._msa_dict[0].array),
            )

            out_bad = pathlib.Path(d) / "bad"
            (out_bad / "work").mkdir(parents=True)
            object.__setattr__(multiplex.config, "mapping", "invalid")
            with self.assertRaises(ValueError):
                write_outputs(multiplex, out_bad, {}, logger, pm=None)

    def test_regions_sets_covered_region_attribute(self):
        multiplex = build_multiplex()
        regions = [Region("MN908947.3", 200, 400, "target_a", 1)]
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            out = pathlib.Path(d)
            (out / "work").mkdir()
            write_outputs(
                multiplex,
                out,
                {},
                logging.getLogger("test_outputs"),
                regions=regions,
                pm=None,
            )
            bed_text = (out / "primer.bed").read_text()
            self.assertIn("# cr=CoveredRegions", bed_text)
            self.assertIn("cr=target_a", bed_text)

    def test_skips_primer_heatmap_when_msa_has_no_primers(self):
        multiplex = build_multiplex(add_primers=False)
        logger = logging.getLogger("test_outputs")
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            out = pathlib.Path(d)
            (out / "work").mkdir()
            with self.assertLogs("test_outputs", level="WARNING") as cm:
                write_outputs(multiplex, out, {}, logger, pm=None)
            self.assertTrue(any("Skipping Plot!" in m for m in cm.output))
            self.assertTrue((out / "config.json").is_file())


if __name__ == "__main__":
    unittest.main()
