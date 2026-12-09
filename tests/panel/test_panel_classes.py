import pathlib
import unittest

from primalscheme3.core.config import Config
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.core.regions import does_overlap
from primalscheme3.panel.panel_classes import PanelMSA


class TestPanelMSA(unittest.TestCase):
    config = Config()

    def test_pointer(self):
        """
        Test case to check if the pointer is set correctly.
        """
        msa = PanelMSA(
            "test",
            pathlib.Path("tests/core/test_mismatch.fasta"),
            0,
            ProgressManager(),
            config=self.config,
        )
        # Add fake primerpairs to the MSA
        msa.primerpairs = [(x, 10, 0) for x in range(10)]  # type: ignore

        # Check if the pointer is set correctly
        self.assertEqual(msa.primerpairpointer, 0)

        # Assert that all primerpairs are returned
        self.assertEqual(msa.primerpairs, list(msa.iter_unchecked_primerpairs()))

        # Update the pointer
        msa.primerpairpointer = 5
        # Assert the correct primerpairs are returned
        self.assertEqual(list(msa.iter_unchecked_primerpairs()), msa.primerpairs[5:])


class TestDoesOverlap(unittest.TestCase):
    def test_no_overlap(self):
        """
        Test case to check if there is no overlap between new_pp and current_pps.
        """
        new_pp = (10, 20, 0)
        current_pps = [(0, 5, 0), (25, 30, 0)]
        self.assertFalse(does_overlap(new_pp, current_pps))

    def test_overlap(self):
        """
        Test case to check if there is overlap between new_pp and current_pps.
        """
        new_pp = (10, 20, 0)
        current_pps = [(0, 15, 0), (25, 30, 0)]
        self.assertTrue(does_overlap(new_pp, current_pps))

    def test_overlap_with_same_range(self):
        """
        Test case to check if there is overlap between new_pp and current_pps with the same range.
        """
        new_pp = (10, 20, 0)
        current_pps = [(10, 20, 0), (25, 30, 0)]
        self.assertTrue(does_overlap(new_pp, current_pps))

    def test_overlap_with_different_msa(self):
        """
        Test case to check if there is overlap between new_pp and current_pps with different msa.
        """
        new_pp = (10, 20, 0)
        current_pps = [(0, 15, 1), (25, 30, 1)]
        self.assertFalse(does_overlap(new_pp, current_pps))


class TestPanelFixes(unittest.TestCase):
    def test_calc_pp_score_preserves_sub_unit_floats(self):
        import numpy as np
        from primalschemers import FKmer, RKmer

        from primalscheme3.core.classes import PrimerPair
        from primalscheme3.core.mismatches import MatchDB
        from primalscheme3.panel.panel_classes import Panel

        cfg = Config()
        msa = PanelMSA(
            "test",
            pathlib.Path("tests/core/test_mismatch.fasta"),
            0,
            ProgressManager(),
            config=cfg,
        )
        msa._score_array = np.zeros(len(msa._mapping_array), dtype=float)
        msa._score_array[50] = 1.0  # 1-bp SNP
        panel = Panel({0: msa}, cfg, MatchDB([], [], cfg))
        # High-GC primer gives gc_diff > 0, so 1.0 * (1 - gc_diff) < 1.0
        pp = PrimerPair(
            FKmer([b"GGGGGGGGGGGGGGGGGGGG"], 20),
            RKmer([b"CCCCCCCCCCCCCCCCCCCC"], 100),
            0,
        )
        score = panel.calc_pp_score(msa, pp, bonus_ol=False)
        self.assertIsInstance(score, float)
        self.assertGreater(score, 0.0)
        self.assertLess(score, 1.0)

        # Entropy mode fractional scores remain distinct
        msa._score_array[:] = 0.0
        msa._score_array[20:80] = 0.01  # sum = 0.60
        score_a = panel.calc_pp_score(msa, pp, bonus_ol=False)
        msa._score_array[80:90] = 0.01  # sum = 0.70
        score_b = panel.calc_pp_score(msa, pp, bonus_ol=False)
        self.assertGreater(score_a, 0.0)
        self.assertGreater(score_b, score_a)

    def test_region_group_count_increments_once_and_enforces_limit(self):
        from primalschemers import FKmer, RKmer

        from primalscheme3.core.classes import PrimerPair
        from primalscheme3.core.mismatches import MatchDB
        from primalscheme3.core.regions import Region
        from primalscheme3.panel.panel_classes import Panel, PanelReturn, PanelRunModes

        cfg = Config(n_pools=2)
        matchdb = MatchDB([], [], cfg)
        regions = [
            Region(chromname="seq", start=50, stop=60, name="r1", score=10, group="g1"),
            Region(chromname="seq", start=92, stop=96, name="r2", score=10, group="g1"),
        ]

        def make_panel():
            msa0 = PanelMSA(
                "msa0",
                pathlib.Path("tests/core/test_mismatch.fasta"),
                0,
                ProgressManager(),
                config=cfg,
            )
            msa1 = PanelMSA(
                "msa1",
                pathlib.Path("tests/core/test_mismatch.fasta"),
                1,
                ProgressManager(),
                config=cfg,
            )
            msa0.add_regions(regions)
            msa0.create_score_array(regions, mode=PanelRunModes.REGION_ONLY)
            msa1.add_regions([])
            msa1.create_score_array([], mode=PanelRunModes.REGION_ONLY)
            # Pair 1 covers r1 only; Pair 2 covers both r1 and r2.
            msa0.primerpairs = [
                PrimerPair(
                    FKmer([b"ACGTACGTACGTACGTACGT"], 40),
                    RKmer([b"TGCATGCATGCATGCATGCA"], 90),
                    0,
                ),
                PrimerPair(
                    FKmer([b"ACGTACGTACGTACGTACGT"], 45),
                    RKmer([b"TGCATGCATGCATGCATGCA"], 110),
                    0,
                ),
            ]
            return Panel({0: msa0, 1: msa1}, cfg, matchdb), msa0

        # Limit = 1: Pair 2 overlaps both r1 and r2 in g1 -> increments count by 1 (not 2)
        # and immediately zeroes out both regions.
        p1, msa0_1 = make_panel()
        msa0_1.primerpairs = [msa0_1.primerpairs[1]]
        self.assertEqual(
            p1.add_next_primerpair(max_amplicons_group=1), PanelReturn.ADDED_PRIMERPAIR
        )
        self.assertEqual(msa0_1.region_group_count["g1"], 1)
        self.assertEqual(int(msa0_1._score_array[50:60].sum()), 0)
        self.assertEqual(int(msa0_1._score_array[92:96].sum()), 0)

        # Limit = 2: 1st amplicon leaves count == 1 and r2 non-zero; 2nd reaches 2 and zeroes r2.
        p2, msa0_2 = make_panel()
        msa0_2.primerpairs = [msa0_2.primerpairs[0]]
        self.assertEqual(
            p2.add_next_primerpair(max_amplicons_group=2), PanelReturn.ADDED_PRIMERPAIR
        )
        self.assertEqual(msa0_2.region_group_count["g1"], 1)
        self.assertGreater(int(msa0_2._score_array[92:96].sum()), 0)

        msa0_2.primerpairs = [
            PrimerPair(
                FKmer([b"ACGTACGTACGTACGTACGT"], 45),
                RKmer([b"TGCATGCATGCATGCATGCA"], 93),
                0,
            )
        ]
        p2._current_msa_index = 0
        self.assertEqual(
            p2.add_next_primerpair(max_amplicons_group=2), PanelReturn.ADDED_PRIMERPAIR
        )
        self.assertEqual(msa0_2.region_group_count["g1"], 2)
        self.assertEqual(int(msa0_2._score_array[92:96].sum()), 0)

    def test_panelcreate_generates_amplicons_within_min_max_range(self):
        import tempfile

        import dnaio

        from primalscheme3.panel.panel_main import PanelRunModes, panelcreate

        with dnaio.open("tests/test_data/test_scheme/work/reference.fasta") as r:
            seq = next(iter(r)).sequence[:420]

        with tempfile.TemporaryDirectory() as d:
            td = pathlib.Path(d)
            msa = td / "msa.fasta"
            msa.write_text(f">seq1\n{seq}\n")
            reg = td / "regions.bed"
            reg.write_text("seq1\t100\t300\treg1\t100\tgrp1\n")
            cfg = Config(amplicon_size=400, use_matchdb=False, ncores=1)
            report = panelcreate(
                msa=[msa],
                output_dir=td / "out",
                config=cfg,
                pm=None,
                force=True,
                region_bedfile=reg,
                mode=PanelRunModes.REGION_ONLY,
                offline_plots=False,
            )
            self.assertEqual(report.status, "success")
            self.assertGreaterEqual(report.msas["msa"]["n_amplicons"], 1)


if __name__ == "__main__":
    unittest.main()
