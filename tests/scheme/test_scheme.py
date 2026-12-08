import pathlib
import unittest

from primalschemers import FKmer, RKmer  # type: ignore

from primalscheme3.core.classes import PrimerPair
from primalscheme3.core.config import Config
from primalscheme3.core.mismatches import MatchDB
from primalscheme3.core.msa import MSA
from primalscheme3.scheme.classes import Scheme, SchemeReturn


class TestScheme(unittest.TestCase):
    def setUp(self) -> None:
        self.config = Config()
        self.matchdb = MatchDB([], [], self.config)  # Create an empty matchdb
        self.inputfile_path = pathlib.Path(
            "./tests/core/test_mismatch.fasta"
        ).absolute()

        self.msa = MSA("test", self.inputfile_path, 0, None, self.config)

        return super().setUp()

    def test_get_leading_coverage_edge(self):
        """
        Test the method get_leading_coverage_edge
        """
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        primerpair = PrimerPair(
            FKmer([b"A"], 10),
            RKmer([b"T"], 20),
            0,
        )

        # Add a primerpair to pool 0
        scheme.add_primer_pair_to_pool(primerpair, 0, 0)

        # Check that the leading coverage edge is correct
        self.assertEqual(
            scheme.get_leading_coverage_edge(),
            20,
        )

    def test_get_leading_amplicon_edge(self):
        """
        Test the method get_leading_coverage_edge
        """
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        primerpair = PrimerPair(FKmer([b"AA"], 10), RKmer([b"TT"], 20), 0)

        # Add a primerpair to pool 0
        scheme.add_primer_pair_to_pool(primerpair, 0, 0)

        # Check that the leading coverage edge is correct
        self.assertEqual(
            scheme.get_leading_amplicon_edge(),
            22,
        )

    def test_find_ol_primerpairs(self):
        """
        Test the method find_ol_primerpairs to produce the correct primerpairs
        """
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        primerpair = PrimerPair(FKmer([b"AA"], 10), RKmer([b"TT"], 20), 0)
        # Add a primerpair to pool 0
        scheme.add_primer_pair_to_pool(primerpair, 0, 0)

        # Create some overlapping primerpairs
        all_ol_primerpair = [
            PrimerPair(FKmer([b"AAA"], x), RKmer([b"TTT"], x + 100), 0)
            for x in range(50, 300, 10)
        ]
        # See which primers could ol
        pos_ol_primerpair = scheme.find_ol_primerpairs(
            all_ol_primerpair, self.config.min_overlap
        )

        # Make sure all primers have an overlap
        self.assertTrue(
            all(
                x.fprimer.end <= primerpair.rprimer.start - self.config.min_overlap
                for x in pos_ol_primerpair
            )
        )

    def test_backtrack(self):
        self.config.min_overlap = 0
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        primerpair = PrimerPair(
            FKmer([b"ACCAACGATGGTGTGTCCAT"], 10),
            RKmer([b"CTTGTCGAACCGCATACCCT"], 50),
            0,
        )
        all_ol_primerpair = [
            PrimerPair(
                FKmer([b"GCGACGGGTACGAGTGGTCT"], x),
                RKmer([b"CGTTCCATTGCATCGCGATCTC"], x + 100),
                0,
            )
            for x in range(40, 300, 10)
        ]
        # Add the first primerpair
        scheme.add_primer_pair_to_pool(primerpair, 0, 0)

        # Add second blocking primerpair.
        # Same right end prevents ol
        block_pp = PrimerPair(FKmer([b"AA"], 15), RKmer([b"TT"], 50), 0)
        scheme.add_primer_pair_to_pool(block_pp, 1, 0)

        # Show no ol primerpairs can be added
        self.assertEqual(
            scheme.try_ol_primerpairs(all_ol_primerpair, 0),
            SchemeReturn.NO_OL_PRIMERPAIR,
        )

        # Show bt can solve it
        self.assertEqual(
            scheme.try_backtrack(all_ol_primerpair, 0), SchemeReturn.ADDED_BACKTRACKED
        )
        # Blocking as been replaced with new pp
        self.assertTrue(scheme._last_pp_added[-1] != block_pp)
        self.assertTrue(scheme._last_pp_added[-1] in all_ol_primerpair)

    def test_backtrack_guards_single_pool_cross_msa_and_bed_pp(self):
        from primalscheme3.core.bedfiles import BedPrimerPair

        # Single pool -> NO_BACKTRACK without removing anything
        cfg1 = Config(n_pools=1)
        scheme1 = Scheme(config=cfg1, matchDB=self.matchdb, msa_dict={0: self.msa})
        pp1 = PrimerPair(FKmer([b"A"], 10), RKmer([b"T"], 50), 0)
        scheme1.add_primer_pair_to_pool(pp1, 0, 0)
        self.assertEqual(scheme1.try_backtrack([], 0), SchemeReturn.NO_BACKTRACK)
        self.assertEqual(scheme1._last_pp_added, [pp1])

        # Cross-MSA guard -> keeps original msa_index intact
        scheme2 = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        pp_other = PrimerPair(FKmer([b"A"], 10), RKmer([b"T"], 50), 99)
        scheme2.add_primer_pair_to_pool(pp_other, 0, 99)
        self.assertEqual(scheme2.try_backtrack([], 0), SchemeReturn.NO_BACKTRACK)
        self.assertEqual(scheme2._last_pp_added[-1].msa_index, 99)

        # BedPrimerPair guard -> does not backtrack pre-loaded BED primer
        bed_pp = BedPrimerPair(
            FKmer([b"A"], 10), RKmer([b"T"], 50), 0, "chr", "pref", 1, 0
        )
        scheme2.add_primer_pair_to_pool(bed_pp, 1, 0)
        self.assertEqual(scheme2.try_backtrack([], 0), SchemeReturn.NO_BACKTRACK)
        self.assertIs(scheme2._last_pp_added[-1], bed_pp)

    def test_backtrack_checks_full_pool_overlap(self):
        self.config.min_overlap = 0
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        # Pool 0 has two primers: [10..50] and [200..250].
        # Pool 1 has blocking [180..220].
        # A replacement candidate at [15..45] overlaps the FIRST primer in pool 0!
        p0_first = PrimerPair(
            FKmer([b"ACCAACGATGGTGTGTCCAT"], 30),
            RKmer([b"CTTGTCGAACCGCATACCCT"], 50),
            0,
        )
        p0_second = PrimerPair(
            FKmer([b"ACCAACGATGGTGTGTCCAT"], 220),
            RKmer([b"CTTGTCGAACCGCATACCCT"], 250),
            0,
        )
        p1_block = PrimerPair(
            FKmer([b"ACCAACGATGGTGTGTCCAT"], 200),
            RKmer([b"CTTGTCGAACCGCATACCCT"], 220),
            0,
        )
        scheme.add_primer_pair_to_pool(p0_first, 0, 0)
        scheme.add_primer_pair_to_pool(p1_block, 1, 0)
        scheme.add_primer_pair_to_pool(p0_second, 0, 0)

        overlapping_cand = PrimerPair(
            FKmer([b"GCGACGGGTACGAGTGGTCT"], 35),
            RKmer([b"CGTTCCATTGCATCGCGATCTC"], 100),
            0,
        )
        self.assertEqual(
            scheme.try_backtrack([overlapping_cand], 0), SchemeReturn.NO_BACKTRACK
        )

    def test_try_circular_handles_empty_pool(self):
        scheme = Scheme(
            config=self.config, matchDB=self.matchdb, msa_dict={0: self.msa}
        )
        pp = PrimerPair(
            FKmer([b"ACCAACGATGGTGTGTCCAT"], 30),
            RKmer([b"CTTGTCGAACCGCATACCCT"], 400),
            0,
        )
        scheme.add_primer_pair_to_pool(pp, 0, 0)
        # Pool 1 is empty; try_circular must not raise IndexError
        self.assertEqual(scheme.try_circular(self.msa), SchemeReturn.NO_CIRCULAR)

    def test_schemecreate_continues_after_backtrack_without_walk(self):
        import tempfile
        from unittest import mock

        from primalscheme3.scheme.scheme_main import schemecreate

        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "out"
            cfg = Config(backtrack=True, use_matchdb=False)
            calls = []

            def fake_ol(self_s, all_pp, msa_idx):
                calls.append("ol")
                if calls.count("ol") == 1:
                    pp = all_pp[0]
                    self_s.add_primer_pair_to_pool(pp, 0, msa_idx)
                    return SchemeReturn.ADDED_FIRST_PRIMERPAIR
                if calls.count("ol") == 2:
                    return SchemeReturn.NO_OL_PRIMERPAIR
                return SchemeReturn.NO_FIRST_PRIMERPAIR

            def fake_bt(self_s, all_pp, msa_idx):
                calls.append("bt")
                return SchemeReturn.ADDED_BACKTRACKED

            def fake_walk(self_s, all_pp, msa_idx):
                calls.append("walk")
                return SchemeReturn.NO_WALK_PRIMERPAIR

            with (
                mock.patch.object(Scheme, "try_ol_primerpairs", fake_ol),
                mock.patch.object(Scheme, "try_backtrack", fake_bt),
                mock.patch.object(Scheme, "try_walk_primerpair", fake_walk),
            ):
                schemecreate(
                    msa=[self.inputfile_path],
                    output_dir=out,
                    config=cfg,
                    pm=None,
                    force=True,
                    offline_plots=False,
                )
            self.assertEqual(calls, ["ol", "ol", "bt", "ol"])


if __name__ == "__main__":
    unittest.main()
