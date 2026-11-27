import unittest

import numpy as np
from primalschemers import FKmer, RKmer  # type: ignore

from primalscheme3.core.classes import PrimerPair
from primalscheme3.core.errors import BEDFileInvalid
from primalscheme3.core.regions import (
    Region,
    RegionParser,
    covered_region_names,
    uncovered_region_positions,
)


class TestRegion(unittest.TestCase):
    def test_region_initialization(self):
        region = Region("chr1", 100, 200, "region1", 0)
        self.assertEqual(region.chromname, "chr1")
        self.assertEqual(region.start, 100)
        self.assertEqual(region.stop, 200)
        self.assertEqual(region.name, "region1")
        self.assertEqual(region.score, 0)
        self.assertIsNone(region.group)

    def test_region_initialization_with_group(self):
        region = Region("chr1", 100, 200, "region1", 0, "group1")
        self.assertEqual(region.group, "group1")

    def test_region_no_group(self):
        # group not provided
        region = Region("chr1", 100, 200, "region1", 0)
        self.assertIsNone(region.group)
        # Group explicitly set to None
        region = Region("chr1", 100, 200, "region1", 0, None)
        self.assertIsNone(region.group)
        # Group empty str
        region = Region("chr1", 100, 200, "region1", 0, "")
        self.assertIsNone(region.group)

    def test_region_invalid_initialization(self):
        with self.assertRaises(ValueError):
            Region("chr1", 200, 100, "region1", 0)

    def test_region_positions(self):
        region = Region("chr1", 100, 200, "region1", 0)
        self.assertEqual(list(region.positions()), list(range(100, 200)))

    def test_region_hash(self):
        region1 = Region("chr1", 100, 200, "region1", 0)
        region2 = Region("chr1", 100, 200, "region1", 0)
        self.assertEqual(hash(region1), hash(region2))

    def test_region_equality(self):
        region1 = Region("chr1", 100, 200, "region1", 0)
        region2 = Region("chr1", 100, 200, "region1", 0)
        region3 = Region("chr1", 100, 201, "region1", 0)
        self.assertEqual(region1, region2)
        self.assertNotEqual(region1, region3)

    def test_region_to_bed(self):
        # With group
        region = Region("chr1", 100, 200, "region1", 0, "group1")
        self.assertEqual(region.to_bed(), "chr1\t100\t200\tregion1\t0\tgroup1\n")

        # Without group
        region = Region("chr1", 100, 200, "region1", 0)
        self.assertEqual(region.to_bed(), "chr1\t100\t200\tregion1\t0\t\n")


class TestRegionParser(unittest.TestCase):
    def test_from_list(self):
        bed_list = ["chr1", "100", "200", "region1", "0", "group1"]
        region = RegionParser.from_list(bed_list)
        self.assertEqual(region.chromname, "chr1")
        self.assertEqual(region.start, 100)
        self.assertEqual(region.stop, 200)
        self.assertEqual(region.name, "region1")
        self.assertEqual(region.score, 0)
        self.assertEqual(region.group, "group1")

    def test_from_list_invalid(self):
        bed_list = ["chr1", "100", "region1", "0"]
        with self.assertRaises(BEDFileInvalid):
            RegionParser.from_list(bed_list)

    def test_from_list_invalid_integers(self):
        bed_list = ["chr1", "start", "200", "region1", "0"]
        with self.assertRaises(BEDFileInvalid):
            RegionParser.from_list(bed_list)

    def test_from_str(self):
        # With group
        bed_str = "chr1\t100\t200\tregion1\t0\tgroup1"
        region = RegionParser.from_str(bed_str)
        self.assertEqual(region.chromname, "chr1")
        self.assertEqual(region.start, 100)
        self.assertEqual(region.stop, 200)
        self.assertEqual(region.name, "region1")
        self.assertEqual(region.score, 0)
        self.assertEqual(region.group, "group1")

        # With no group col
        bed_str = "chr1\t100\t200\tregion1\t0"
        region = RegionParser.from_str(bed_str)
        self.assertEqual(region.chromname, "chr1")
        self.assertEqual(region.start, 100)
        self.assertEqual(region.stop, 200)
        self.assertEqual(region.name, "region1")
        self.assertEqual(region.score, 0)
        self.assertIsNone(region.group)

        # With empty group col
        bed_str = "chr1\t100\t200\tregion1\t0\t"
        region = RegionParser.from_str(bed_str)
        self.assertEqual(region.chromname, "chr1")
        self.assertEqual(region.start, 100)
        self.assertEqual(region.stop, 200)
        self.assertEqual(region.name, "region1")
        self.assertEqual(region.score, 0)
        self.assertIsNone(region.group)

    def test_from_str_invalid(self):
        bed_str = "chr1\t100\tregion1\t0"
        with self.assertRaises(BEDFileInvalid):
            RegionParser.from_str(bed_str)


class TestUncoveredRegionPositions(unittest.TestCase):
    def test_only_uncovered_positions_in_span(self):
        coverage = np.zeros(100, dtype=bool)
        coverage[40:50] = True
        regions = [Region("chrom", 30, 60, "r", 1), Region("chrom", 90, 95, "r2", 1)]
        self.assertEqual(
            uncovered_region_positions(regions, coverage, 35, 55),
            [*range(35, 40), *range(50, 55)],
        )


def make_pp(fend: int, rstart: int, chrom: str = "chrom") -> PrimerPair:
    pp = PrimerPair(FKmer([b"A" * 20], fend), RKmer([b"T" * 20], rstart), 0)
    pp.chrom_name = chrom
    return pp


class TestCoveredRegionNames(unittest.TestCase):
    def test_overlaps(self):
        regions = [
            Region("chrom", 0, 100, "touch_left", 1),
            Region("chrom", 150, 160, "inside", 1),
            Region("chrom", 190, 300, "partial", 1),
            Region("chrom", 300, 400, "touch_right", 1),
            Region("other", 150, 160, "other_chrom", 1),
            Region("chrom", 155, 158, "inside", 1),
        ]
        self.assertEqual(
            covered_region_names(make_pp(100, 300), regions), ["inside", "partial"]
        )

    def test_no_overlap(self):
        regions = [Region("chrom", 500, 600, "far", 1)]
        self.assertEqual(covered_region_names(make_pp(100, 300), regions), [])

    def test_circular(self):
        regions = [
            Region("chrom", 10, 20, "start", 1),
            Region("chrom", 950, 990, "end", 1),
            Region("chrom", 300, 400, "middle", 1),
        ]
        self.assertEqual(
            covered_region_names(make_pp(900, 50), regions), ["start", "end"]
        )

    def test_name_sanitised(self):
        regions = [Region("chrom", 150, 160, "a,b;c=d", 1)]
        self.assertEqual(covered_region_names(make_pp(100, 300), regions), ["a_b_c_d"])


if __name__ == "__main__":
    unittest.main()
