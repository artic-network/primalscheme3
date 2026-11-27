import unittest

from primalschemers import FKmer, RKmer  # type: ignore

from primalscheme3.core.classes import PrimerPair
from primalscheme3.replace.replace import (
    find_neighbours,
    overlaps_a_neighbour,
)


def make_pp(fend: int, rstart: int, pool: int) -> PrimerPair:
    pp = PrimerPair(FKmer([b"A" * 20], fend), RKmer([b"T" * 20], rstart), 0)
    pp.pool = pool
    return pp


class TestNeighbours(unittest.TestCase):
    def test_find_neighbours_other_pools(self):
        wanted = make_pp(1000, 2000, 0)
        left_p1 = make_pp(200, 1100, 1)
        left_p2 = make_pp(500, 1300, 2)
        same_pool = make_pp(100, 1050, 0)
        right_p1 = make_pp(1900, 2900, 1)
        far = make_pp(3000, 4000, 2)
        left, right = find_neighbours(
            wanted, [wanted, left_p1, left_p2, same_pool, right_p1, far]
        )
        self.assertEqual(left, [left_p1, left_p2])
        self.assertEqual(right, [right_p1])

    def test_overlaps_a_neighbour(self):
        neighbours = [make_pp(200, 1100, 1), make_pp(500, 1300, 2)]
        self.assertTrue(overlaps_a_neighbour(make_pp(1200, 2000, 0), neighbours))
        self.assertFalse(overlaps_a_neighbour(make_pp(1300, 2000, 0), neighbours))


if __name__ == "__main__":
    unittest.main()
