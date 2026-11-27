import gzip
import pathlib
import tempfile
import unittest

from typer.testing import CliRunner

from primalscheme3.cli import app
from primalscheme3.mispriming.mispriming import mispriming_search

SCHEME = pathlib.Path("tests/test_data/test_scheme")
REFERENCE = SCHEME / "reference.fasta"


def first_bedlines(n: int, pool: int | None = None) -> str:
    lines = [
        line.split("\t")
        for line in (SCHEME / "primer.bed").read_text().splitlines()
        if not line.startswith("#")
    ][:n]
    if pool is not None:
        for line in lines:
            line[4] = str(pool)
    return "".join("\t".join(line) + "\n" for line in lines)


def rows(tsv: str) -> list[dict[str, str]]:
    header, *lines = (line.split("\t") for line in tsv.splitlines())
    return [dict(zip(header, line, strict=True)) for line in lines]


class TestMisprimingSearch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = pathlib.Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def bedfile(self, text: str) -> pathlib.Path:
        path = self.dir / "primer.bed"
        path.write_text(text)
        return path

    def search(self, bed: pathlib.Path, **kwargs) -> list[dict[str, str]]:
        options = {
            "background_paths": [REFERENCE],
            "kmer_size": 19,
            "fuzzy": True,
            "max_size": None,
            "all_hits": False,
        }
        return rows(mispriming_search(bed, **{**options, **kwargs}))

    def test_scheme_has_no_products(self):
        self.assertEqual(self.search(SCHEME / "primer.bed"), [])

    def test_all_hits_on_target(self):
        hits = self.search(SCHEME / "primer.bed", all_hits=True)
        self.assertEqual(len(hits), 58)
        self.assertTrue(all(h["on_target"] == "True" for h in hits))

    def test_hit_positions_are_3_prime_ends(self):
        hits = self.search(self.bedfile(first_bedlines(2)), all_hits=True)
        self.assertEqual(
            [(h["primer"], h["pos"], h["strand"]) for h in hits],
            [("1540b43d_1_LEFT_1", "50", "+"), ("1540b43d_1_RIGHT_1", "1125", "-")],
        )

    def test_products_within_a_pool(self):
        bed = self.bedfile(first_bedlines(4, pool=1))
        products = self.search(bed, max_size=3000)
        self.assertEqual(
            [
                (p["forward_primers"], p["reverse_primers"], p["distance"])
                for p in products
            ],
            [
                ("1540b43d_1_LEFT_1", "1540b43d_2_RIGHT_1", "2119"),
                ("1540b43d_2_LEFT_1", "1540b43d_1_RIGHT_1", "24"),
            ],
        )

    def test_product_size_limit(self):
        bed = self.bedfile(first_bedlines(4, pool=1))
        products = self.search(bed, max_size=1000)
        self.assertEqual([p["distance"] for p in products], ["24"])

    def test_product_size_defaults_to_twice_longest_amplicon(self):
        bed = self.bedfile(first_bedlines(4, pool=1))
        products = self.search(bed)
        self.assertEqual([p["distance"] for p in products], ["2119", "24"])

    def test_pools_kept_apart(self):
        self.assertEqual(self.search(self.bedfile(first_bedlines(4))), [])

    def test_off_target_without_reference(self):
        background = self.dir / "renamed.fasta.gz"
        seq = "".join(REFERENCE.read_text().splitlines()[1:])
        with gzip.open(background, "wt") as f:
            f.write(f">other\n{seq}\n")
        bed = self.bedfile(first_bedlines(2))
        hits = self.search(bed, background_paths=[background], all_hits=True)
        self.assertEqual({h["on_target"] for h in hits}, {"False"})
        self.assertEqual({h["contig"] for h in hits}, {"other"})
        products = self.search(bed, background_paths=[background])
        self.assertEqual(len(products), 1)


class TestMisprimingCli(unittest.TestCase):
    def test_writes_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = pathlib.Path(tmp) / "hits.tsv"
            result = CliRunner().invoke(
                app,
                [
                    "mispriming",
                    str(SCHEME / "primer.bed"),
                    "--background",
                    str(REFERENCE),
                    "--all-hits",
                    "--output",
                    str(output),
                ],
            )
            self.assertEqual(result.exit_code, 0, result.output)
            self.assertEqual(len(rows(output.read_text())), 58)

    def test_requires_background(self):
        result = CliRunner().invoke(app, ["mispriming", str(SCHEME / "primer.bed")])
        self.assertNotEqual(result.exit_code, 0)
