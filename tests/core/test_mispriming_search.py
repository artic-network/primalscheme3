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

    def test_gapped_msa_uses_ungapped_coords_and_reports_non_ref_contigs(self):
        seq = "".join(REFERENCE.read_text().splitlines()[1:])
        gapped_ref = f"----------{seq[:20]}-----{seq[20:]}"
        gapped_var = f"{'A' * 20}---{seq[:15]}--{seq[15:]}"
        msa = self.dir / "msa.fasta"
        msa.write_text(f">MN908947.3\n{gapped_ref}\n>variant_1\n{gapped_var}\n")
        bed = self.bedfile(first_bedlines(2))

        hits = self.search(bed, background_paths=[msa], all_hits=True)
        self.assertEqual(
            [
                (h["contig"], h["primer"], h["pos"], h["strand"], h["on_target"])
                for h in hits
            ],
            [
                ("MN908947.3", "1540b43d_1_LEFT_1", "50", "+", "True"),
                ("MN908947.3", "1540b43d_1_RIGHT_1", "1125", "-", "True"),
                ("variant_1", "1540b43d_1_LEFT_1", "70", "+", "False"),
                ("variant_1", "1540b43d_1_RIGHT_1", "1145", "-", "False"),
            ],
        )

        products = self.search(bed, background_paths=[msa])
        self.assertEqual(
            [(p["contig"], p["forward_pos"], p["reverse_pos"]) for p in products],
            [("variant_1", "70", "1145")],
        )

    def test_fuzzy_vs_exact_matching(self):
        seq = "".join(REFERENCE.read_text().splitlines()[1:1300])[:1300]
        # Flip 1 base inside 1540b43d_1_LEFT_1's 3' 19-mer (base 45 in [25, 51))
        flipped = {"A": "T", "T": "A", "C": "G", "G": "C"}[seq[45]]
        mutated = seq[:45] + flipped + seq[46:]
        bg = self.dir / "mutated.fasta"
        bg.write_text(f">mutated\n{mutated}\n")
        bed = self.bedfile(first_bedlines(2))

        self.assertEqual(len(self.search(bed, background_paths=[bg], fuzzy=True)), 1)
        exact_hits = self.search(bed, background_paths=[bg], fuzzy=False, all_hits=True)
        self.assertEqual([h["primer"] for h in exact_hits], ["1540b43d_1_RIGHT_1"])
        self.assertEqual(self.search(bed, background_paths=[bg], fuzzy=False), [])

    def test_shared_site_primers_and_strict_max_size(self):
        seq = "".join(REFERENCE.read_text().splitlines()[1:])
        bg = self.dir / "renamed.fasta"
        bg.write_text(f">other\n{seq}\n")
        lines = first_bedlines(2).splitlines()
        dup = lines[0].split("\t")
        dup[3] = "1540b43d_1_LEFT_2"
        bed = self.bedfile("\n".join([*lines, "\t".join(dup)]) + "\n")

        products = self.search(bed, background_paths=[bg])
        self.assertEqual(len(products), 1)
        self.assertEqual(
            products[0]["forward_primers"], "1540b43d_1_LEFT_1,1540b43d_1_LEFT_2"
        )
        dist = int(products[0]["distance"])
        self.assertEqual(self.search(bed, background_paths=[bg], max_size=dist), [])
        self.assertEqual(
            len(self.search(bed, background_paths=[bg], max_size=dist + 1)), 1
        )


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

    def test_stdout_default_and_options(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = pathlib.Path(tmp)
            bed = tmp_dir / "four.bed"
            bed.write_text(first_bedlines(4, pool=1))
            other = tmp_dir / "other.fasta"
            seq = "".join(REFERENCE.read_text().splitlines()[1:])
            other.write_text(f">alt\n{seq}\n")
            result = CliRunner().invoke(
                app,
                [
                    "mispriming",
                    str(bed),
                    "--background",
                    str(REFERENCE),
                    "--background",
                    str(other),
                    "--no-fuzzy",
                    "--kmer-size",
                    "19",
                    "--product-size",
                    "3000",
                ],
            )
            self.assertEqual(result.exit_code, 0, result.output)
            found = rows(result.output)
            # 2 cross-amplicon products on REFERENCE + 4 products on alt (2 cross + 2 intended)
            self.assertEqual(len(found), 6)

    def test_requires_background(self):
        result = CliRunner().invoke(app, ["mispriming", str(SCHEME / "primer.bed")])
        self.assertNotEqual(result.exit_code, 0)
