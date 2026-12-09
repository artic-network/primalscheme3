import pathlib
import re
import tempfile
import unittest

from primalscheme3.core.config import Config
from primalscheme3.core.msa import parse_msa
from primalscheme3.core.primer_visual import (
    MISMATCH_TSV_HEADER,
    PlotlyText,
    get_primers_from_msa,
    mismatch_heatmap_html,
    mismatch_tsv_rows,
    primer_dct_heatmap,
    primer_mismatches,
)
from primalscheme3.core.seq_functions import reverse_complement

REF = "ATGCGTACGTTAGCCTAGGATCCGATTACGCAGTCAGGCTTAACGGATCCATTGCAGTCA"
LEFT = (5, 25)
RIGHT = (35, 55)


def substitute(seq: str, positions: tuple[int, ...]) -> str:
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    return "".join(swap[b] if i in positions else b for i, b in enumerate(seq))


def write_inputs(directory: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    genomes = {
        "ref": REF,
        "two_mismatches": substitute(REF, (10, 20)),
        "gap_at_right": REF[: RIGHT[0]] + "-" * 10 + REF[RIGHT[0] + 10 :],
    }
    msa = directory / "msa.fasta"
    msa.write_text("".join(f">{name}\n{seq}\n" for name, seq in genomes.items()))
    bedfile = directory / "primer.bed"
    bedfile.write_text(
        f"ref\t{LEFT[0]}\t{LEFT[1]}\ttest_1_LEFT_1\t1\t+\t{REF[slice(*LEFT)]}\n"
        f"ref\t{RIGHT[0]}\t{RIGHT[1]}\ttest_1_RIGHT_1\t1\t-\t"
        f"{reverse_complement(REF[slice(*RIGHT)])}\n"
    )
    return msa, bedfile


class TestPrimerMismatches(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir="tests/core")
        self.addCleanup(self.tmp.cleanup)
        msa, self.bedfile = write_inputs(pathlib.Path(self.tmp.name))
        self.array, self.seqdict = parse_msa(msa)

    def mismatches(self):
        return primer_mismatches(self.array.copy(), self.seqdict, self.bedfile)

    def rows(self) -> dict[tuple[str, str], dict[str, str]]:
        columns = MISMATCH_TSV_HEADER.split("\t")
        parsed = {}
        for line in mismatch_tsv_rows(self.mismatches()).splitlines():
            row = dict(zip(columns, line.split("\t"), strict=True))
            parsed[(row["genome"], row["primer"])] = row
        return parsed

    def test_one_row_per_genome_and_primer_site(self):
        data = self.mismatches()
        self.assertEqual(data.genomes, ["ref", "two_mismatches", "gap_at_right"])
        self.assertEqual(data.primers, ["test_1_LEFT", "test_1_RIGHT"])
        self.assertEqual(len(self.rows()), 6)

    def test_exact_match(self):
        row = self.rows()[("ref", "test_1_LEFT")]
        self.assertEqual(row["chrom"], "ref")
        self.assertEqual(row["mismatches"], "0")
        self.assertEqual(row["best_primer"], "test_1_LEFT_1")
        self.assertEqual(row["primer_seq"], REF[slice(*LEFT)])
        self.assertEqual(row["genome_seq"], REF[slice(*LEFT)])

    def test_mismatches_are_counted(self):
        rows = self.rows()
        row = rows[("two_mismatches", "test_1_LEFT")]
        self.assertEqual(row["mismatches"], "2")
        self.assertEqual(row["genome_seq"], substitute(REF, (10, 20))[slice(*LEFT)])
        self.assertEqual(rows[("two_mismatches", "test_1_RIGHT")]["mismatches"], "0")

    def test_reverse_primer_is_in_primer_orientation(self):
        row = self.rows()[("ref", "test_1_RIGHT")]
        self.assertEqual(row["genome_seq"], reverse_complement(REF[slice(*RIGHT)]))

    def test_gap_has_no_mismatch_count(self):
        row = self.rows()[("gap_at_right", "test_1_RIGHT")]
        self.assertEqual(row["mismatches"], "")
        self.assertEqual(row["best_primer"], "")
        self.assertEqual(row["primer_seq"], "")
        self.assertIn("-", row["genome_seq"])

    def test_same_output_each_call(self):
        self.assertEqual(
            mismatch_tsv_rows(self.mismatches()), mismatch_tsv_rows(self.mismatches())
        )

    def test_heatmap_shows_the_same_values(self):
        html = mismatch_heatmap_html(self.mismatches(), offline_plots=False)
        z = re.search(r'"z":(\[\[.*?\]\])', html).group(1)
        self.assertEqual(z, "[[0,0],[2,0],[0,null]]")
        self.assertIn("Primer Mismatches: ref", html)

    def test_hemi_nested_cloud_selects_best_anchor(self):
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            d_path = pathlib.Path(d)
            alt_ref = substitute(REF, (10, 14, 18))
            hemi_left = (25, 45)
            # Second genome matches the shifted hemi-nested primer; third is gapped at primary and has 1 mismatch at hemi
            var_seq = (
                alt_ref[: hemi_left[0]]
                + REF[slice(*hemi_left)]
                + alt_ref[hemi_left[1] :]
            )
            gap_seq = substitute(REF[: LEFT[0]] + "-" * 20 + REF[LEFT[1] :], (35,))
            msa = d_path / "hemi.fasta"
            msa.write_text(f">ref\n{REF}\n>var\n{var_seq}\n>gapped\n{gap_seq}\n")
            bed = d_path / "primer.bed"
            bed.write_text(
                f"ref\t{LEFT[0]}\t{LEFT[1]}\tuuid1_1_LEFT_1\t1\t+\t{REF[slice(*LEFT)]}\n"
                f"ref\t{hemi_left[0]}\t{hemi_left[1]}\tuuid2_1_LEFT_2\t1\t+\t{REF[slice(*hemi_left)]}\n"
            )
            arr, sd = parse_msa(msa)
            data = primer_mismatches(arr, sd, bed)
            self.assertEqual(data.primers, ["uuid1_1_LEFT"])
            self.assertEqual(data.cells[0][0].mismatches, 0)
            self.assertEqual(data.cells[0][0].best_primer, "uuid1_1_LEFT_1")
            self.assertEqual(data.cells[1][0].mismatches, 0)
            self.assertEqual(data.cells[1][0].best_primer, "uuid2_1_LEFT_2")
            self.assertEqual(data.cells[2][0].mismatches, 1)
            self.assertEqual(data.cells[2][0].best_primer, "uuid2_1_LEFT_2")

    def test_plotly_text_empty_padding_and_iupac(self):
        self.assertEqual(
            PlotlyText("site_1_LEFT", "", "ACGT---ACGT").format_str(),
            "5': site_1_LEFT<br>5'<br>5'ACGT---ACGT",
        )
        self.assertEqual(
            PlotlyText("site_1_LEFT", "TTACGT", "ACGT").format_str(),
            "5'TTACGT: site_1_LEFT<br>5'  ||||<br>5'  ACGT",
        )
        self.assertEqual(
            PlotlyText("site_1_LEFT", "ACRT", "ACAT").format_str(),
            "5'ACRT: site_1_LEFT<br>5'||||<br>5'ACAT",
        )
        self.assertEqual(
            PlotlyText("site_1_LEFT", "ACNT", "ACAT").format_str(),
            "5'ACNT: site_1_LEFT<br>5'||.|<br>5'ACAT",
        )

    def test_get_primers_from_msa_treats_end_space_at_anchor_as_gap(self):
        import numpy as np

        f_arr = np.array([list("ACGTACGT    ")])
        self.assertEqual(get_primers_from_msa(f_arr, 10, True, 4), {0: None})

        r_arr = np.array([list("    ACGTACGT")])
        self.assertEqual(get_primers_from_msa(r_arr, 2, False, 4), {0: None})

        f_overhang = np.array([list("  ACGT")])
        self.assertEqual(get_primers_from_msa(f_overhang, 6, True, 6), {0: "  ACGT"})

    def test_primer_dct_heatmap_3p_aligns_shorter_primer(self):
        import json

        ref_seq = "AAACCCGGGTTTACGTACGTACGTACGT"
        # Short 20-bp primer matches 3' end [8:28]; genome2 has 'N' upstream at [0:8]
        # while a longer 25-bp alternate forces len_max=25.
        short_p = ref_seq[8:28]
        long_p = "CCCCCC" + short_p
        g2 = "NNNNNNNN" + short_p
        with tempfile.TemporaryDirectory(dir="tests/core") as d:
            td = pathlib.Path(d)
            msa = td / "msa.fasta"
            msa.write_text(f">ref\n{ref_seq}\n>g2\n{g2}\n")
            bed = td / "primer.bed"
            bed.write_text(
                f"ref\t8\t28\tuuid_1_LEFT_1\t1\t+\t{short_p}\n"
                f"ref\t2\t28\tuuid_1_LEFT_2\t1\t+\t{long_p}\n"
            )
            arr, sd = parse_msa(msa)
            html = primer_dct_heatmap(arr, sd, bed, Config(), offline_plots=False)
            start = html.index("[{", html.index("Plotly.newPlot"))
            traces, _ = json.JSONDecoder().raw_decode(html, start)
            self.assertEqual(traces[0]["z"], [[0.0], [0.0]])


if __name__ == "__main__":
    unittest.main()
