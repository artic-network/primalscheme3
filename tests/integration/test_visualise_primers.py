import json
import pathlib
import tempfile
import unittest

import dnaio
import numpy as np

from primalscheme3.core.config import Config, MappingType
from primalscheme3.core.msa import parse_msa
from primalscheme3.core.primer_visual import (
    bedfile_plot_html,
    primer_dct_heatmap,
    primer_mismatch_heatmap,
)
from primalscheme3.core.seq_functions import reverse_complement


class TestPrimerVisualisation(unittest.TestCase):
    def test_primer_mismatch_heatmap_consensus(self):
        # Read in a bedfile
        bedfile = pathlib.Path("tests/test_data/test_scheme/primer.bed")
        msa = pathlib.Path("tests/test_data/test_scheme/reference.fasta")

        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-test-mismatches"
        ) as tempdir:
            tempdir_path = pathlib.Path(tempdir)

            array, seqdict = parse_msa(msa)

            out_path = tempdir_path / "heatmap.html"

            with open(out_path, "w") as outfile:
                outfile.write(
                    primer_mismatch_heatmap(
                        array=array,
                        seqdict=seqdict,
                        bedfile=bedfile,
                        offline_plots=False,
                        include_seqs=True,
                        mapping=MappingType.CONSENSUS,
                    )
                )

            # Check file is written and not empty
            self.assertTrue(out_path.is_file())
            self.assertTrue(out_path.stat().st_size > 0)

    def test_primer_mismatch_heatmap_first(self):
        # Read in a bedfile
        bedfile = pathlib.Path("tests/test_data/test_scheme/primer.bed")
        msa = pathlib.Path("tests/test_data/test_scheme/reference.fasta")

        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-test-mismatches"
        ) as tempdir:
            tempdir_path = pathlib.Path(tempdir)

            array, seqdict = parse_msa(msa)

            out_path = tempdir_path / "heatmap.html"

            with open(out_path, "w") as outfile:
                outfile.write(
                    primer_mismatch_heatmap(
                        array=array,
                        seqdict=seqdict,
                        bedfile=bedfile,
                        offline_plots=False,
                        include_seqs=True,
                        mapping=MappingType.FIRST,
                    )
                )

            # Check file is written and not empty
            self.assertTrue(out_path.is_file())
            self.assertTrue(out_path.stat().st_size > 0)

    def test_bedfile_plot_html(self):
        # Read in a bedfile
        bedfile = pathlib.Path("tests/test_data/test_scheme/primer.bed")
        msa = pathlib.Path("tests/test_data/test_scheme/reference.fasta")

        with dnaio.open(msa) as file:
            for record in file:
                ref_id = record.id
                ref_sequence = record.sequence

        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-test-plot"
        ) as tempdir:
            tempdir_path = pathlib.Path(tempdir)

            out_path = tempdir_path / "heatmap.html"

            with open(out_path, "w") as outfile:
                outfile.write(
                    bedfile_plot_html(
                        bedfile=bedfile,
                        ref_name=ref_id,  # type: ignore
                        ref_seq=ref_sequence,  # type: ignore
                    )
                )

            # Check file is written and not empty
            self.assertTrue(out_path.is_file())
            self.assertTrue(out_path.stat().st_size > 0)


def _extract_heatmap_trace(html: str) -> dict:
    start = html.index("[{", html.index("Plotly.newPlot"))
    traces, _ = json.JSONDecoder().raw_decode(html, start)
    return traces[0]


def _mutate_every(seq: str, start: int, end: int, step: int = 4) -> str:
    flip = {"A": "C", "C": "A", "G": "T", "T": "G"}
    chars = list(seq)
    for idx in range(start + 1, end, step):
        chars[idx] = flip[chars[idx]]
    return "".join(chars)


class TestHemiNestedAndMixedUuidHeatmaps(unittest.TestCase):
    REF_FASTA = pathlib.Path("tests/test_data/test_scheme/reference.fasta")
    CHROM = "MN908947.3"

    @classmethod
    def setUpClass(cls):
        with dnaio.open(cls.REF_FASTA) as reader:
            cls.ref_base = next(iter(reader)).sequence[:120]

    def _run_heatmap(self, seqs: dict[str, str], bed_lines: list[str], fn, **kwargs):
        with tempfile.TemporaryDirectory(
            dir="tests/integration", suffix="-test-hemi"
        ) as tempdir:
            td = pathlib.Path(tempdir)
            msa = td / "msa.fasta"
            msa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
            bed = td / "primer.bed"
            bed.write_text("# artic-bed-version v3.0\n" + "\n".join(bed_lines) + "\n")
            array, seqdict = parse_msa(msa)
            html = fn(
                array=array,
                seqdict=seqdict,
                bedfile=bed,
                include_seqs=True,
                offline_plots=False,
                mapping=MappingType.FIRST,
                **kwargs,
            )
        return _extract_heatmap_trace(html)

    def _hemi_nested_right_inputs(self):
        ref = self.ref_base
        alt_slice = _mutate_every(ref, 10, 35)[10:35]
        mut_at_orig = _mutate_every(ref, 50, 75)
        mut_at_orig = mut_at_orig[:10] + alt_slice + mut_at_orig[35:]
        gapped_at_orig = ref[:10] + alt_slice + ref[35:50] + "-" * 25 + ref[75:]
        seqs = {
            self.CHROM: ref,
            "mut_at_orig": mut_at_orig,
            "gapped_at_orig": gapped_at_orig,
        }
        orig_seq = reverse_complement(ref[50:75])
        hemi_seq = reverse_complement(alt_slice)
        lines = [
            f"{self.CHROM}\t50\t75\tfe54f8cd_5_RIGHT_5\t1\t-\t{orig_seq}",
            f"{self.CHROM}\t10\t35\ta05f6d11_5_RIGHT_6\t1\t-\t{hemi_seq}",
        ]
        return seqs, lines

    def test_hemi_nested_right_primers_mismatch_heatmap(self):
        seqs, lines = self._hemi_nested_right_inputs()
        for ordered_lines in (lines, list(reversed(lines))):
            with self.subTest(reversed_order=ordered_lines != lines):
                trace = self._run_heatmap(seqs, ordered_lines, primer_mismatch_heatmap)
                self.assertEqual(
                    trace["x"],
                    ["fe54f8cd_5_RIGHT"]
                    if ordered_lines == lines
                    else ["a05f6d11_5_RIGHT"],
                )
                self.assertEqual(trace["z"], [[0.0], [0.0], [0.0]])
                self.assertIn("fe54f8cd_5_RIGHT_5", trace["text"][0][0])
                self.assertIn("a05f6d11_5_RIGHT_6", trace["text"][1][0])
                self.assertIn("a05f6d11_5_RIGHT_6", trace["text"][2][0])

    def test_hemi_nested_left_primers_mismatch_heatmap(self):
        ref = self.ref_base
        alt_slice = _mutate_every(ref, 10, 35)[10:35]
        mut_at_orig = _mutate_every(ref, 50, 75)
        mut_at_orig = mut_at_orig[:10] + alt_slice + mut_at_orig[35:]
        gapped_at_orig = ref[:10] + alt_slice + ref[35:50] + "-" * 25 + ref[75:]
        seqs = {
            self.CHROM: ref,
            "mut_at_orig": mut_at_orig,
            "gapped_at_orig": gapped_at_orig,
        }
        lines = [
            f"{self.CHROM}\t50\t75\tfe54f8cd_5_LEFT_1\t1\t+\t{ref[50:75]}",
            f"{self.CHROM}\t10\t35\ta05f6d11_5_LEFT_2\t1\t+\t{alt_slice}",
        ]
        trace = self._run_heatmap(seqs, lines, primer_mismatch_heatmap)
        self.assertEqual(trace["x"], ["fe54f8cd_5_LEFT"])
        self.assertEqual(trace["z"], [[0.0], [0.0], [0.0]])
        self.assertIn("fe54f8cd_5_LEFT_1", trace["text"][0][0])
        self.assertIn("a05f6d11_5_LEFT_2", trace["text"][1][0])
        self.assertIn("a05f6d11_5_LEFT_2", trace["text"][2][0])

    def test_hemi_nested_right_primers_dct_heatmap(self):
        seqs, lines = self._hemi_nested_right_inputs()
        trace = self._run_heatmap(seqs, lines, primer_dct_heatmap, config=Config())
        self.assertEqual(trace["x"], ["fe54f8cd_5_RIGHT"])
        scores = [row[0] for row in trace["z"]]
        self.assertTrue(all(s is not None and not np.isnan(s) for s in scores), scores)
        for s in scores:
            self.assertAlmostEqual(s, 0.0, places=3)
        self.assertIn("fe54f8cd_5_RIGHT_5", trace["text"][0][0])
        self.assertIn("a05f6d11_5_RIGHT_6", trace["text"][1][0])
        self.assertIn("a05f6d11_5_RIGHT_6", trace["text"][2][0])
