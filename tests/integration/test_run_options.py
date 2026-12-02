import hashlib
import json
import pathlib
import tempfile
import unittest

from primalscheme3.core.config import Config, MappingType
from primalscheme3.core.errors import UsageError
from primalscheme3.core.msa import parse_msa
from primalscheme3.core.primer_visual import primer_dct_heatmap
from primalscheme3.core.progress_tracker import ProgressManager
from primalscheme3.panel.panel_main import PanelRunModes, panelcreate
from primalscheme3.replace.replace import ReplaceRunModes, replace
from primalscheme3.scheme.scheme_main import schemecreate

MSA = pathlib.Path("tests/core/test_mismatch.fasta").absolute()
SCHEME_DIR = pathlib.Path("tests/test_data/test_scheme").absolute()


def amplicons(out: pathlib.Path) -> list[list[str]]:
    """The amplicon.bed rows: chrom, start, end, name, pool"""
    return [
        line.split("\t")
        for line in (out / "amplicon.bed").read_text().splitlines()
        if line and not line.startswith("#")
    ]


def renamed_copy(src: pathlib.Path, dest: pathlib.Path, prefix: str) -> pathlib.Path:
    """The MSA with each sequence id prefixed, so it reads as another MSA"""
    dest.write_text(src.read_text().replace(">", f">{prefix}"))
    return dest


def run_panel(out: pathlib.Path, config: Config, **kwargs) -> dict:
    panelcreate(
        output_dir=out,
        config=config,
        pm=ProgressManager(),
        force=True,
        offline_plots=False,
        **{"msa": [MSA], "mode": PanelRunModes.ENTROPY, **kwargs},
    )
    return json.loads((out / "config.json").read_text())


class TestSchemeAnnealing(unittest.TestCase):
    def test_use_annealing(self):
        config = Config(use_matchdb=False, use_annealing=True)
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            schemecreate(
                msa=[MSA],
                output_dir=out,
                pm=ProgressManager(),
                config=config,
                force=True,
                offline_plots=False,
            )
            written = json.loads((out / "config.json").read_text())
            self.assertIsNotNone(written["primer_annealing_prop"])
            self.assertTrue(amplicons(out))


class TestPanelOptions(unittest.TestCase):
    def config(self, **kwargs) -> Config:
        return Config(amplicon_size=200, **kwargs)

    def test_mispriming_check(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            written = run_panel(out, self.config(use_matchdb=True))
            self.assertTrue(amplicons(out))
            self.assertGreater(written["pair_checks"]["OK"], 0)

    def test_max_amplicons(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            run_panel(out, self.config(use_matchdb=False), max_amplicons=2)
            self.assertEqual(len(amplicons(out)), 2)
            cfg = json.loads((out / "config.json").read_text())
            self.assertIsNone(cfg["region_bedfile"])
            self.assertIsNone(cfg["input_bedfile"])

    def test_max_amplicons_msa(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            copy = renamed_copy(MSA, d / "copy.fasta", "copy_")
            out = d / "out"
            run_panel(
                out,
                self.config(use_matchdb=False),
                msa=[MSA, copy],
                max_amplicons_msa=1,
            )
            per_chrom = {}
            for chrom, *_ in amplicons(out):
                per_chrom[chrom] = per_chrom.get(chrom, 0) + 1
            self.assertEqual(per_chrom, {"sequence1": 1, "copy_sequence1": 1})

    def test_max_amplicons_region_group(self):
        groups = {"a": [(100, 110), (300, 310)], "b": [(600, 610), (800, 810)]}
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            regions = d / "regions.bed"
            regions.write_text(
                "".join(
                    f"sequence1\t{start}\t{end}\t{group}{i}\t10\t{group}\n"
                    for group, sites in groups.items()
                    for i, (start, end) in enumerate(sites)
                )
            )
            for limit, expected_max in ((None, 4), (1, 2)):
                with self.subTest(limit=limit):
                    out = d / f"out_{limit}"
                    run_panel(
                        out,
                        self.config(use_matchdb=False),
                        mode=PanelRunModes.REGION_ONLY,
                        region_bedfile=regions,
                        max_amplicons_region_group=limit,
                    )
                    n = len(amplicons(out))
                    self.assertGreater(n, 0)
                    bedlines = [
                        line.split("\t")
                        for line in (out / "primer.bed").read_text().splitlines()
                        if not line.startswith("#")
                    ]
                    self.assertTrue(
                        all(
                            any(attr.startswith("cr=") for attr in bl[7].split(";"))
                            for bl in bedlines
                        )
                    )
                    self.assertLessEqual(n, expected_max)
                    if limit is None:
                        unlimited = n
            self.assertGreater(unlimited, 2)


class TestReplaceModes(unittest.TestCase):
    def config(self, amplicon_size_max: int = 1200) -> Config:
        config = Config(**json.loads((SCHEME_DIR / "config.json").read_text()))
        config.amplicon_size_max = amplicon_size_max
        return config

    def run_replace(
        self,
        out: pathlib.Path,
        primername: str,
        amplicon_size_max: int = 1200,
        **kwargs,
    ):
        replace(
            config=self.config(amplicon_size_max),
            primerbed=SCHEME_DIR / "primer.bed",
            primername=primername,
            msapath=SCHEME_DIR / "work" / "reference.fasta",
            pm=None,
            output=out,
            force=True,
            **kwargs,
        )

    def test_config_changes_logged_to_file(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            replace(
                config=self.config(),
                primerbed=SCHEME_DIR / "primer.bed",
                primername="1540b43d_11_RIGHT_1",
                msapath=SCHEME_DIR / "work" / "reference.fasta",
                pm=None,
                output=out,
                force=True,
                mode=ReplaceRunModes.ListAll,
                file_config=json.loads((SCHEME_DIR / "config.json").read_text()),
            )
            log = (out / "work" / "file.log").read_text()
            self.assertIn("Config param updated: amplicon_size_max: 1100 -> 1200", log)

    def test_listall(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            self.run_replace(out, "1540b43d_11_RIGHT_1", mode=ReplaceRunModes.ListAll)
            options = [
                line
                for line in (out / "primer.bed").read_text().splitlines()
                if line.startswith("# PrimerPair Option:")
            ]
            self.assertGreater(len(options), 1)
            self.assertFalse((out / "reference.fasta").exists())
            self.assertTrue((out / "work" / "reference.fasta").is_file())
            cfg_text = (out / "config.json").read_text()
            self.assertIn("\n", cfg_text.strip())
            cfg = json.loads(cfg_text)
            self.assertIn("0", cfg["msa_data"])
            self.assertEqual(
                cfg["primer.bed.md5"],
                hashlib.md5((out / "primer.bed").read_bytes()).hexdigest(),
            )
            self.assertIn("\n", (out / "work" / "report.json").read_text().strip())

    def test_offline_plots_toggle(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out_online = pathlib.Path(d) / "online"
            out_offline = pathlib.Path(d) / "offline"
            self.run_replace(
                out_online,
                "1540b43d_11_RIGHT_1",
                mode=ReplaceRunModes.AddBest,
                offline_plots=False,
            )
            self.run_replace(
                out_offline,
                "1540b43d_11_RIGHT_1",
                mode=ReplaceRunModes.AddBest,
                offline_plots=True,
            )
            self.assertLess((out_online / "primer.html").stat().st_size, 1_000_000)
            self.assertGreater((out_offline / "primer.html").stat().st_size, 1_000_000)

    def test_no_mask_old_sites(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                mode=ReplaceRunModes.AddBest,
                mask_old_sites=False,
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
                "work/primer_mismatches.tsv",
                "work/primer_thermo.html",
                "work/report.json",
            ):
                self.assertTrue((out / name).stat().st_size > 0, name)
            cfg = json.loads((out / "config.json").read_text())
            for name in ("primer.bed", "amplicon.bed", "reference.fasta"):
                self.assertEqual(
                    cfg[f"{name}.md5"],
                    hashlib.md5((out / name).read_bytes()).hexdigest(),
                    name,
                )
            qc = json.loads((out / "work" / "qc.json").read_text())
            self.assertGreater(qc["reference"]["coverage"], 95)

    def test_mask_old_sites_excludes_old_reverse_starts(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                mode=ReplaceRunModes.ListAll,
                mask_old_sites=True,
            )
            rows = [
                line.split("\t")
                for line in (out / "primer.bed").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            left_ends = [int(cols[2]) for cols in rows if cols[5] == "+"]
            right_starts = [int(cols[1]) for cols in rows if cols[5] == "-"]
            self.assertGreater(len(left_ends), 0)
            self.assertGreater(len(right_starts), 0)
            # 1540b43d_11_LEFT_1 is [10558, 10579), RIGHT_1 is [11658, 11686)
            self.assertEqual(set(left_ends) & set(range(10558, 10579)), set())
            self.assertEqual(set(right_starts) & set(range(11658, 11686)), set())

    def test_replace_near_3p_end_does_not_keyerror(self):
        cfg = self.config()
        cfg.amplicon_size_max = 1200
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d)
            replace(
                config=cfg,
                primerbed=SCHEME_DIR / "primer.bed",
                primername="1540b43d_29_RIGHT_1",
                msapath=SCHEME_DIR / "work" / "reference.fasta",
                pm=None,
                output=out,
                force=True,
                mode=ReplaceRunModes.ListAll,
            )
            self.assertTrue((out / "primer.bed").is_file())

    def test_replace_uses_matchdb_and_records_pair_checks(self):
        ref_seq = "".join(
            (SCHEME_DIR / "work" / "reference.fasta").read_text().splitlines()[1:]
        )
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            bg = d / "bg.fasta"
            bg.write_text(f">decoy\n{ref_seq[10500:11620]}\n")
            out = d / "out"
            cfg = self.config()
            cfg.amplicon_size_max = 1200
            cfg.background_genomes = [str(bg)]
            replace(
                config=cfg,
                primerbed=SCHEME_DIR / "primer.bed",
                primername="1540b43d_11_RIGHT_1",
                msapath=SCHEME_DIR / "work" / "reference.fasta",
                pm=None,
                output=out,
                force=True,
                mode=ReplaceRunModes.ListAll,
            )
            written = json.loads((out / "config.json").read_text())
            self.assertIn("pair_checks", written)
            self.assertGreater(written["pair_checks"]["OK"], 0)
            self.assertGreater(written["pair_checks"]["MISPRIMING"], 0)
            self.assertEqual(
                set(written.get("background_data", {}).keys()),
                {str(bg)},
            )

    def test_replace_warns_and_ignores_background_when_matchdb_off(self):
        ref_seq = "".join(
            (SCHEME_DIR / "work" / "reference.fasta").read_text().splitlines()[1:]
        )
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            bg = d / "bg.fasta"
            bg.write_text(f">decoy\n{ref_seq[10500:11620]}\n")
            out = d / "out"
            cfg = self.config()
            cfg.amplicon_size_max = 1200
            cfg.use_matchdb = False
            cfg.background_genomes = [str(bg)]
            replace(
                config=cfg,
                primerbed=SCHEME_DIR / "primer.bed",
                primername="1540b43d_11_RIGHT_1",
                msapath=SCHEME_DIR / "work" / "reference.fasta",
                pm=None,
                output=out,
                force=True,
                mode=ReplaceRunModes.ListAll,
            )
            written = json.loads((out / "config.json").read_text())
            self.assertEqual(written["pair_checks"]["MISPRIMING"], 0)
            self.assertIn(
                "Background genomes are ignored",
                (out / "work" / "file.log").read_text(),
            )

    def test_chrom_mismatch_is_a_usage_error(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            bed = d / "primer.bed"
            bed.write_text(
                (SCHEME_DIR / "primer.bed")
                .read_text()
                .replace("MN908947.3", "other_chrom")
            )
            with self.assertRaises(UsageError):
                replace(
                    config=self.config(),
                    primerbed=bed,
                    primername="1540b43d_11_RIGHT_1",
                    msapath=SCHEME_DIR / "work" / "reference.fasta",
                    pm=None,
                    output=d / "out",
                    force=True,
                    mode=ReplaceRunModes.AddBest,
                )

    def test_region_bedfile_coverage_kept(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            region_bed = d / "regions.bed"
            region_bed.write_text("MN908947.3\t10700\t11500\tregion\t1\n")
            out = d / "out"
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                mode=ReplaceRunModes.AddBest,
                region_bedfile=region_bed,
            )
            new_amp = [
                line.split("\t")
                for line in (out / "primer.bed").read_text().splitlines()
                if "_11_" in line
            ]
            self.assertTrue(new_amp)
            self.assertTrue(
                all(int(bl[2]) <= 10700 for bl in new_amp if "LEFT" in bl[3])
            )
            self.assertTrue(
                all(int(bl[1]) >= 11500 for bl in new_amp if "RIGHT" in bl[3])
            )
            self.assertTrue(all("cr=region" in bl[7].split(";") for bl in new_amp))
            pair_checks = json.loads((out / "config.json").read_text())["pair_checks"]
            self.assertGreater(pair_checks["NO_REGION_COVERAGE"], 0)
            self.assertGreater(pair_checks["OK"], 0)
            far_amp = [
                line.split("\t")
                for line in (out / "primer.bed").read_text().splitlines()
                if "_1_" in line
            ]
            self.assertTrue(far_amp)
            self.assertTrue(all("cr=" not in "\t".join(bl) for bl in far_amp))

    def test_region_bedfile_uncoverable(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            d = pathlib.Path(d)
            region_bed = d / "regions.bed"
            region_bed.write_text("MN908947.3\t10614\t11590\tregion\t1\n")
            out = d / "out"
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                amplicon_size_max=900,
                mode=ReplaceRunModes.AddBest,
                region_bedfile=region_bed,
                enforce_overlaps=False,
            )
            self.assertFalse((out / "primer.bed").exists())

    def test_enforced_overlaps_too_small(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d) / "out"
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                amplicon_size_max=900,
                mode=ReplaceRunModes.AddBest,
            )
            self.assertFalse((out / "primer.bed").exists())

    def test_no_enforce_overlaps(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d) / "out"
            self.run_replace(
                out,
                "1540b43d_11_RIGHT_1",
                amplicon_size_max=900,
                mode=ReplaceRunModes.AddBest,
                enforce_overlaps=False,
            )
            self.assertIn("_11_", (out / "primer.bed").read_text())
            self.assertTrue((out / "reference.fasta").exists())
            pair_checks = json.loads((out / "config.json").read_text())["pair_checks"]
            self.assertNotIn("NO_NEIGHBOUR_OVERLAP", pair_checks)
            self.assertIn("MISPRIMING", pair_checks)

    def test_no_left_neighbour(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d) / "out"
            self.run_replace(out, "1540b43d_1_LEFT_1", mode=ReplaceRunModes.AddBest)
            lines = [
                line.split("\t")
                for line in (out / "primer.bed").read_text().splitlines()
                if "_1_" in line
            ]
            new_right_start = min(int(bl[1]) for bl in lines if "RIGHT" in bl[3])
            self.assertGreater(new_right_start, 1102)


class TestVisualisePrimerDct(unittest.TestCase):
    def test_heatmap(self):
        array, seqdict = parse_msa(SCHEME_DIR / "reference.fasta")
        for include_seqs in (True, False):
            with self.subTest(include_seqs=include_seqs):
                html = primer_dct_heatmap(
                    array=array,
                    seqdict=seqdict,
                    bedfile=SCHEME_DIR / "primer.bed",
                    config=Config(),
                    include_seqs=include_seqs,
                    offline_plots=False,
                    mapping=MappingType.FIRST,
                )
                self.assertIn("plotly", html.lower())


if __name__ == "__main__":
    unittest.main()
