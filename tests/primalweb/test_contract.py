"""
The contract primalweb relies on when it imports primalscheme3 as a library.

primalweb (jobs/tasks.py, jobs/celery_progress.py) builds a Config from its
form, subclasses ProgressManager to relay progress through Celery, calls
schemecreate into a new directory, and reads plot.html, primer.html and
work/qc.json. Its frontend matches the progress chrom and process strings.
A failure here means a change would break the deployed site.
"""

import inspect
import json
import pathlib
import tempfile
import threading
import unittest

from primalscheme3.core.config import Config
from primalscheme3.core.errors import UsageError
from primalscheme3.core.progress_tracker import (
    PROCESS_DIGEST,
    PROCESS_DOWNSAMPLE_FORWARD,
    PROCESS_DOWNSAMPLE_REVERSE,
    ProgressManager,
)
from primalscheme3.panel.panel_main import PanelRunModes, panelcreate
from primalscheme3.repair.repair import repair
from primalscheme3.replace.replace import ReplaceRunModes, replace
from primalscheme3.scheme.scheme_main import schemecreate

MSA = pathlib.Path("tests/core/test_mismatch.fasta").absolute()
REGION_BED = pathlib.Path("tests/core/test_mismatch.fasta.bed").absolute()
SCHEME_DIR = pathlib.Path("tests/test_data/test_scheme").absolute()
INVALID_MSA = pathlib.Path("tests/test_data/test_msa/test_msa_diff_length.fasta")

FILE_CREATION = "file creation"
GENERATING_PRIMERPAIRS = "Generating primer pairs"
CREATING_SCHEME = "Creating Scheme"

WEB_OUTPUTS = (
    "plot.html",
    "primer.html",
    "primer.bed",
    "amplicon.bed",
    "reference.fasta",
    "config.json",
    "work/file.log",
    "work/qc.json",
    "work/report.json",
    "work/primer_mismatches.tsv",
)


class WebProgressTracker(ProgressManager):
    """primalweb's CeleryProgressTracker, with a list in place of the task"""

    def __init__(self, sink: list[str]):
        self.sink = sink

    def signal(self):
        self.sink.append(
            json.dumps(
                {
                    "chrom": self.chrom(),
                    "n": self.n(),
                    "total": self.total(),
                    "process": self.process(),
                    "count": self.count(),
                }
            )
        )


def web_config(output: pathlib.Path, **kwargs) -> Config:
    """The Config primalweb builds from its job form"""
    return Config(
        **{
            "amplicon_size": 400,
            "high_gc": False,
            "n_pools": 2,
            "backtrack": False,
            "output": output,
            "min_base_freq": 0.01,
            **kwargs,
        }
    )


def run_web_scheme(msa: pathlib.Path, output: pathlib.Path, sink: list[str]):
    """schemecreate as primalweb's run_job task calls it"""
    return schemecreate(
        msa=[msa],
        output_dir=output,
        pm=WebProgressTracker(sink),
        config=web_config(output),
        offline_plots=False,
    )


def renamed_copy(dest: pathlib.Path, prefix: str) -> pathlib.Path:
    dest.write_text(MSA.read_text().replace(">", f">{prefix}"))
    return dest


def run_into(results: dict, key: str, msa: pathlib.Path, output: pathlib.Path):
    try:
        results[key] = run_web_scheme(msa, output, [])
    except BaseException as exc:
        results[key] = exc


class TestImports(unittest.TestCase):
    def test_schemecreate_signature(self):
        params = inspect.signature(schemecreate).parameters
        for name in ("msa", "output_dir", "config", "pm"):
            self.assertIn(name, params)
        self.assertEqual(params["force"].default, False)
        self.assertIsNone(params["input_bedfile"].default)
        self.assertEqual(params["offline_plots"].default, True)

    def test_panelcreate_signature(self):
        params = inspect.signature(panelcreate).parameters
        for name in (
            "msa",
            "output_dir",
            "config",
            "pm",
            "force",
            "input_bedfile",
            "region_bedfile",
            "mode",
            "max_amplicons",
            "max_amplicons_msa",
            "max_amplicons_region_group",
            "offline_plots",
        ):
            self.assertIn(name, params)

    def test_progress_manager_accessors(self):
        for name in ("signal", "n", "total", "process", "chrom", "count"):
            self.assertTrue(callable(getattr(ProgressManager, name)), name)


class TestConfigKwargs(unittest.TestCase):
    def test_form_options_are_all_used(self):
        config = web_config(pathlib.Path("out"), amplicon_size=600, backtrack=True)
        self.assertEqual(config.ignored_kwargs(), [])
        self.assertEqual(config.amplicon_size, 600)
        self.assertEqual(config.amplicon_size_min, 540)
        self.assertEqual(config.amplicon_size_max, 660)
        self.assertTrue(config.backtrack)
        self.assertEqual(config.n_pools, 2)
        self.assertEqual(config.min_base_freq, 0.01)

    def test_primalweb_3_4_call_still_constructs(self):
        config = web_config(pathlib.Path("out"), target_overlap=40, in_memory_db=True)
        self.assertEqual(config.ignored_kwargs(), ["target_overlap", "in_memory_db"])

    def test_candidate_options_exist(self):
        config = Config(
            ignore_n=True,
            circular=True,
            mapping="consensus",
            min_overlap=20,
            downsample=True,
            primer_gc_max=58,
            primer_size_min=18,
            primer_annealing_prop=25.0,
        )
        self.assertEqual(config.ignored_kwargs(), [])
        self.assertEqual(config.primer_gc_max, 58)
        self.assertEqual(config.primer_size_min, 18)
        self.assertEqual(config.primer_annealing_prop, 25.0)
        self.assertIn("amplicon_size", Config.model_json_schema()["properties"])


class TestSchemeRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = pathlib.Path(cls.tmp.name) / "output"
        cls.sink = []
        cls.report = run_web_scheme(MSA, cls.out, cls.sink)
        cls.states = [json.loads(state) for state in cls.sink]

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_progress_chroms(self):
        chroms = {state["chrom"] for state in self.states}
        self.assertEqual(chroms, {MSA.stem, FILE_CREATION})

    def test_progress_processes(self):
        processes = {state["process"] for state in self.states}
        self.assertIn(PROCESS_DIGEST, processes)
        self.assertIn(GENERATING_PRIMERPAIRS, processes)
        self.assertIn(CREATING_SCHEME, processes)

    def test_progress_ends_on_file_creation(self):
        last = self.states[-1]
        self.assertEqual(last["chrom"], FILE_CREATION)
        self.assertEqual(last["n"], last["total"])

    def test_scheme_count_is_coverage_percent(self):
        counts = [s["count"] for s in self.states if s["process"] == CREATING_SCHEME]
        self.assertTrue(counts)
        for count in counts:
            self.assertGreaterEqual(count, 0)
            self.assertLessEqual(count, 100)
        qc = json.loads((self.out / "work" / "qc.json").read_text())
        self.assertAlmostEqual(counts[-1], qc[MSA.stem]["coverage"], places=1)

    def test_primerpair_count_is_an_int(self):
        counts = [
            s["count"] for s in self.states if s["process"] == GENERATING_PRIMERPAIRS
        ]
        self.assertTrue(counts)
        self.assertTrue(all(isinstance(count, int) for count in counts))

    def test_progress_is_bounded(self):
        for state in self.states:
            if state["total"] is not None:
                self.assertLessEqual(state["n"], state["total"], state)

    def test_outputs(self):
        for name in WEB_OUTPUTS:
            self.assertGreater((self.out / name).stat().st_size, 0, name)

    def test_qc_json(self):
        qc = json.loads((self.out / "work" / "qc.json").read_text())
        self.assertEqual(set(qc), {MSA.stem})
        self.assertEqual(set(qc[MSA.stem]), {"coverage", "n_amplicons", "n_gaps"})

    def test_online_plots_do_not_embed_plotly(self):
        for name in ("plot.html", "primer.html"):
            self.assertLess((self.out / name).stat().st_size, 1_000_000, name)

    def test_report(self):
        written = json.loads((self.out / "work" / "report.json").read_text())
        self.assertEqual(written, json.loads(json.dumps(self.report.to_dict())))
        self.assertEqual(written["status"], "success")
        self.assertEqual(written["mode"], "scheme")
        self.assertIsNone(written["error"])
        self.assertIn("OK", written["pair_checks"])

        msa = written["msas"][MSA.stem]
        qc = json.loads((self.out / "work" / "qc.json").read_text())[MSA.stem]
        for key in ("coverage", "n_amplicons", "n_gaps"):
            self.assertEqual(msa[key], qc[key])
        self.assertEqual(len(msa["gaps"]), msa["n_gaps"])
        self.assertGreater(msa["n_primerpairs"], 0)
        self.assertGreater(msa["n_primers"], 0)
        self.assertTrue(msa["walk"])
        bed_pools = [
            line.split("\t")[4]
            for line in (self.out / "primer.bed").read_text().splitlines()
            if line and not line.startswith("#")
        ]
        self.assertEqual(written["primer_counts"]["total"], len(bed_pools))
        self.assertEqual(msa["n_primers"], len(bed_pools))
        for pool, count in written["primer_counts"]["per_pool"].items():
            self.assertEqual(count, bed_pools.count(pool))

        digest = msa["digest"]
        self.assertEqual(digest["n_usable"] + digest["n_rejected"], digest["n_sites"])
        for row in digest["checks"]:
            self.assertEqual(set(row), {"check", "section", "fails_at", "only_failure"})


class TestDownsampleProgress(unittest.TestCase):
    def test_downsample_emits_digest_and_downsample_progress(self):
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "output"
            sink = []
            schemecreate(
                msa=[MSA],
                output_dir=out,
                pm=WebProgressTracker(sink),
                config=web_config(out, downsample=True, ncores=1),
                offline_plots=False,
            )
            states = [json.loads(state) for state in sink]

        self.assertEqual(
            {state["chrom"] for state in states}, {MSA.stem, FILE_CREATION}
        )
        processes = {state["process"] for state in states}
        for expected in (
            PROCESS_DIGEST,
            PROCESS_DOWNSAMPLE_FORWARD,
            PROCESS_DOWNSAMPLE_REVERSE,
            GENERATING_PRIMERPAIRS,
            CREATING_SCHEME,
        ):
            self.assertIn(expected, processes)

        for state in states:
            if state["total"] is not None:
                self.assertLessEqual(state["n"], state["total"], state)

        for proc in (PROCESS_DOWNSAMPLE_FORWARD, PROCESS_DOWNSAMPLE_REVERSE):
            proc_states = [s for s in states if s["process"] == proc]
            self.assertTrue(proc_states, proc)
            self.assertGreater(proc_states[-1]["total"], 0, proc)
            self.assertEqual(proc_states[-1]["n"], proc_states[-1]["total"], proc)


class TestProgressManagerSubclass(unittest.TestCase):
    def test_signal_before_any_sub_progress(self):
        sink = []
        WebProgressTracker(sink).signal()
        self.assertEqual(
            json.loads(sink[0]),
            {"chrom": None, "n": None, "total": None, "process": None, "count": None},
        )


class TestFailures(unittest.TestCase):
    def test_legacy_kwargs_are_reported(self):
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "output"
            report = schemecreate(
                msa=[MSA],
                output_dir=out,
                pm=WebProgressTracker([]),
                config=web_config(out, target_overlap=40, in_memory_db=True),
                offline_plots=False,
            )
            ignored = [m for m in report.messages if m["code"] == "CONFIG_KEY_IGNORED"]
            self.assertEqual(len(ignored), 2)

    def test_invalid_msa(self):
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "output"
            with self.assertRaises(UsageError) as raised:
                run_web_scheme(INVALID_MSA.absolute(), out, [])
            report = json.loads((out / "work" / "report.json").read_text())
            self.assertEqual(report["status"], "failed")
            self.assertTrue(report["error"]["user_error"])
            self.assertEqual(report["error"]["message"], raised.exception.message)
            self.assertTrue(report["error"]["message"])

    def test_no_primerpairs(self):
        with tempfile.TemporaryDirectory() as d:
            msa = pathlib.Path(d) / "polya.fasta"
            msa.write_text(f">polya\n{'A' * 1500}\n")
            out = pathlib.Path(d) / "output"
            with self.assertRaises(UsageError):
                run_web_scheme(msa, out, [])
            report = json.loads((out / "work" / "report.json").read_text())
            self.assertEqual(report["status"], "failed")
            self.assertEqual(report["error"]["type"], "DigestionFailNoPrimerPairs")
            self.assertEqual(report["messages"][0]["chrom"], "polya")
            digest = report["msas"]["polya"]["digest"]
            self.assertEqual(digest["n_usable"], 0)
            self.assertTrue(digest["checks"])

    def test_existing_output_dir(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(UsageError):
                run_web_scheme(MSA, pathlib.Path(d), [])


class TestConcurrent(unittest.TestCase):
    def test_two_runs_in_threads(self):
        with tempfile.TemporaryDirectory() as d:
            tmp = pathlib.Path(d)
            runs = {
                key: (renamed_copy(tmp / f"{key}.fasta", f"{key}_"), tmp / f"out_{key}")
                for key in ("runa", "runb")
            }
            results = {}
            threads = [
                threading.Thread(target=run_into, args=(results, key, msa, out))
                for key, (msa, out) in runs.items()
            ]
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join()

            for key, (_, out) in runs.items():
                other = "runb" if key == "runa" else "runa"
                self.assertEqual(results[key].status, "success", results[key])
                log = (out / "work" / "file.log").read_text()
                self.assertIn(f"{key}_", log)
                self.assertNotIn(f"{other}_", log)
                self.assertIn("Completed Successfully", log)
                qc = json.loads((out / "work" / "qc.json").read_text())
                self.assertEqual(set(qc), {key})


class TestPanel(unittest.TestCase):
    def test_region_panel(self):
        with tempfile.TemporaryDirectory() as d:
            out = pathlib.Path(d) / "output"
            sink = []
            report = panelcreate(
                msa=[MSA],
                output_dir=out,
                pm=WebProgressTracker(sink),
                config=web_config(out),
                region_bedfile=REGION_BED,
                mode=PanelRunModes.REGION_ONLY,
                offline_plots=False,
            )
            states = [json.loads(state) for state in sink]
            self.assertEqual(states[-1]["chrom"], FILE_CREATION)
            self.assertEqual(report.status, "success")
            self.assertEqual(report.mode, "panel")
            self.assertEqual(len(report.regions), 1)
            self.assertEqual(
                set(report.regions[0]),
                {"chrom", "chromname", "name", "group", "start", "stop", "coverage"},
            )
            for name in WEB_OUTPUTS:
                self.assertGreater((out / name).stat().st_size, 0, name)
            bed_pools = [
                line.split("\t")[4]
                for line in (out / "primer.bed").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            self.assertEqual(report.primer_counts["total"], len(bed_pools))
            for pool, count in report.primer_counts["per_pool"].items():
                self.assertEqual(count, bed_pools.count(pool))

    def test_regions_on_another_chrom(self):
        with tempfile.TemporaryDirectory() as d:
            bed = pathlib.Path(d) / "regions.bed"
            bed.write_text("otherchrom\t100\t110\ttest\t10\t1\n")
            out = pathlib.Path(d) / "output"
            with self.assertRaises(UsageError):
                panelcreate(
                    msa=[MSA],
                    output_dir=out,
                    pm=WebProgressTracker([]),
                    config=web_config(out),
                    region_bedfile=bed,
                    mode=PanelRunModes.REGION_ONLY,
                    offline_plots=False,
                )
            report = json.loads((out / "work" / "report.json").read_text())
            self.assertEqual(report["status"], "failed")
            self.assertIn("No regions mapped", report["error"]["message"])


class TestReplaceAndRepairReports(unittest.TestCase):
    def test_replace_returns_and_writes_report(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d) / "output"
            cfg = Config(**json.loads((SCHEME_DIR / "config.json").read_text()))
            cfg.amplicon_size_max = 1200
            report = replace(
                config=cfg,
                primerbed=SCHEME_DIR / "primer.bed",
                primername="1540b43d_11_RIGHT_1",
                msapath=SCHEME_DIR / "work" / "reference.fasta",
                pm=None,
                output=out,
                force=True,
                mode=ReplaceRunModes.AddBest,
            )
            self.assertEqual(report.status, "success")
            self.assertEqual(report.mode, "replace")
            written = json.loads((out / "work" / "report.json").read_text())
            self.assertEqual(written["status"], "success")
            self.assertIn("OK", written["pair_checks"])
            bed_pools = [
                line.split("\t")[4]
                for line in (out / "primer.bed").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            self.assertEqual(written["primer_counts"]["total"], len(bed_pools))
            for pool, count in written["primer_counts"]["per_pool"].items():
                self.assertEqual(count, bed_pools.count(pool))

    def test_repair_returns_and_writes_report(self):
        with tempfile.TemporaryDirectory(dir="tests/integration") as d:
            out = pathlib.Path(d) / "output"
            report = repair(
                config_path=SCHEME_DIR / "config.json",
                msa_path=SCHEME_DIR / "work" / "reference.fasta",
                bedfile_path=SCHEME_DIR / "primer.bed",
                output_dir=out,
                force=True,
                pm=None,
                offline_plots=False,
            )
            self.assertEqual(report.status, "success")
            self.assertEqual(report.mode, "repair")
            written = json.loads((out / "work" / "report.json").read_text())
            self.assertEqual(written["status"], "success")
            self.assertEqual(written["mode"], "repair")
            self.assertTrue((out / "work" / "primer_mismatches.tsv").is_file())
            self.assertEqual(written["repair"]["chromname"], "MN908947.3")
            self.assertIn("\n", (out / "work" / "report.json").read_text().strip())
            bed_pools = [
                line.split("\t")[4]
                for line in (out / "primer.bed").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            self.assertEqual(written["primer_counts"]["total"], len(bed_pools))
            for pool, count in written["primer_counts"]["per_pool"].items():
                self.assertEqual(count, bed_pools.count(pool))


if __name__ == "__main__":
    unittest.main()
