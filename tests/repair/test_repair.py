import hashlib
import json
import logging
import pathlib
import shutil
import tempfile
import unittest

import primalbedtools.bedfiles as bf
from primalschemers import FKmer, RKmer

from primalscheme3.core.config import Config
from primalscheme3.core.errors import UsageError
from primalscheme3.core.mapping import create_mapping, ref_index_to_msa
from primalscheme3.core.seq_functions import reverse_complement
from primalscheme3.repair.repair import (
    MAX_CLOUD_DIVERGENCE,
    RepairSummary,
    build_repaired_bedlines,
    check_side,
    cloud_divergence,
    fprimer_msa_end,
    repair,
    report_check,
    required_n_pools,
)

TEST_SCHEME = pathlib.Path("tests/test_data/test_scheme").absolute()
SCHEME_CONFIG = TEST_SCHEME / "config.json"
SCHEME_BED = TEST_SCHEME / "primer.bed"
REFERENCE = TEST_SCHEME / "work" / "reference.fasta"
CHROM = "MN908947.3"

# 1540b43d_1_LEFT_1 covers [25, 51); a SNP 3 bases from its 3' end
LEFT_1 = "AACAAACCAACCAACTTTCGATCTCT"
SNP_POS = 48

# Primers that pass thermo_check under the default and test-scheme configs
PASSING = "AGCGTGGTTATTGGATGGGTTTG"
# Known dimer pair (SARS-CoV-2 v3 18_LEFT / 76_RIGHT), both thermo-passing
DIMER_A = "TGGAAATACCCACAAGTTAATGGTTTAAC"
DIMER_B = "ACACCTGTGCCTGTTAAACCAT"


class _PP:
    """Minimal stand-in for a PrimerPair: only the 0-indexed ``pool`` matters."""

    def __init__(self, pool: int):
        self.pool = pool


class Test_RequiredNPools(unittest.TestCase):
    def test_contiguous_pools(self):
        # pools {0, 1} -> need 2 buckets
        pps = [_PP(0), _PP(1), _PP(0)]
        self.assertEqual(required_n_pools(pps, min_pools=2), 2)

    def test_sparse_pools_do_not_undersize(self):
        # Regression: pools {0, 2} (pool 1 empty) must yield 3 buckets so that
        # indexing pools[pp.pool] for pp.pool == 2 does not raise IndexError.
        pps = [_PP(0), _PP(2)]
        self.assertEqual(required_n_pools(pps, min_pools=2), 3)
        # The highest index is addressable in a list of this size.
        buckets: list[list] = [[] for _ in range(required_n_pools(pps, 2))]
        for pp in pps:
            buckets[pp.pool].append(pp)  # must not raise

    def test_min_pools_floor(self):
        # More configured pools than are used -> keep the configured floor.
        pps = [_PP(0)]
        self.assertEqual(required_n_pools(pps, min_pools=4), 4)

    def test_empty_primerpairs(self):
        self.assertEqual(required_n_pools([], min_pools=2), 2)


class TestReportCheck(unittest.TestCase):
    def setUp(self):
        self.config = Config()
        self.logger = logging.getLogger("test_repair.report_check")

    def check(self, seq, count=1.0, statuses=(), current=(), pool=(), level="INFO"):
        with self.assertLogs(self.logger, level=level) as logs:
            ok = report_check(
                seq=seq,
                count=count,
                statuses=list(statuses),
                current_primer_seqs=set(current),
                seqs_bytes_in_pools=[[s.encode() for s in pool]],
                pool=0,
                dimerscore=self.config.dimer_score,
                logger=self.logger,
                config=self.config,
            )
        return ok, "\n".join(logs.output)

    def test_valid(self):
        ok, log = self.check(PASSING)
        self.assertTrue(ok)
        self.assertIn("Can be added", log)

    def test_every_failure_reason_reported(self):
        ok, log = self.check("A" * 22, statuses=["LowGC", "Homopolymer"])
        self.assertFalse(ok)
        self.assertIn("LowGC, Homopolymer", log)

    def test_already_present(self):
        ok, log = self.check(PASSING, current=[PASSING])
        self.assertFalse(ok)
        self.assertIn("In scheme", log)

    def test_prefix_is_not_present(self):
        # Exact match only: a primer that is a prefix of one in the scheme is new
        ok, log = self.check(PASSING[:-3], current=[PASSING])
        self.assertTrue(ok)
        self.assertNotIn("In scheme", log)

    def test_minor_allele(self):
        ok, log = self.check(PASSING, count=1.0, statuses=["LowFreq"])
        self.assertFalse(ok)
        self.assertIn("Minor allele", log)

    def test_interaction_with_pool(self):
        ok, log = self.check(DIMER_B, pool=[DIMER_A])
        self.assertFalse(ok)
        self.assertIn("Interaction with pool", log)

    def test_no_interaction_with_unrelated_pool(self):
        ok, _ = self.check(DIMER_B, pool=[PASSING])
        self.assertTrue(ok)

    def test_covered_is_checked_first(self):
        # A genome an existing primer covers needs nothing, so its digest
        # sequence's failed checks are not reported
        ok, log = self.check("A" * 22, statuses=["LowGC"], current=["A" * 22])
        self.assertFalse(ok)
        self.assertIn("In scheme", log)
        self.assertNotIn("LowGC", log)

    def test_same_3p_end_is_present(self):
        # The digest can walk an existing site to another length
        for seq in (PASSING[1:], "GC" + PASSING):
            ok, log = self.check(seq, current=[PASSING])
            self.assertFalse(ok, seq)
            self.assertIn("In scheme", log)

    def test_same_3p_end_different_length_logs_debug(self):
        ok, log = self.check("GC" + PASSING, current=[PASSING], level="DEBUG")
        self.assertFalse(ok)
        self.assertIn("In scheme", log)
        self.assertIn("DEBUG", log)
        self.assertIn("covered by existing", log)
        self.assertIn(PASSING, log)
        self.assertIn("length differs", log)

    def test_exact_match_does_not_log_length_differs(self):
        ok, log = self.check(PASSING, current=[PASSING], level="DEBUG")
        self.assertFalse(ok)
        self.assertIn("In scheme", log)
        self.assertNotIn("length differs", log)

    def test_self_dimer_rejected_even_in_empty_pool(self):
        ok, log = self.check("ATGCATGCATGCATGCATGCATGCATGC", pool=[])
        self.assertFalse(ok)
        self.assertIn("Self-dimer interaction", log)


def read_reference() -> str:
    return "".join(
        line.strip() for line in REFERENCE.read_text().splitlines() if line[0] != ">"
    )


def bed_seqs(bed: str) -> set[str]:
    return {line.split("\t")[6] for line in bed.splitlines() if line and line[0] != "#"}


class _SitePP:
    """The parts of a PrimerPair check_side reads."""

    amplicon_prefix = "scheme"
    amplicon_number = 1
    pool = 0


class _SiteKmer:
    """The parts of a return_all FKmer/RKmer check_side reads."""

    def __init__(self, seqs, counts, statuses, errors=(), kmer_statuses=()):
        self._seqs, self._counts, self._statuses = seqs, counts, statuses
        self._errors, self._kmer_statuses = list(errors), list(kmer_statuses)

    def seqs(self):
        return self._seqs

    def counts(self):
        return self._counts

    def statuses(self):
        return self._statuses

    def errors(self):
        return self._errors

    def kmer_statuses(self):
        return self._kmer_statuses


class TestCheckSide(unittest.TestCase):
    def setUp(self):
        self.config = Config()
        self.logger = logging.getLogger("test_repair.check_side")
        self.existing = FKmer([LEFT_1.encode()], 51, [10.0])
        self.pools = [[LEFT_1.encode()]]

    def check(
        self,
        msa_pos,
        kmer_at,
        existing=None,
        kmer_cls=FKmer,
        mismatched_sites=None,
        summary=None,
    ):
        kwargs = {}
        if mismatched_sites is not None:
            kwargs["mismatched_sites"] = mismatched_sites
        if summary is not None:
            kwargs["summary"] = summary
        with self.assertLogs(self.logger, level="INFO") as logs:
            new = check_side(
                _SitePP(),
                "LEFT",
                msa_pos,
                kmer_at,
                existing or self.existing,
                kmer_cls,
                self.pools,
                self.config,
                self.logger,
                **kwargs,
            )
        return new, "\n".join(logs.output)

    def test_site_not_in_msa(self):
        for msa_pos, kmer_at in ((None, {}), (51, {})):
            new, log = self.check(msa_pos, kmer_at)
            self.assertIs(new, self.existing)
            self.assertIn("CRITICAL", log)
            self.assertIn("scheme_1_LEFT: no sequences at this site", log)

    def test_errors_and_dimers_are_reported(self):
        kmer = _SiteKmer(
            [LEFT_1],
            [5.0],
            [[]],
            errors=[(["ContainsN"], 2.0)],
            kmer_statuses=["PrimerDimer"],
        )
        new, log = self.check(51, {51: kmer})
        self.assertIn("ContainsN in 2 genomes", log)
        self.assertIn("PrimerDimer between the sequences found here", log)
        self.assertEqual(new.seqs(), self.existing.seqs())

    def test_valid_new_seq_is_added_with_its_count(self):
        kmer = _SiteKmer(
            [LEFT_1, PASSING, DIMER_A], [5.0, 3.0, 1.0], [[], [], ["Hairpin"]]
        )
        new, log = self.check(51, {51: kmer})
        self.assertEqual(sorted(new.seqs()), sorted([LEFT_1, PASSING]))
        self.assertEqual(new.end, 51)
        counts = dict(zip(new.seqs(), new.counts(), strict=True))
        self.assertEqual(counts, {LEFT_1: 10.0, PASSING: 3.0})
        self.assertEqual(self.pools, [[LEFT_1.encode(), PASSING.encode()]])
        self.assertIn("Hairpin", log)

    def test_rkmer_without_counts(self):
        existing = RKmer([LEFT_1.encode()], 100)
        kmer = _SiteKmer([PASSING], [3.0], [[]])
        new, _ = self.check(100, {100: kmer}, existing=existing, kmer_cls=RKmer)
        self.assertIsInstance(new, RKmer)
        self.assertEqual(new.start, 100)
        self.assertEqual(sorted(new.seqs()), sorted([LEFT_1, PASSING]))
        self.assertIsNone(new.counts())

    def test_divergent_cloud_logs_critical_warning(self):
        kmer = _SiteKmer([PASSING], [3.0], [[]])
        mismatched: list[str] = []
        _, log = self.check(51, {51: kmer}, mismatched_sites=mismatched)
        self.assertIn("CRITICAL", log)
        self.assertIn("reference/index mismatch", log)
        self.assertEqual(mismatched, ["scheme_1_LEFT"])

    def test_similar_variant_does_not_log_critical_warning(self):
        variant = snp(LEFT_1, len(LEFT_1) - 3)
        kmer = _SiteKmer([variant], [3.0], [[]])
        mismatched: list[str] = []
        _, log = self.check(51, {51: kmer}, mismatched_sites=mismatched)
        self.assertNotIn("CRITICAL", log)
        self.assertNotIn("reference/index mismatch", log)
        self.assertEqual(mismatched, [])

    def test_logs_unmatched_existing_primers(self):
        existing = FKmer([LEFT_1.encode(), DIMER_B.encode()], 51, [10.0, 5.0])
        kmer = _SiteKmer([LEFT_1], [3.0], [[]])
        _, log = self.check(51, {51: kmer}, existing=existing)
        unmatched_lines = [line for line in log.splitlines() if "Not in MSA" in line]
        self.assertEqual(len(unmatched_lines), 1)
        self.assertIn(DIMER_B, unmatched_lines[0])
        self.assertIn("existing", unmatched_lines[0])
        self.assertNotIn(LEFT_1, unmatched_lines[0])

    def test_logs_unmatched_existing_primers_when_length_differs(self):
        existing = FKmer([LEFT_1.encode(), DIMER_B.encode()], 51, [10.0, 5.0])
        kmer = _SiteKmer(["A" + LEFT_1], [3.0], [[]])
        _, log = self.check(51, {51: kmer}, existing=existing)
        unmatched_lines = [line for line in log.splitlines() if "Not in MSA" in line]
        self.assertEqual(len(unmatched_lines), 1)
        self.assertIn(DIMER_B, unmatched_lines[0])
        self.assertNotIn(LEFT_1, unmatched_lines[0])

    def test_logs_existing_primers_when_site_missing(self):
        _, log = self.check(None, {})
        self.assertIn("Not in MSA", log)
        self.assertIn(LEFT_1, log)

    def test_records_added_failed_and_minor_in_summary(self):
        summary = RepairSummary()
        kmer = _SiteKmer(
            [LEFT_1, PASSING, DIMER_A, "C" * 22],
            [5.0, 3.0, 1.0, 1.0],
            [[], [], ["Hairpin"], ["LowFreq"]],
        )
        self.check(51, {51: kmer}, summary=summary)
        self.assertEqual(summary.added, [("scheme_1_LEFT", PASSING, 3.0)])
        self.assertEqual(summary.failed, [("scheme_1_LEFT", DIMER_A, 1.0, "Hairpin")])
        self.assertEqual(summary.minor_alleles, [("scheme_1_LEFT", "C" * 22, 1.0)])

    def test_records_missing_site_in_summary_failed(self):
        summary = RepairSummary()
        self.check(None, {}, summary=summary)
        self.assertEqual(
            summary.failed,
            [("scheme_1_LEFT", "", 0.0, "No sequences at this site in the MSA")],
        )


def snp(seq: str, pos: int) -> str:
    alt = {"A": "G", "G": "A", "C": "T", "T": "C"}[seq[pos]]
    return seq[:pos] + alt + seq[pos + 1 :]


class _Capture(logging.Handler):
    def __init__(self):
        super().__init__(logging.DEBUG)
        self.lines: list[str] = []

    def emit(self, record):
        self.lines.append(record.getMessage())


def run_repair(
    msa_seqs: dict[str, str],
    outdir: pathlib.Path,
    bedfile_path: pathlib.Path = SCHEME_BED,
    config_path: pathlib.Path = SCHEME_CONFIG,
    min_base_freq: float | None = None,
    offline_plots: bool = False,
) -> tuple[pathlib.Path, str]:
    """Run repair on an MSA of ``msa_seqs``; returns the output dir and its log.

    The log is captured from the root logger, as work/file.log is only
    written by the first repair in a process (see test_log_file_per_run).
    """
    msa = outdir / "msa.fasta"
    msa.write_text("".join(f">{k}\n{v}\n" for k, v in msa_seqs.items()))
    out = outdir / "out"
    capture = _Capture()
    root = logging.getLogger()
    level = root.level
    root.addHandler(capture)
    root.setLevel(logging.DEBUG)
    try:
        repair(
            config_path,
            msa,
            bedfile_path,
            out,
            force=True,
            pm=None,
            min_base_freq=min_base_freq,
            offline_plots=offline_plots,
        )
    finally:
        root.removeHandler(capture)
        root.setLevel(level)
    return out, "\n".join(capture.lines)


class TestRepairIntegration(unittest.TestCase):
    """Repair the test scheme against an MSA with a variant in 1_LEFT."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = pathlib.Path(tempfile.mkdtemp(dir="tests/repair"))
        ref = read_reference()
        cls.variant = snp(ref, SNP_POS)
        # The variant primer the digest walks back from the 1_LEFT end
        cls.variant_primer_3p = cls.variant[SNP_POS - 10 : 51]
        cls.out, cls.log = run_repair(
            {CHROM: ref, "var1": cls.variant, "var2": cls.variant}, cls.tmp
        )
        cls.bed = (cls.out / "primer.bed").read_text()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_outputs_written(self):
        for name in (
            "primer.bed",
            "primer.html",
            "config.json",
            "work/file.log",
            "work/msa.fasta",
        ):
            self.assertTrue((self.out / name).is_file(), name)

    def test_primer_html_written_and_logged(self):
        cfg = json.loads((self.out / "config.json").read_text())
        new_uuid = cfg["msa_data"]["1"]["msa_uuid"]
        html = (self.out / "primer.html").read_text()
        self.assertIn("<html", html.lower())
        self.assertIn("1540b43d_1_LEFT_1", html)
        self.assertIn(f"{new_uuid}_1_LEFT_2", html)
        self.assertIn('"1540b43d_1_LEFT"', html)
        self.assertNotIn(f'"{new_uuid}_1_LEFT"', html)
        self.assertIn("Wrote primer mismatch plot", self.log)

    def test_every_primer_checked(self):
        n_lines = sum(
            1
            for line in SCHEME_BED.read_text().splitlines()
            if line[:1] not in ("#", "")
        )
        self.assertEqual(self.log.count("Checking "), n_lines)

    def test_existing_primers_reported_present(self):
        self.assertIn(LEFT_1, self.log)
        self.assertIn("In scheme", self.log)

    def test_variant_reported_valid(self):
        self.assertIn(self.variant_primer_3p, self.log, "variant primer not reported")
        self.assertIn(
            "Can be added", self.log.split(self.variant_primer_3p, 1)[1][:300]
        )

    def test_existing_primernames_are_invariant(self):
        cfg = json.loads((self.out / "config.json").read_text())
        new_uuid = cfg["msa_data"]["1"]["msa_uuid"]
        self.assertNotEqual(new_uuid, "1540b43d")
        original_rows = {tuple(r[:7]) for r in bed_rows(SCHEME_BED.read_text())}
        repaired_rows = bed_rows(self.bed)
        self.assertTrue(original_rows <= {tuple(r[:7]) for r in repaired_rows})
        new_left_1 = [
            r
            for r in repaired_rows
            if "_1_LEFT_" in r[3] and r[6].endswith(self.variant_primer_3p)
        ]
        self.assertEqual(len(new_left_1), 1)
        self.assertEqual(new_left_1[0][3], f"{new_uuid}_1_LEFT_2")

    def test_valid_variant_added_to_bed(self):
        self.assertIn(self.variant_primer_3p, self.bed)
        # Added to the same primer (1_LEFT), alongside the original
        left_1 = [line for line in self.bed.splitlines() if "_1_LEFT_" in line]
        self.assertEqual(len(left_1), 2)
        self.assertTrue(any(LEFT_1 in line for line in left_1))

    def test_config_keeps_msa_data(self):
        # The new MSA's entry is added to the original one
        cfg = json.loads((self.out / "config.json").read_text())
        self.assertEqual(len(cfg.get("msa_data") or {}), 2)

    def test_bedfile_preserves_headers_and_has_no_blank_lines(self):
        lines = self.bed.splitlines()
        self.assertTrue(lines[0].startswith("# artic-bed-version v3.0"))
        self.assertNotIn("", lines)
        self.assertIn("Wrote repaired bedfile:", self.log)
        self.assertIn(str(self.out / "primer.bed"), self.log)

    def test_summary_reports_added_primers(self):
        self.assertIn("Repair summary", self.log)
        self.assertIn("Added [green]1[/green] primer(s)", self.log)
        self.assertIn("1540b43d_1_LEFT", self.log)
        self.assertIn("0 failures", self.log)


class TestRepairEdgeCases(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp(dir="tests/repair"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_rare_variant_reported_as_minor_allele(self):
        # Below min_base_freq (0.1): reported, not added, and recorded in config.json
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        seqs = {CHROM: ref, **{f"ref{i}": ref for i in range(10)}, "var": variant}
        out, log = run_repair(seqs, self.tmp, min_base_freq=0.1)
        self.assertIn(variant[SNP_POS - 10 : 51], log)
        self.assertIn("Minor allele", log)
        self.assertNotIn("Can be added", log)
        self.assertNotIn(variant[SNP_POS - 10 : 51], (out / "primer.bed").read_text())
        cfg = json.loads((out / "config.json").read_text())
        self.assertEqual(cfg["min_base_freq"], 0.1)

    def test_respects_config_min_base_freq(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        seqs = {CHROM: ref, **{f"ref{i}": ref for i in range(10)}, "var": variant}

        # SCHEME_CONFIG has min_base_freq=0.0: 1-of-12 variant should be added
        out_default, _ = run_repair(seqs, self.tmp)
        self.assertIn(
            variant[SNP_POS - 10 : 51], (out_default / "primer.bed").read_text()
        )

        # Explicit config.json min_base_freq=0.2: 1-of-12 variant is rejected and 0.2 preserved
        cfg_data = json.loads(SCHEME_CONFIG.read_text())
        cfg_data["min_base_freq"] = 0.2
        cfg_path = self.tmp / "config.json"
        cfg_path.write_text(json.dumps(cfg_data))
        out_high = self.tmp / "high"
        out_high.mkdir()
        out_dir, log = run_repair(seqs, out_high, config_path=cfg_path)
        self.assertIn("Minor allele", log)
        self.assertNotIn(
            variant[SNP_POS - 10 : 51], (out_dir / "primer.bed").read_text()
        )
        self.assertEqual(
            json.loads((out_dir / "config.json").read_text())["min_base_freq"], 0.2
        )

    def test_downsample_config_does_not_trigger_downsampling(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        cfg_data = json.loads(SCHEME_CONFIG.read_text())
        cfg_data["downsample"] = True
        cfg_data["primer_scorer_model"] = "/nonexistent/model.json"
        cfg_path = self.tmp / "config_ds.json"
        cfg_path.write_text(json.dumps(cfg_data))
        out, _ = run_repair(
            {CHROM: ref, "v1": variant, "v2": variant},
            self.tmp,
            config_path=cfg_path,
        )
        self.assertIn(variant[SNP_POS - 10 : 51], (out / "primer.bed").read_text())

    def test_empty_msa_data_in_config(self):
        ref = read_reference()
        cfg_data = json.loads(SCHEME_CONFIG.read_text())
        cfg_data["msa_data"] = {}
        cfg_path = self.tmp / "empty_msa_data.json"
        cfg_path.write_text(json.dumps(cfg_data))
        out, _ = run_repair({CHROM: ref}, self.tmp, config_path=cfg_path)
        written = json.loads((out / "config.json").read_text())
        self.assertEqual(list(written["msa_data"].keys()), ["0"])
        self.assertEqual(written["msa_data"]["0"]["msa_chromname"], CHROM)

    def test_missing_msa_data_in_config(self):
        ref = read_reference()
        cfg_data = json.loads(SCHEME_CONFIG.read_text())
        cfg_data.pop("msa_data")
        cfg_path = self.tmp / "missing_msa_data.json"
        cfg_path.write_text(json.dumps(cfg_data))
        out, _ = run_repair({CHROM: ref}, self.tmp, config_path=cfg_path)
        written = json.loads((out / "config.json").read_text())
        self.assertEqual(list(written["msa_data"].keys()), ["0"])
        self.assertEqual(written["msa_data"]["0"]["msa_chromname"], CHROM)

    def test_genomes_without_a_sequence_are_reported(self):
        # Ns over the 1_LEFT site in 2 of 4 genomes: reported with their share
        ref = read_reference()
        masked = ref[:30] + "N" * 21 + ref[51:]
        seqs = {CHROM: ref, "copy": ref, "n1": masked, "n2": masked}
        _, log = run_repair(seqs, self.tmp)
        self.assertRegex(log, r"1_LEFT: ContainsN in 2 genomes")

    def test_identical_genomes_change_nothing(self):
        ref = read_reference()
        _, log = run_repair({CHROM: ref, "copy": ref}, self.tmp)
        self.assertIn("In scheme", log)
        self.assertNotIn("Can be added", log)
        self.assertNotIn("failed", log)

    def test_missing_reference_chrom_raises(self):
        ref = read_reference()
        with self.assertRaises(UsageError):
            run_repair({"not_the_ref": ref, "other": ref}, self.tmp)

    def test_multiple_matching_chroms_raises(self):
        ref = read_reference()
        bed = self.tmp / "multi_chrom.bed"
        bed.write_text(
            SCHEME_BED.read_text().rstrip()
            + "\n"
            + f"OTHER_CHROM\t0\t{len(PASSING)}\tother_1_LEFT_1\t1\t+\t{PASSING}\n"
            + f"OTHER_CHROM\t300\t322\tother_1_RIGHT_1\t1\t-\t{PASSING}\n"
        )
        with self.assertRaisesRegex(UsageError, "Multiple BedFile Chrom names"):
            run_repair({CHROM: ref, "OTHER_CHROM": ref}, self.tmp, bedfile_path=bed)

    def test_log_file_per_run(self):
        # Every run in one process writes its own work/file.log
        ref = read_reference()
        for name in ("first", "second"):
            outdir = self.tmp / name
            outdir.mkdir()
            out, _ = run_repair({CHROM: ref}, outdir)
            self.assertIn("Checking", (out / "work" / "file.log").read_text(), name)

    def test_existing_output_needs_force(self):
        ref = read_reference()
        out, _ = run_repair({CHROM: ref}, self.tmp)
        with self.assertRaises(UsageError):
            repair(
                SCHEME_CONFIG,
                self.tmp / "msa.fasta",
                SCHEME_BED,
                out,
                force=False,
                pm=None,
            )

    def test_leading_n_padded_reference_warns(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        _, log = run_repair(
            {CHROM: "N" * 10 + ref, "var1": "N" * 10 + variant},
            self.tmp,
        )
        self.assertIn("reference/index mismatch", log)
        self.assertIn("leading N", log)

    def test_shifted_reference_warns(self):
        ref = read_reference()
        shifted = ref[:2000] + "A" + ref[2000:]
        _, log = run_repair({CHROM: shifted, "copy": shifted}, self.tmp)
        self.assertIn("1540b43d_3_LEFT", log)
        self.assertIn("reference/index mismatch", log)

    def test_reference_not_first_in_msa_succeeds(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        out, log = run_repair(
            {"var1": variant, "var2": variant, CHROM: ref},
            self.tmp,
        )
        bed = (out / "primer.bed").read_text()
        self.assertIn(variant[SNP_POS - 10 : 51], bed)
        self.assertNotIn("reference/index mismatch", log)

    def test_multi_chrom_pool_dimer_check(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        variant_primer = variant[SNP_POS - 10 : 51]
        dimer_seq = reverse_complement(variant_primer)
        bed = self.tmp / "multi.bed"
        bed.write_text(
            SCHEME_BED.read_text().rstrip()
            + "\n"
            + f"OTHER_CHROM\t0\t{len(dimer_seq)}\tother_1_LEFT_1\t1\t+\t{dimer_seq}\n"
            + f"OTHER_CHROM\t300\t322\tother_1_RIGHT_1\t1\t-\t{PASSING}\n"
        )
        out, log = run_repair(
            {CHROM: ref, "v1": variant, "v2": variant},
            self.tmp,
            bedfile_path=bed,
        )
        self.assertIn("Interaction with pool", log)
        repaired_bed = (out / "primer.bed").read_text()
        self.assertNotIn(variant_primer, repaired_bed)
        self.assertIn("OTHER_CHROM", repaired_bed)
        self.assertIn("other_1_LEFT_1", repaired_bed)
        self.assertIn("could NOT be added to primer.bed", log)
        self.assertIn("1540b43d_1_LEFT", log)
        self.assertIn("NOT covered by the repaired bedfile", log)

    def test_summary_clearly_reports_failed_primers(self):
        ref = read_reference()
        # 6-bp homopolymer at 1_LEFT (bases 27..33 -> AAAAAA) fails Homopolymer check
        homopoly = ref[:27] + "AAAAAA" + ref[33:]
        out, log = run_repair({CHROM: ref, "hp1": homopoly, "hp2": homopoly}, self.tmp)
        self.assertTrue((out / "primer.bed").is_file())
        self.assertIn("Repair summary", log)
        self.assertIn("could NOT be added to primer.bed", log)
        self.assertIn("1540b43d_1_LEFT", log)
        self.assertIn("2 genomes", log)
        self.assertIn("Homopolymer", log)
        self.assertIn("NOT covered by the repaired bedfile", log)


class TestCloudDivergence(unittest.TestCase):
    def test_exact_match_is_zero(self):
        self.assertEqual(cloud_divergence([LEFT_1], [LEFT_1]), 0.0)

    def test_different_length_same_3p_suffix_is_zero(self):
        self.assertEqual(cloud_divergence([LEFT_1[2:]], [LEFT_1]), 0.0)

    def test_minor_snps_below_threshold(self):
        mutated = snp(snp(LEFT_1, 5), 15)
        div = cloud_divergence([mutated], [LEFT_1])
        self.assertIsNotNone(div)
        self.assertLess(div, MAX_CLOUD_DIVERGENCE)

    def test_shifted_or_unrelated_above_threshold(self):
        shifted = LEFT_1[1:] + "G"
        for candidate in (shifted, PASSING):
            with self.subTest(candidate=candidate):
                div = cloud_divergence([candidate], [LEFT_1])
                self.assertIsNotNone(div)
                self.assertGreater(div, MAX_CLOUD_DIVERGENCE)

    def test_empty_returns_none(self):
        self.assertIsNone(cloud_divergence([], [LEFT_1]))
        self.assertIsNone(cloud_divergence([LEFT_1], []))


def bed_rows(bed: str) -> list[list[str]]:
    return [line.split("\t") for line in bed.splitlines() if line and line[0] != "#"]


def site(row: list[str]) -> tuple[str, str, str]:
    return row[1], row[2], row[6]


def anchor(row: list[str]) -> tuple[str, str]:
    """A primer's 3' coordinate, which repair must keep: LEFT end, RIGHT start."""
    return row[5], row[2] if row[5] == "+" else row[1]


def insert_after(ref: str, var: str, pos: int, ins: str) -> tuple[str, str]:
    """The reference and a variant aligned with ``ins`` in the variant before ref ``pos``."""
    return ref[:pos] + "-" * len(ins) + ref[pos:], var[:pos] + ins + var[pos:]


class TestRepairGappedMSA(unittest.TestCase):
    """Bed coordinates are reference coordinates however the MSA is gapped."""

    INS = "GATTACA"

    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp(dir="tests/repair"))
        self.ref = read_reference()
        self.variant = snp(self.ref, SNP_POS)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def repaired_left_1(self, ins_pos: int) -> list[list[str]]:
        ref, var = insert_after(self.ref, self.variant, ins_pos, self.INS)
        out, _ = run_repair({CHROM: ref, "v1": var, "v2": var}, self.tmp)
        rows = bed_rows((out / "primer.bed").read_text())
        original = bed_rows(SCHEME_BED.read_text())
        self.assertTrue({site(r) for r in original} <= {site(r) for r in rows})
        self.assertEqual({anchor(r) for r in rows}, {anchor(r) for r in original})
        return [r for r in rows if "_1_LEFT_" in r[3]]

    def test_insertion_upstream(self):
        rows = self.repaired_left_1(10)
        new = [r for r in rows if r[6] != LEFT_1]
        self.assertEqual(len(new), 1)
        self.assertEqual(new[0][2], "51")
        self.assertTrue(self.variant[:51].endswith(new[0][6]))

    def test_insertion_after_left_3p_end(self):
        # The new primer keeps 1_LEFT's 3' end, without the inserted bases
        rows = self.repaired_left_1(51)
        new = [r for r in rows if r[6] != LEFT_1]
        self.assertEqual(len(new), 1)
        self.assertEqual(new[0][2], "51")
        self.assertTrue(self.variant[:51].endswith(new[0][6]), new[0][6])
        self.assertNotIn(self.INS, new[0][6])

    def test_insertion_before_right_3p_end(self):
        # Insert immediately before 1_RIGHT's 3' end (ref pos 1125) with a SNP inside 1_RIGHT
        right_var = snp(self.ref, 1128)
        ref, var = insert_after(self.ref, right_var, 1125, self.INS)
        out, _ = run_repair({CHROM: ref, "v1": var, "v2": var}, self.tmp)
        rows = bed_rows((out / "primer.bed").read_text())
        original = bed_rows(SCHEME_BED.read_text())
        self.assertTrue({site(r) for r in original} <= {site(r) for r in rows})
        self.assertEqual({anchor(r) for r in rows}, {anchor(r) for r in original})
        right_rows = [r for r in rows if "_1_RIGHT_" in r[3]]
        original_right = {r[6] for r in original if "_1_RIGHT_" in r[3]}
        new = [r for r in right_rows if r[6] not in original_right]
        self.assertEqual(len(new), 1)
        self.assertEqual(new[0][1], "1125")
        self.assertTrue(right_var[1125:].startswith(reverse_complement(new[0][6])))
        self.assertNotIn(reverse_complement(self.INS), new[0][6])


class TestFprimerMsaEnd(unittest.TestCase):
    def test_no_gap_before_end(self):
        import numpy as np

        arr = np.array([list("ACGTACGT"), list("ACGTACGT")])
        mapping, _ = create_mapping(arr, 0)
        r2m = ref_index_to_msa(mapping)
        self.assertEqual(fprimer_msa_end(r2m, 4), 4)

    def test_gap_immediately_after_inclusive_end(self):
        import numpy as np

        arr = np.array([list("ACGT---ACGT"), list("ACGTTTTACGT")])
        mapping, _ = create_mapping(arr, 0)
        r2m = ref_index_to_msa(mapping)
        self.assertEqual(fprimer_msa_end(r2m, 4), 4)

    def test_end_of_reference_with_trailing_gaps(self):
        import numpy as np

        arr = np.array([list("ACGT--"), list("ACGTTT")])
        mapping, _ = create_mapping(arr, 0)
        r2m = ref_index_to_msa(mapping)
        self.assertEqual(fprimer_msa_end(r2m, 4), 4)

    def test_out_of_bounds_returns_none(self):
        import numpy as np

        arr = np.array([list("ACGT"), list("ACGT")])
        mapping, _ = create_mapping(arr, 0)
        r2m = ref_index_to_msa(mapping)
        self.assertIsNone(fprimer_msa_end(r2m, 10))


class TestPrimerNameInvariance(unittest.TestCase):
    def setUp(self):
        self.tmp = pathlib.Path(tempfile.mkdtemp(dir="tests/repair"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_alphabetically_earlier_addition_does_not_renumber_existing(self):
        existing = [
            bf.BedLine("chr1", 100, 120, "ee9b11c9_3_LEFT_1", 1, "+", "G" * 20, "pc=5"),
            bf.BedLine("chr1", 100, 120, "ee9b11c9_3_LEFT_2", 1, "+", "T" * 20, "pc=6"),
        ]
        repaired = build_repaired_bedlines(
            existing,
            {("chr1", 3, "LEFT"): [("A" * 20, 16.0, 120)]},
            new_prefix="be4f9a1c",
        )
        self.assertEqual(
            [(b.primername, b.sequence, b.attributes.get("pc")) for b in repaired],
            [
                ("ee9b11c9_3_LEFT_1", "G" * 20, "5"),
                ("ee9b11c9_3_LEFT_2", "T" * 20, "6"),
                ("be4f9a1c_3_LEFT_3", "A" * 20, "16"),
            ],
        )

    def test_sparse_suffixes_and_attributes_preserved(self):
        existing = [
            bf.BedLine(
                "chr1", 200, 220, "ee9b11c9_2_LEFT_1", 2, "+", "C" * 20, "pw=0.5"
            ),
            bf.BedLine(
                "chr1", 200, 220, "ee9b11c9_2_LEFT_4", 2, "+", "T" * 20, "pw=1.5"
            ),
        ]
        repaired = build_repaired_bedlines(
            existing,
            {("chr1", 2, "LEFT"): [("A" * 20, 4.0, 220)]},
            new_prefix="be4f9a1c",
        )
        self.assertEqual(
            [(b.primername, b.weight) for b in repaired],
            [
                ("ee9b11c9_2_LEFT_1", 0.5),
                ("ee9b11c9_2_LEFT_4", 1.5),
                ("be4f9a1c_2_LEFT_5", None),
            ],
        )

    def test_repeated_repair_preserves_previous_repair_uuid(self):
        existing = [
            bf.BedLine("chr1", 100, 120, "ee9b11c9_3_LEFT_1", 1, "+", "G" * 20),
            bf.BedLine("chr1", 100, 120, "11111111_3_LEFT_2", 1, "+", "T" * 20),
        ]
        repaired = build_repaired_bedlines(
            existing,
            {("chr1", 3, "LEFT"): [("A" * 20, 8.0, 120)]},
            new_prefix="22222222",
        )
        self.assertEqual(
            [b.primername for b in repaired],
            ["ee9b11c9_3_LEFT_1", "11111111_3_LEFT_2", "22222222_3_LEFT_3"],
        )

    def test_integration_preserves_uuid_and_suffixes_when_new_primer_sorts_first(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        dummy_seq = "TTTTTTTTCCCTCTCCCTCTCCCTCT"
        bed_lines = SCHEME_BED.read_text().splitlines()
        bed_lines.insert(
            2,
            f"{CHROM}\t25\t51\t1540b43d_1_LEFT_2\t1\t+\t{dummy_seq}",
        )
        bed = self.tmp / "primer.bed"
        bed.write_text("\n".join(bed_lines) + "\n")

        out, _ = run_repair(
            {CHROM: ref, "v1": variant, "v2": variant},
            self.tmp,
            bedfile_path=bed,
        )
        cfg = json.loads((out / "config.json").read_text())
        new_uuid = cfg["msa_data"]["1"]["msa_uuid"]
        self.assertNotEqual(new_uuid, "1540b43d")
        rows = bed_rows((out / "primer.bed").read_text())
        by_name = {r[3]: r[6] for r in rows}
        self.assertEqual(by_name["1540b43d_1_LEFT_1"], LEFT_1)
        self.assertEqual(by_name["1540b43d_1_LEFT_2"], dummy_seq)
        # New AC... primer sorts before TT..., but gets new_uuid and _3 without renumbering _2
        self.assertTrue(variant[:51].endswith(by_name[f"{new_uuid}_1_LEFT_3"]))
        orig_names = {r[3] for r in bed_rows(bed.read_text())}
        self.assertTrue(orig_names <= set(by_name))

    def test_repair_preserves_metadata_writes_tsv_and_report_summary(self):
        ref = read_reference()
        variant = snp(ref, SNP_POS)
        custom_cfg = self.tmp / "panel_config.json"
        cfg_data = json.loads(SCHEME_CONFIG.read_text())
        cfg_data.update(
            {
                "mode": "region-only",
                "region_bedfile": "regions.bed",
                "background_data": {"bg.fasta": "deadbeef"},
            }
        )
        custom_cfg.write_text(json.dumps(cfg_data))
        msa = self.tmp / "msa.fasta"
        msa.write_text(f">{CHROM}\n{ref}\n>var1\n{variant}\n>var2\n{variant}\n")
        out = self.tmp / "out"
        report = repair(
            config_path=custom_cfg,
            msa_path=msa,
            bedfile_path=SCHEME_BED,
            output_dir=out,
            force=True,
            pm=None,
            offline_plots=False,
        )
        written_cfg = json.loads((out / "config.json").read_text())
        self.assertEqual(written_cfg["mode"], "region-only")
        self.assertEqual(written_cfg["region_bedfile"], "regions.bed")
        self.assertEqual(written_cfg["background_data"], {"bg.fasta": "deadbeef"})
        self.assertEqual(
            written_cfg["primer.bed.md5"],
            hashlib.md5((out / "primer.bed").read_bytes()).hexdigest(),
        )
        self.assertTrue((out / "work" / "primer_mismatches.tsv").is_file())
        self.assertIsNotNone(report.repair)
        self.assertEqual(report.repair["chromname"], CHROM)
        self.assertGreater(len(report.repair["added"]), 0)
        written_report = json.loads((out / "work" / "report.json").read_text())
        self.assertEqual(written_report["repair"], report.repair)


if __name__ == "__main__":
    unittest.main()
