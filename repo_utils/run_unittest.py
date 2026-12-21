"""
One off unittests
"""
import os
import sys
import threading
import tempfile
import unittest

from collections import defaultdict, namedtuple
from unittest.mock import patch

import pandas as pd
from intervaltree import IntervalTree
import pandas as pd
import pysam

# Use the current truvari, not any installed libraries
# Assume we're running in truvari root directory
sys.path.insert(0, os.getcwd())
import truvari
from truvari import phab
from truvari import refine as refine_mod
from truvari.vcf2df import bench_dir_to_df
from truvari.collapse import collapse_main
from truvari.region_vcf_iter import region_filter_stream, region_filter_fetch

from repo_utils.test_stream_filtered import StreamingTests

class TestBoundaries(unittest.TestCase):
    def test_boundary_issues(self):
        """
        Test if variants are correctly classified as within or outside a boundary.
        """
        vcf_fn = "repo_utils/test_files/variants/boundary.vcf.gz"
        region_start = 10
        region_end = 20

        vcf = truvari.VariantFile(vcf_fn)
        for entry in vcf:
            # Separate failure reporting per variant
            with self.subTest(entry=str(entry)):
                state = entry.info['include'] == 'in'
                self.assertEqual(
                    state, entry.within(region_start, region_end),
                    f"Bad Boundary {str(entry)}"
                )

    def test_region_filtering(self):
        """
        Test if regions are correctly filtered based on the provided BED file.
        """
        vcf_fn = "repo_utils/test_files/variants/boundary_cpx.vcf.gz"
        bed_fn = "repo_utils/test_files/beds/boundary_cpx.bed"

        tree = defaultdict(IntervalTree)
        with open(bed_fn, 'r') as fh:
            for line in fh:
                data = line.strip().split()
                tree[data[0]].addi(int(data[1]), int(data[2]) + 1)

        vcf = truvari.VariantFile(vcf_fn)

        # Using fetch_regions()
        for entry in vcf.fetch_regions(tree, True, False):
            with self.subTest(method="fetch_regions in", entry=str(entry)):
                self.assertEqual(
                    entry.info['include'], 'in', f"Bad in {str(entry)}")

        vcf.reset()
        for entry in vcf.fetch_regions(tree, False, False):
            with self.subTest(method="fetch_regions out", entry=str(entry)):
                self.assertEqual(
                    entry.info['include'], 'out', f"Bad out {str(entry)}")

        # Using region_filter_stream()
        vcf = truvari.VariantFile(vcf_fn)
        for entry in region_filter_stream(vcf, tree, True, False):
            with self.subTest(method="region_filter_stream in", entry=str(entry)):
                self.assertEqual(
                    entry.info['include'], 'in', f"Bad in {str(entry)}")

        vcf.reset()
        for entry in region_filter_stream(vcf, tree, False, False):
            with self.subTest(method="region_filter_stream out", entry=str(entry)):
                self.assertEqual(
                    entry.info['include'], 'out', f"Bad out {str(entry)}")

        # Using region_filter_fetch()
        vcf = truvari.VariantFile(vcf_fn)
        for entry in region_filter_fetch(vcf, tree, False):
            with self.subTest(method="region_filter_fetch in", entry=str(entry)):
                self.assertEqual(
                    entry.info['include'], 'in', f"Bad in {str(entry)}")


class TestFilteringLogic(unittest.TestCase):
    """
    Filtering logic
    """

    def test_filtering_logic(self):
        p = truvari.VariantParams(sizemin=0, sizefilt=0, passonly=True)
        vcf = truvari.VariantFile(
            "repo_utils/test_files/variants/filter.vcf", params=p)

        for entry in vcf:
            # Ensures all entries are tested separately
            with self.subTest(entry=str(entry)):
                try:
                    self.assertTrue(entry.filter_call(),
                                    f"Didn't filter {str(entry)}")
                except ValueError as e:
                    self.assertTrue(
                        e.args[0].startswith("Cannot compare multi-allelic"),
                        f"Unknown exception {str(entry)}"
                    )


class TestPhab(unittest.TestCase):
    """
    Manually running phab to ensure coverage. This doesn't actually check anything,
    just lets coverage.py see the code being executed. We rely on the phab/refine functional sub_tests 
    for accuracy
    """

    def test_phab(self):
        vcfs = [
            "repo_utils/test_files/variants/phab_base.vcf.gz",
            "repo_utils/test_files/variants/phab_comp2.vcf.gz"
        ]
        vcfhap = phab.VCFtoHaplotypes(
            "repo_utils/test_files/references/phab_ref.fa",
            vcfs, ["HG002", "HG005"]
        )

        reg_fn = truvari.make_temp_filename()
        with open(reg_fn, 'w') as fout:
            fout.write("chr1\t700\t900\n")

        regions = phab.parse_regions(reg_fn)
        vcfhap.set_regions(regions, buff=0)
        haps = vcfhap.build_all()
        key = 'chr1:700-900'
        result = phab.align_wrap(haps[key], phab.run_wfa)
        self.assertFalse(result.startswith("ERROR"), f"WFA failed: {result}")

        result = phab.align_wrap(haps[key], phab.run_poa, dedup=True)
        self.assertFalse(result.startswith("ERROR"), f"POA failed: {result}")

        result = phab.run_mafft(haps[key])
        self.assertTrue(isinstance(result, dict), f"MAFFT failed: {result}")

        with self.assertRaises(TypeError):
            phab.align_wrap("", phab.run_wfa)

        with self.assertRaises(ValueError):
            phab.get_align_method("bob")

        d = {'O': 'A', 'ref_': 'A'}
        self.assertTrue(phab.deduplicate_haps(d)[0] == {
                        'ref_': 'A'}, "Phab dedup failed")

        import pickle
        import multiprocessing.shared_memory as shm
        vcf_info = FakeVCFI()
        data = pickle.dumps(vcf_info)
        shared_info = shm.SharedMemory(create=True, size=len(data))
        shared_info.buf[:len(data)] = data
        mem_vcf_info = (shared_info.name, shared_info.size)
        job = phab.PhabJob("fake", mem_vcf_info)
        self.assertTrue(phab.status_marker(1, {}, "", job) ==
                        "ERROR: 'str' object is not callable", "PhabJob")
        phab.cleanup_shared_memory(shared_info)


TEST_VCF_HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000000>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
"""
TEST_REFERENCE = "repo_utils/test_files/references/reference.fa"


def write_indexed_vcf(records, samples):
    """
    Write records (lists of the VCF columns, from CHROM to the samples' GT) under TEST_VCF_HEADER
    to a bgzipped, indexed temporary VCF and return its path
    """
    fn = truvari.make_temp_filename(suffix=".vcf")
    with open(fn, 'w') as fout:
        fout.write(TEST_VCF_HEADER)
        fout.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                             + samples) + "\n")
        for record in records:
            fout.write("\t".join(str(column) for column in record) + "\n")
    return pysam.tabix_index(fn, preset="vcf", force=True)


def run_collapse(input_vcf, *options):
    """
    Run truvari collapse on input_vcf and return (kept record IDs, collapsed record IDs)
    """
    kept_fn = truvari.make_temp_filename(suffix=".vcf")
    collapsed_fn = truvari.make_temp_filename(suffix=".vcf")
    collapse_main(["-i", input_vcf, "-o", kept_fn, "-c", collapsed_fn, *options])
    with pysam.VariantFile(kept_fn) as kept, pysam.VariantFile(collapsed_fn) as collapsed:
        return [r.id for r in kept], [r.id for r in collapsed]


class TestDupToInsOverlap(unittest.TestCase):
    """
    --dup-to-ins sets a resolved DUP's end to start + 1, so --pctovl must use the DUP's original
    interval; otherwise overlapping DUPs have no overlap and never collapse.
    """

    def make_vcf(self):
        with pysam.FastaFile(TEST_REFERENCE) as fasta:
            records = []
            for name, start in (("dup1", 200000), ("dup2", 200100), ("dup3", 201200)):
                records.append(["chr20", start, name, fasta.fetch("chr20", start - 1, start), "<DUP>", 60,
                                "PASS", f"SVTYPE=DUP;SVLEN=1000;END={start + 1000}", "GT", "0/1"])
        return write_indexed_vcf(records, ["sample"])

    def test_recovl_uses_original_interval(self):
        params = truvari.VariantParams(dup_to_ins=True)
        with pysam.FastaFile(TEST_REFERENCE) as fasta:
            dup1, dup2, dup3 = list(truvari.VariantFile(
                self.make_vcf(), params=params))
            for entry in (dup1, dup2, dup3):
                self.assertTrue(entry.resolve(fasta),
                                f"Couldn't resolve {entry}")
        self.assertAlmostEqual(dup1.recovl(dup2), 0.9, places=3)
        self.assertEqual(dup1.recovl(dup3), 0)

    def test_overlapping_dups_collapsed(self):
        kept, collapsed = run_collapse(self.make_vcf(), "-f", TEST_REFERENCE, "--dup-to-ins", "--pctovl", "0.1",
                                       "--pctseq", "0", "--refdist", "2000")
        self.assertEqual(collapsed, ["dup2"])
        self.assertEqual(kept, ["dup1", "dup3"])


FakePoolJob = namedtuple("FakePoolJob", "name")


class TestCollapseGtAddBestMatchesFirst(unittest.TestCase):
    """
    With --gt all, a sample can join a cluster with only one call. Sample B has a nested 230 bp DEL
    and a 360 bp DEL nearly identical to sample A's 352 bp DEL (the cluster's first call). truvari
    scans smaller variants first, so by default B's 230 bp DEL joins and blocks B's 360 bp DEL;
    with new gt-add-best-matches-first, B's 360 bp DEL joins instead.
    """

    def make_vcf(self):
        return write_indexed_vcf([
            ["chr20", 100000, "a_del352", "N", "<DEL>", 60, "PASS", "SVTYPE=DEL;SVLEN=-352;END=100352",
             "GT", "0/1", "./."],
            ["chr20", 100005, "b_del360", "N", "<DEL>", 60, "PASS", "SVTYPE=DEL;SVLEN=-360;END=100365",
             "GT", "./.", "0/1"],
            ["chr20", 100060, "b_del230", "N", "<DEL>", 60, "PASS", "SVTYPE=DEL;SVLEN=-230;END=100290",
             "GT", "./.", "0/1"],
        ], ["A", "B"])

    def test_best_match_first(self):
        kept, collapsed = run_collapse(self.make_vcf(), "--gt", "all", "--pctseq", "0", "--pctsize", "0.5",
                                       "--pctovl", "0.1")
        self.assertEqual(collapsed, ["b_del360"])
        self.assertEqual(sorted(kept), ["a_del352", "b_del230"])


FakePoolJob = namedtuple("FakePoolJob", "name")


def _job_that_may_die(job):
    """
    Return the job's name, except "dies", which exits like an OOM-killed worker
    """
    if job.name == "dies":
        os._exit(1)
    return job.name + "\n"


def _job_that_raises(job):
    """
    Return the job's name, except "raises", which raises like a failing aligner
    """
    if job.name == "raises":
        raise ValueError("aligner failed")
    return job.name + "\n"


class TestMonitoredPool(unittest.TestCase):
    def test_survives_dead_worker(self):
        """
        A worker dying mid-task must not stall the other jobs. Without monitoring this hangs,
        so the test fails by timing out
        """
        jobs = [FakePoolJob(n) for n in ("a", "dies", "b", "c")]
        collected = []
        failures = []
        finished = threading.Event()

        def consume():
            try:
                for result in phab.monitored_pool(_job_that_may_die, jobs, 2, failures=failures):
                    collected.append(result)
            finally:
                finished.set()

        # A 1 s window instead of 5 keeps the test quick
        with patch.object(phab, "MONITOR_FAIL_AFTER", 1):
            worker = threading.Thread(target=consume, daemon=True)
            worker.start()
            self.assertTrue(finished.wait(120),
                            "monitored_pool did not return after a worker died")
        self.assertEqual(sorted(collected), ["a\n", "b\n", "c\n"],
                         "every surviving job should still be yielded")
        self.assertEqual(failures, ["dies"],
                         "the lost job should be reported as failed")

    def test_reports_raising_job(self):
        """A job that raises is reported in failures, and the others still yield"""
        jobs = [FakePoolJob(n) for n in ("a", "raises", "b")]
        failures = []
        got = sorted(phab.monitored_pool(_job_that_raises, jobs, 2,
                                         failures=failures))
        self.assertEqual(got, ["a\n", "b\n"])
        self.assertEqual(failures, ["raises"])


class TestRefinedStratify(unittest.TestCase):
    """
    A region phab could not harmonize must keep its unrefined counts
    """

    @staticmethod
    def _regions():
        return pd.DataFrame({
            "chrom": ["chr1", "chr1", "chr2"],
            "start": [100, 500, 100],
            "end": [200, 600, 200],
            "in_tpbase": [1, 3, 5],
            "in_tp": [1, 3, 5],
            "in_fn": [2, 4, 6],
            "in_fp": [2, 4, 6],
            "refined": [True, True, False],
        })

    @staticmethod
    def _zero_counts(*_args, **_kwargs):
        """phab emitted nothing for either refined region"""
        return pd.DataFrame({"tpbase": [0, 0], "tp": [0, 0], "fn": [0, 0], "fp": [0, 0]})

    def test_failed_region_keeps_unrefined_counts(self):
        """The failed region's variants must stay in the comparison."""
        coords = [["chr1", 100, 200], ["chr1", 500, 600]]
        with patch("truvari.benchdir_count_entries", self._zero_counts):
            got = refine_mod.refined_stratify(
                "unused", coords, self._regions(), 1,
                failed_regions=["chr1:100-200"])

        failed = got.iloc[0]
        self.assertFalse(failed["refined"],
                         "a failed region is not a refined region")
        for col in ("tpbase", "tp", "fn", "fp"):
            self.assertEqual(failed[f"out_{col}"], failed[f"in_{col}"],
                             f"failed region lost its {col}")

        # The region phab did handle still takes phab's counts, zeros included.
        self.assertTrue(got.iloc[1]["refined"])
        self.assertEqual(got.iloc[1]["out_fn"], 0)

    def test_no_failures_is_unchanged(self):
        """Without failures the counts come from phab, as before."""
        coords = [["chr1", 100, 200], ["chr1", 500, 600]]
        with patch("truvari.benchdir_count_entries", self._zero_counts):
            got = refine_mod.refined_stratify(
                "unused", coords, self._regions(), 1)
        self.assertEqual(list(got["refined"]), [True, True, False])
        self.assertEqual(list(got["out_fn"]), [0, 0, 6])

    def test_merged_name_demotes_every_row_it_covers(self):
        """phab merges overlapping intervals before naming them, so one name can span rows."""
        regions = self._regions()
        mask = refine_mod.unrefinable_mask(regions, ["chr1:150-550"])
        self.assertEqual(list(mask), [True, True, False])

    def test_mask_is_chromosome_aware(self):
        """A failed name only demotes rows on its own chromosome"""
        regions = self._regions()
        mask = refine_mod.unrefinable_mask(regions, ["chr2:100-200"])
        self.assertEqual(list(mask), [False, False, True])


class TestVcf2df(unittest.TestCase):
    """
    vcf2df on bench directories
    """

    def test_bench_dir_mixed_number(self):
        """
        Base and comp declare SVLEN with a different Number (#321)
        """
        rec = "chr1\t{}\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-100;END={}\tGT\t0/1\n"
        with tempfile.TemporaryDirectory() as tmp:
            for name, num, pos in [("tp-base", "1", 1000), ("fn", "1", 3000),
                                   ("tp-comp", ".", 1000), ("fp", ".", 5000)]:
                vcf = os.path.join(tmp, f"{name}.vcf")
                with open(vcf, 'w') as fout:
                    fout.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
                               '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
                               f'##INFO=<ID=SVLEN,Number={num},Type=Integer,Description="l">\n'
                               '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
                               '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
                    fout.write(rec.format(pos, pos + 100))
                pysam.tabix_index(vcf, preset="vcf")
            df = bench_dir_to_df(tmp, True, False)
            self.assertEqual([tuple(x) for x in df["SVLEN"]], [(-100,)] * 4)
            out = os.path.join(tmp, "out.pq")
            df.to_parquet(out)
            self.assertEqual(
                [list(x) for x in pd.read_parquet(out)["SVLEN"]], [[-100]] * 4)


class TestCollapseBndSizeSubChunking(unittest.TestCase):
    """
    collapse sub-chunks chunks of 100+ variants by size. BNDs all have size 0, so they must be kept
    in one sub-chunk; otherwise each is alone and none are collapsed.
    """
    N_BNDS = 110

    def make_vcf(self, n_dels=0):
        records = [["chr20", 10000 + i % 50, f"bnd{i}", "N", "N[chr20:50000[", 60, "PASS", "SVTYPE=BND",
                    "GT", "0/1"] for i in range(self.N_BNDS)]
        records += [["chr20", 10010 + i, f"del{i}", "N", "<DEL>", 60, "PASS",
                     f"SVTYPE=DEL;SVLEN=-{100 * (i + 1)};END={10010 + i + 100 * (i + 1)}", "GT", "0/1"]
                    for i in range(n_dels)]
        return write_indexed_vcf(sorted(records, key=lambda r: r[1]), ["sample"])

    def test_bnds_kept_in_one_sub_chunk(self):
        params = truvari.VariantParams()
        entries = list(truvari.VariantFile(self.make_vcf(n_dels=5), params=params))
        sub_chunks = [chunk['base'] for chunk, _ in
                      truvari.collapse.tree_size_chunker(params, [({'base': entries, '__filtered': []}, 1)])]
        bnd_sub_chunks = [chunk for chunk in sub_chunks if any(entry.is_bnd() for entry in chunk)]
        self.assertEqual(len(bnd_sub_chunks), 1, "BNDs were split across sub-chunks")
        self.assertEqual(sum(entry.is_bnd() for entry in bnd_sub_chunks[0]), self.N_BNDS)
        self.assertEqual(sum(len(chunk) for chunk in sub_chunks), self.N_BNDS + 5, "Variants lost")

    def test_bnds_in_large_chunk_collapsed(self):
        kept, collapsed = run_collapse(self.make_vcf())
        self.assertEqual(len(kept), 1, f"Expected 1 kept BND, got {len(kept)}")
        self.assertEqual(len(collapsed), self.N_BNDS - 1)

class TestCollapseSubChunking(unittest.TestCase):
    """
    collapse sub-chunking
    """

    def test_pctsize_one_subchunks(self):
        """
        With --pctsize 1 the size sub-chunks are zero-width and must still merge (#308)
        """
        rec = "chr1\t1000\tv{}\tACGTACGTACGT\tA\t.\tPASS\t.\tGT\t{}\n"
        with tempfile.TemporaryDirectory() as tmp:
            vcf = os.path.join(tmp, "in.vcf")
            with open(vcf, 'w') as fout:
                fout.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
                           '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n")
                fout.write(rec.format(1, "0/1\t./."))
                fout.write(rec.format(2, "./.\t0/1"))
            vcf = pysam.tabix_index(vcf, preset="vcf")
            out = os.path.join(tmp, "out.vcf")
            removed = os.path.join(tmp, "removed.vcf")
            os.environ["COLLAP_SUB"] = "1"
            try:
                collapse_main(["-i", vcf, "-o", out, "-c", removed, "-s", "0", "-P", "1"])
            finally:
                del os.environ["COLLAP_SUB"]
            with pysam.VariantFile(out) as fh:
                kept = list(fh)
            self.assertEqual(len(kept), 1)
            self.assertEqual([kept[0].samples[s]["GT"] for s in ("S1", "S2")], [(0, 1), (0, 1)])


class FakeVCFI():
    def __init__(self):
        pass

    def get_haplotypes(self, _):
        return "A"


if __name__ == "__main__":
    unittest.main()
