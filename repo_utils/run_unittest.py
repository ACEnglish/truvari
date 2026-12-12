"""
One off unittests
"""
import os
import sys
import tempfile
import unittest

from collections import defaultdict
from intervaltree import IntervalTree
import pandas as pd
import pysam

# Use the current truvari, not any installed libraries
sys.path.insert(0, os.getcwd())
import truvari
from truvari import phab
from truvari.region_vcf_iter import region_filter_stream, region_filter_fetch
from truvari.collapse import collapse_main
from truvari.vcf2df import bench_dir_to_df

# Assume we're running in truvari root directory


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

        d = {'O':'A', 'ref_':'A'}
        self.assertTrue(phab.deduplicate_haps(d)[0] == {'ref_':'A'}, "Phab dedup failed")

        import pickle
        import multiprocessing.shared_memory as shm
        vcf_info = FakeVCFI()
        data = pickle.dumps(vcf_info)
        shared_info = shm.SharedMemory(create=True, size=len(data))
        shared_info.buf[:len(data)] = data
        mem_vcf_info = (shared_info.name, shared_info.size)
        job = phab.PhabJob("fake", mem_vcf_info)
        self.assertTrue(phab.status_marker(1, {}, "", job) == "ERROR: 'str' object is not callable", "PhabJob")
        phab.cleanup_shared_memory(shared_info)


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
            self.assertEqual([list(x) for x in pd.read_parquet(out)["SVLEN"]], [[-100]] * 4)


class TestCollapse(unittest.TestCase):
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
