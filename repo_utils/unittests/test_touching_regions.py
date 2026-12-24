import unittest
import pysam
from intervaltree import IntervalTree
import truvari
from truvari.region_vcf_iter import region_filter_fetch, region_filter_stream

TEST_VCF_HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000000>
##contig=<ID=chr21,length=1000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample
"""


def write_indexed_vcf(alleles):
    """
    Write (position, REF, ALT) records to a bgzipped, indexed temporary VCF and return its path
    """
    fn = truvari.make_temp_filename(suffix=".vcf")
    with open(fn, 'w') as fout:
        fout.write(TEST_VCF_HEADER)
        for idx, (pos, ref, alt) in enumerate(alleles):
            fout.write(f"chr20\t{pos}\tvar{idx}\t{ref}\t{alt}\t60\tPASS\t.\tGT\t0/1\n")
    return pysam.tabix_index(fn, preset="vcf", force=True)


class TestTouchingRegions(unittest.TestCase):
    """
    Streaming must find the variants on the edges of regions which touch but don't overlap,
    as fetching does, and report each variant once
    """
    REGIONS = {
        "touching": [(0, 10), (10, 20), (20, 30), (30, 40)],
        "gap of one": [(0, 10), (11, 20), (21, 30), (31, 40)],
        "single bases": [(10, 11), (11, 12), (12, 13), (14, 15)],
    }

    def test_stream_matches_fetch(self):
        # A SNP at every base, and replacements with an anchor base which fill (10, 20) and (20, 30)
        alleles = [(pos, "A", "C") for pos in range(1, 46)]
        alleles += [(10, "A" * 11, "ACC"), (20, "A" * 11, "ACC")]
        vcf_fn = write_indexed_vcf(sorted(alleles))
        everything = [entry.id for entry in truvari.VariantFile(vcf_fn)]
        for name, regions in self.REGIONS.items():
            with self.subTest(regions=name):
                tree = {"chr20": IntervalTree.from_tuples(
                    (start, end + 1) for start, end in regions)}
                fetched, streamed = (
                    sorted((entry.id, intv.begin) for entry, (_, intv) in
                           method(truvari.VariantFile(vcf_fn), tree, with_region=True))
                    for method in (region_filter_fetch, region_filter_stream))
                self.assertEqual(streamed, fetched)

                within = [entry_id for entry_id, _ in streamed]
                self.assertEqual(len(within), len(set(within)))
                outside = [entry.id for entry in
                           region_filter_stream(truvari.VariantFile(vcf_fn), tree, inside=False)]
                self.assertEqual(outside, [_ for _ in everything if _ not in within])

    def test_count_entries(self):
        # Over a thousand regions are streamed
        vcf_fn = write_indexed_vcf([(pos, "A", "C") for pos in range(1, 12001, 4)])
        regions = [(start, start + 10) for start in range(0, 12000, 10)]
        chroms = ["chr20"] * len(regions)
        counts = truvari.count_entries(vcf_fn, chroms, regions, True)
        self.assertEqual(len(counts), len(regions))
        self.assertEqual((set(counts[::2]), set(counts[1::2])), ({3}, {2}))
        self.assertEqual(truvari.count_entries(vcf_fn, chroms, regions, False), [0])
        self.assertEqual(truvari.count_entries(vcf_fn, chroms[:1], regions[:1], False), [2997])
        # The variants' chromosome has no regions
        self.assertEqual(truvari.count_entries(vcf_fn, ["chr21"], regions[:1], False), [3000])
