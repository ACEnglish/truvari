import unittest
import pysam
import truvari
from truvari.collapse import collapse_main

TEST_VCF_HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000000>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
"""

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


