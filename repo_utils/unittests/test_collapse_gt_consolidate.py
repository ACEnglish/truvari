"""
Tests for the genotypes written by truvari collapse --gt
"""
import os
import tempfile
import unittest

import pysam
import truvari
from truvari.collapse import collapse_main

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=1000000>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">
##INFO=<ID=END,Number=1,Type=Integer,Description="e">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">
"""

class TestCollapseGtConsolidate(unittest.TestCase):
    """
    The kept call must have the genotypes of the calls collapsed into it
    """

    def collapse(self, gt_mode, *calls):
        """
        Collapse three identical DELs, given their sample columns, with --gt
        Returns the sample columns of the kept call
        """
        with tempfile.TemporaryDirectory() as tmp:
            in_vcf = os.path.join(tmp, "in.vcf")
            out_vcf = os.path.join(tmp, "out.vcf")
            with open(in_vcf, 'w') as fout:
                n_samples = len(calls[0].split())
                fout.write(HEADER + "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                                               "FORMAT"] + [f"s{_}" for _ in range(n_samples)]) + "\n")
                for idx, samples in enumerate(calls):
                    fout.write(f"chr20\t10000\tcall{idx}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-300;END=10300\t"
                               "GT:GQ:AD\t" + "\t".join(samples.split()) + "\n")
            in_vcf = pysam.tabix_index(in_vcf, preset="vcf", force=True)
            collapse_main(["-i", in_vcf, "-o", out_vcf, "-c", os.path.join(tmp, "removed.vcf"),
                           "--gt", gt_mode, "--pctseq", "0"])
            entries = [str(_) for _ in truvari.VariantFile(out_vcf)]
        self.assertEqual(len(entries), 1)
        return " ".join(entries[0].strip().split('\t')[9:])

    def test_reference_genotypes(self):
        """
        Calls of samples which are 0/0 in the kept call aren't lost, e.g. joint calling or `bcftools merge -0`
        """
        for gt_mode in ["all", "het"]:
            result = self.collapse(gt_mode,
                                   "0/1:50:9,8 0/0:40:20,0 0/0:30:15,0 0/0:20:10,0",
                                   "0/0:45:19,0 0/1:60:7,7 0/0:31:15,0 0/0:21:10,0",
                                   "0/0:46:18,0 0/0:41:20,0 1|1:70:0,9 0/0:22:10,0")
            self.assertEqual(result, "0/1:50:9,8 0/1:60:7,7 1|1:70:0,9 0/0:20:10,0")

    def test_missing_genotypes(self):
        """
        Missing genotypes are filled with the call that's present before a reference homozygous
        """
        result = self.collapse("all",
                               "0/1:50:9,8 ./.:.:.,. ./.:.:.,. ./1:20:1,4 ./.:.:.,.",
                               "./.:.:.,. 0/0:40:20,0 0/0:30:15,0 0/0:21:10,0 ./.:.:.,.",
                               "./.:.:.,. 0|1:60:7,7 ./.:.:.,. ./.:.:.,. ./.:.:.,.")
        self.assertEqual(result, "0/1:50:9,8 0|1:60:7,7 0/0:30:15,0 ./1:20:1,4 ./.:.:.,.")
