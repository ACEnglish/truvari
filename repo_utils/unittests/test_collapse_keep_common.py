import unittest

from .test_collapse_gt_add_best_matches_first import run_collapse, write_indexed_vcf


class TestCollapseKeepCommon(unittest.TestCase):
    """
    --keep common must keep the call with the most ALT alleles
    """

    def test_missing_genotypes(self):
        """
        bcftools merge writes ./. for samples without the call, so calls differ in their number of genotyped alleles
        """
        for rare_gt in ("0/1", "1/1"):
            with self.subTest(rare_gt=rare_gt):
                vcf = write_indexed_vcf([
                    ["chr20", 100000, "rare", "N", "<DEL>", 60, "PASS", "SVTYPE=DEL;SVLEN=-500;END=100500",
                     "GT", rare_gt, "./.", "./.", "./."],
                    ["chr20", 100005, "common", "N", "<DEL>", 60, "PASS", "SVTYPE=DEL;SVLEN=-500;END=100505",
                     "GT", "./.", "0/1", "0/1", "0/1"],
                ], ["A", "B", "C", "D"])
                self.assertEqual(run_collapse(vcf, "--keep", "common"), (["common"], ["rare"]))
