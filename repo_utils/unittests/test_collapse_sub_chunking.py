import os
import tempfile
import unittest

import pysam
from truvari.collapse import collapse_main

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
