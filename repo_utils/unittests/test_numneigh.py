"""
Tests for truvari anno numneigh
"""
import os
import tempfile
import unittest

import truvari
from truvari.annotations.numneigh import NeighAnno

class TestNumNeigh(unittest.TestCase):
    """
    anno numneigh
    """

    def test_long_variant(self):
        """
        Calls inside of a long call are only neighbors if they are within refdist
        """
        # (start, end) of a 100kb DEL with three small DELs inside, and one after it
        calls = [(10000, 110000), (20000, 20100), (50000, 50100), (50500, 50600), (200000, 200100)]
        with tempfile.TemporaryDirectory() as tmp:
            in_vcf = os.path.join(tmp, "in.vcf")
            out_vcf = os.path.join(tmp, "out.vcf")
            with open(in_vcf, 'w') as fout:
                fout.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n"
                           '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">\n'
                           '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">\n'
                           '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                for start, end in calls:
                    fout.write(f"chr1\t{start}\t.\tN\t<DEL>\t.\tPASS\t"
                               f"SVTYPE=DEL;SVLEN={start - end};END={end}\n")
            anno = NeighAnno(in_vcf, out_vcf)
            anno.run()
            anno.out_vcf.close()
            entries = list(truvari.VariantFile(out_vcf))
        self.assertEqual([_.info["NumNeighbors"] for _ in entries], [3, 1, 2, 2, 0])
        self.assertEqual([_.info["NeighId"] for _ in entries], [0, 0, 0, 0, 1])
