import os
import tempfile
import unittest

import pysam
import pandas as pd
from truvari.vcf2df import bench_dir_to_df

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
