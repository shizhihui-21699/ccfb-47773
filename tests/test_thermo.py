import unittest

from multiplex_pcr.thermo import (
    gc_content,
    max_homopolymer_run,
    tm_nearest_neighbor,
    wallace_tm,
)


class TestThermo(unittest.TestCase):
    def test_gc_content(self):
        self.assertAlmostEqual(gc_content("ACGT"), 0.5)
        self.assertAlmostEqual(gc_content("GGCC"), 1.0)
        self.assertEqual(gc_content("AAAA"), 0.0)

    def test_wallace(self):
        self.assertEqual(wallace_tm("ACGT"), 12.0)  # 2GC*4 + 2AT*2

    def test_nn_tm_ordering(self):
        # GC 富集引物 Tm 应明显高于 AT 富集、等长引物
        tm_gc = tm_nearest_neighbor("GCGCGCGCGCGCGCGCGCGC")
        tm_at = tm_nearest_neighbor("ATATATATATATATATATAT")
        self.assertGreater(tm_gc, tm_at)
        self.assertGreater(tm_gc - tm_at, 20.0)

    def test_nn_tm_concentration_effect(self):
        seq = "ACGTACGTACGTACGTACGT"
        high = tm_nearest_neighbor(seq, primer_conc=1e-6)
        low = tm_nearest_neighbor(seq, primer_conc=1e-10)
        self.assertGreater(high, low)  # 浓度越低 Tm 越低

    def test_homopolymer(self):
        self.assertEqual(max_homopolymer_run("AAACGT"), 3)
        self.assertEqual(max_homopolymer_run("GGGGG"), 5)
        self.assertEqual(max_homopolymer_run(""), 0)


if __name__ == "__main__":
    unittest.main()
