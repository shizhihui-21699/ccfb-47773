import unittest

from multiplex_pcr.dimer import hairpin, heterodimer
from multiplex_pcr.models import Primer


def _p(seq: str, tid: str = "t", strand: str = "+", start: int = 0) -> Primer:
    return Primer(seq, strand, start, start + len(seq), 60.0, 0.5, tid)


class TestDimer(unittest.TestCase):
    def test_perfect_reverse_complement(self):
        # 两条互为反向互补的 20mer：全长 20bp 配对，3' 端连续 20
        a = "AAAATTTTGGGGCCCCAAAA"
        from multiplex_pcr.models import reverse_complement
        b = reverse_complement(a)
        three, total = heterodimer(a, b)
        self.assertEqual(total, 20)
        self.assertEqual(three, 20)

    def test_three_prime_run_only(self):
        # 仅 3' 端最后 3 个碱基反向互补，其余位置全部错配。
        # a 3' 末端 = AGC，其反向互补为 GCT，故 b 的 3' 末端必须是 GCT
        a = "AAAAAAAAAAAAAAAAAAAGC"
        b = "TTTTTTTTTTTTTTTTTTGCT"
        three, total = heterodimer(a, b)
        self.assertGreaterEqual(three, 3)
        # 除末端 3bp 外，A 与 T 也会在错位中产生配对，故 total >= 3
        self.assertGreaterEqual(total, 3)

    def test_no_complement(self):
        three, total = heterodimer("AAAAAAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAAAAAA")
        # A-A 不配对（允许 G-T 摆动也无济于事）
        self.assertEqual(total, 0)
        self.assertEqual(three, 0)

    def test_wobble_gt(self):
        # G-T 摆动：严格模式不配对，摆动模式配对
        a = "G" * 10 + "TTTTTTTTTT"
        b = "T" * 10 + "GGGGGGGGGG"
        _, total_wobble = heterodimer(a, b, allow_wobble=True)
        _, total_strict = heterodimer(a, b, allow_wobble=False)
        self.assertGreater(total_wobble, total_strict)

    def test_self_dimer_via_primer(self):
        from multiplex_pcr.dimer import check_self_dimer
        # 回文序列自身可形成强二聚体
        pal = "GAATTCGAATTCGAATTC"
        r = check_self_dimer(_p(pal))
        self.assertGreater(r.max_matches, 0)

    def test_hairpin(self):
        # 两端互补形成 8bp 茎，中间 4 碱基环
        hp = "GCGATCGC" + "TTTT" + "GCGATCGC"
        stem = hairpin(hp, loop_min=3, stem_min=3)
        self.assertGreaterEqual(stem, 3)
        self.assertEqual(hairpin("AAAAAAAAAAAAAAA", stem_min=3), 0)

    def test_shift_geometry_symmetry(self):
        # 交换两条引物，结果应一致
        a = "ACGTACGTACGTACGTACGT"
        b = "TGCATGCATGCATGCATGCA"
        r1 = heterodimer(a, b)
        r2 = heterodimer(b, a)
        self.assertEqual(r1, r2)


if __name__ == "__main__":
    unittest.main()
