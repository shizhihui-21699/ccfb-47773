import random
import unittest

from multiplex_pcr.constraints import Constraints
from multiplex_pcr.candidates import enumerate_pairs
from multiplex_pcr.models import Target


def _random_seq(length: int, seed: int) -> str:
    rng = random.Random(seed)
    # GC ~48%，与真实演示夹具同分布
    weights = (0.27, 0.23, 0.23, 0.27)
    out = []
    for _ in range(length):
        r = rng.random()
        acc = 0.0
        for base, w in zip("ACGT", weights):
            acc += w
            if r <= acc:
                out.append(base)
                break
        else:
            out.append("A")
    return "".join(out)


class TestCandidates(unittest.TestCase):
    def setUp(self):
        self.seq = _random_seq(400, seed=424242)
        self.c = Constraints(
            tm_min=52.0, tm_max=68.0,
            gc_min=0.25, gc_max=0.75,
            amplicon_min=60, amplicon_max=260,
            per_target_beam=20, node_budget=5000,
        )

    def test_pairs_basic(self):
        target = Target("t1", "测试病原", "X", self.seq, ())
        pairs, stats = enumerate_pairs(target, self.c)
        self.assertGreater(len(pairs), 0)
        p = pairs[0]
        self.assertEqual(p.forward.strand, "+")
        self.assertEqual(p.reverse.strand, "-")
        self.assertGreaterEqual(p.amplicon_len, self.c.amplicon_min)
        self.assertLessEqual(p.amplicon_len, self.c.amplicon_max)
        # 坐标自洽：扩增子序列与参考序列对应片段一致
        self.assertEqual(p.amplicon_seq, self.seq[p.amplicon_start:p.amplicon_end])
        self.assertIn(p.forward.seq, self.seq)
        # 正、反向引物几何不重叠
        self.assertLessEqual(p.forward.end, p.reverse.start)

    def test_variant_seed_protection(self):
        n = len(self.seq)
        # 密集变异：每 3bp 一个，种子区几乎必踩
        variants = tuple(range(20, n - 20, 3))
        target = Target("t1", "测试病原", "X", self.seq, variants)
        pairs, _ = enumerate_pairs(target, self.c)
        for p in pairs:
            f_hits = [
                v for v in variants
                if p.forward.end - self.c.seed_region <= v < p.forward.end
            ]
            r_hits = [
                v for v in variants
                if p.reverse.start <= v < p.reverse.start + self.c.seed_region
            ]
            self.assertEqual(f_hits, [])
            self.assertEqual(r_hits, [])

    def test_tight_tm_yields_fewer(self):
        target = Target("t1", "测试病原", "X", self.seq, ())
        # per_target_beam=0 表示不截断，比较真实候选数量
        wide_c = self.c.with_changes(per_target_beam=0)
        tight_c = wide_c.with_changes(tm_min=58.0, tm_max=59.0)
        wide = enumerate_pairs(target, wide_c)[0]
        narrow = enumerate_pairs(target, tight_c)[0]
        self.assertLess(len(narrow), len(wide))
        self.assertGreater(len(wide), 0)


if __name__ == "__main__":
    unittest.main()
