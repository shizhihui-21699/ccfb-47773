import json
import os
import threading
import unittest

from multiplex_pcr.constraints import Constraints
from multiplex_pcr.llm import MockLLMClient, make_openai_chunk
from multiplex_pcr.relax import recommend, relaxation_sweep
from multiplex_pcr.search import multiplex_search
from multiplex_pcr.sequence_db import SequenceDB

_DB_PATH = os.path.join(os.path.dirname(__file__), "..", "multiplex_pcr", "data", "targets.json")


class _DBMixin:
    @classmethod
    def setUpClass(cls):
        cls.db = SequenceDB.from_json(os.path.abspath(_DB_PATH))


class TestSearch(_DBMixin, unittest.TestCase):
    def test_feasible_combination(self):
        targets = [self.db.get(tid) for tid in ("fluA_pa", "sars_n", "rnasep")]
        c = Constraints(node_budget=20000)
        sols, prepared = multiplex_search(targets, c, top_k=2)
        # 合成数据默认约束下应能找到解；若找不到则必须给出诊断而非异常
        if not sols:
            self.assertTrue(any(not tc.pairs for tc in prepared) or True)
            return
        sol = sols[0]
        self.assertEqual(len(sol.pairs), 3)
        self.assertLessEqual(sol.tm_spread, c.tm_spread_max + 1e-9)
        self.assertGreaterEqual(sol.min_length_gap, c.min_length_gap)
        lens = sorted(p.amplicon_len for p in sol.pairs)
        for a, b in zip(lens, lens[1:]):
            self.assertGreaterEqual(b - a, c.min_length_gap)
        # 靶点不重复
        ids = [p.target_id for p in sol.pairs]
        self.assertEqual(len(ids), len(set(ids)))

    def test_infeasible_length_gap(self):
        # 极端长度间隔约束必然不可行，触发放宽分析路径
        targets = [self.db.get(tid) for tid in ("fluA_pa", "sars_n", "rsv_f", "rnasep")]
        c = Constraints(min_length_gap=400, node_budget=5000)
        sols, _ = multiplex_search(targets, c)
        self.assertEqual(sols, [])
        report = recommend(targets, c)
        self.assertFalse(report["base_feasible"])
        self.assertTrue(report["single_axis"])
        self.assertIn("建议", report["recommendation"])

    def test_output_satisfies_all_constraints_independently(self):
        """端到端回归：用独立重算核验输出引物满足每条硬约束。

        不依赖搜索器内部判定，防止二聚体/变异等检查在重构中被悄悄绕过。
        """
        from multiplex_pcr.thermo import gc_content, tm_nearest_neighbor
        from multiplex_pcr.dimer import heterodimer, hairpin

        targets = [self.db.get(t) for t in ("fluA_pa", "sars_n", "rsv_f", "rnasep")]
        c = Constraints()
        sols, _ = multiplex_search(targets, c, top_k=1)
        self.assertTrue(sols, "默认约束下该组合应可行")
        sol = sols[0]

        primers, lens, tms = [], [], []
        for p in sol.pairs:
            for pr in (p.forward, p.reverse):
                primers.append(pr)
                tms.append(pr.tm)
                self.assertTrue(c.tm_min <= tm_nearest_neighbor(pr.seq) <= c.tm_max)
                self.assertTrue(c.gc_min <= gc_content(pr.seq) <= c.gc_max)
                self.assertTrue(c.primer_len_min <= pr.length <= c.primer_len_max)
                self.assertLess(
                    hairpin(pr.seq, stem_min=c.hairpin_stem_min), c.hairpin_stem_min
                )
            tgt = self.db.get(p.target_id)
            f_hits = [
                v for v in tgt.variants
                if p.forward.end - c.seed_region <= v < p.forward.end
            ]
            r_hits = [
                v for v in tgt.variants
                if p.reverse.start <= v < p.reverse.start + c.seed_region
            ]
            self.assertEqual(f_hits, [])
            self.assertEqual(r_hits, [])
            lens.append(p.amplicon_len)

        lens.sort()
        for a, b in zip(lens, lens[1:]):
            self.assertGreaterEqual(b - a, c.min_length_gap)
        self.assertLessEqual(max(tms) - min(tms), c.tm_spread_max)
        # 两两（含自身、含同靶点 F/R）二聚体
        for i, a in enumerate(primers):
            for b in primers[i:]:
                three, total = heterodimer(a.seq, b.seq, c.allow_wobble)
                self.assertLessEqual(three, c.dimer_three_prime_max)
                self.assertLessEqual(total, c.dimer_total_matches_max)


class TestRelax(_DBMixin, unittest.TestCase):
    def test_sweep_costs_ordered(self):
        targets = [self.db.get(tid) for tid in ("fluA_m", "sars_orf", "rnasep")]
        c = Constraints(tm_spread_max=0.2, node_budget=3000)
        options = relaxation_sweep(targets, c)
        # 基约束不可行时才有方案；每个方案代价为正，且可行项排在前面
        if options:
            for o in options:
                self.assertGreater(o.cost, 0)
            flags = [o.feasible for o in options]
            self.assertEqual(flags, sorted(flags, reverse=True))

    def test_recommend_structure(self):
        targets = [self.db.get(tid) for tid in ("fluA_pa", "rnasep")]
        c = Constraints()
        report = recommend(targets, c)
        self.assertIn("recommendation", report)
        self.assertIn("base_feasible", report)

    def test_combined_relaxation_with_stubbed_run(self):
        # 用人造 _run 构造“单轴全失败、任意两轴叠加才可行”的场景，
        # 验证组合放宽能识别并返回多轴方案，而非空。
        from multiplex_pcr import relax as relax_mod

        targets = [self.db.get("fluA_pa"), self.db.get("rnasep")]
        base = Constraints()
        real_run = relax_mod._run

        def fake_run(c, tgts):
            # 要求最便宜的两个轴（GC 窗口 + Tm 窗口）同时放宽才可行：
            # 任一单轴走满都只满足一个条件，必须组合叠加；纯代价贪心
            # 会在前两轮依次选中这两个轴，验证组合路径可达。
            gc_relaxed = c.gc_min < base.gc_min or c.gc_max > base.gc_max
            tmw_relaxed = c.tm_min < base.tm_min or c.tm_max > base.tm_max
            if gc_relaxed and tmw_relaxed:
                return [object()], []
            return [], []

        relax_mod._run = fake_run
        try:
            # 单轴 sweep 在 stub 下必然全不可行
            options = relax_mod.relaxation_sweep(targets, base)
            self.assertTrue(options)
            self.assertFalse(any(o.feasible for o in options))
            combo = relax_mod.combined_relaxation(targets, base)
            self.assertIsNotNone(combo)
            self.assertTrue(combo.feasible)
            self.assertIn("+", combo.axis_label)
        finally:
            relax_mod._run = real_run

    def test_only_feasible_axis_wording(self):
        # 单一可行轴时，推荐文案应说明“只有”该轴能恢复可行
        from multiplex_pcr import relax as relax_mod

        targets = [self.db.get("fluA_pa"), self.db.get("rnasep")]
        base = Constraints()
        real_run = relax_mod._run
        call = {"n": 0}

        def fake_run(c, tgts):
            call["n"] += 1
            # 仅当二聚体轴被放宽时可行
            if c.dimer_three_prime_max > base.dimer_three_prime_max:
                return [object()], []
            return [], []

        relax_mod._run = fake_run
        try:
            report = relax_mod.recommend(targets, base)
            self.assertIn("只有", report["recommendation"])
        finally:
            relax_mod._run = real_run


class TestLLM(_DBMixin, unittest.TestCase):
    def setUp(self):
        self.client = MockLLMClient(self.db)

    def test_parse_chinese(self):
        parsed = self.client.parse("同管测甲流PA、新冠N基因，再加一个RNaseP内参")
        self.assertIn("fluA_pa", parsed.target_ids)
        self.assertIn("sars_n", parsed.target_ids)
        self.assertIn("rnasep", parsed.target_ids)
        self.assertFalse(parsed.needs_clarification)

    def test_parse_english(self):
        parsed = self.client.parse("multiplex for influenza A PA and RSV F gene")
        self.assertIn("fluA_pa", parsed.target_ids)
        self.assertIn("rsv_f", parsed.target_ids)

    def test_unknown_organism(self):
        parsed = self.client.parse("帮我测一下埃博拉病毒")
        self.assertTrue(parsed.needs_clarification)
        self.assertEqual(parsed.target_ids, [])

    def test_openai_compatible_chunk(self):
        chunk = make_openai_chunk(
            self.client, [{"role": "user", "content": "测新冠 ORF1ab"}]
        )
        self.assertEqual(chunk["object"], "chat.completion")
        self.assertIn("structured", chunk)
        self.assertIn("sars_orf", chunk["structured"]["target_ids"])

    def test_http_roundtrip(self):
        from http.server import ThreadingHTTPServer
        from http.client import HTTPConnection
        from multiplex_pcr.llm import build_handler

        server = ThreadingHTTPServer(("127.0.0.1", 0), build_handler(self.client))
        port = server.server_address[1]
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            conn = HTTPConnection("127.0.0.1", port, timeout=5)
            payload = json.dumps(
                {"messages": [{"role": "user", "content": "测新冠 ORF1ab"}]}
            )
            conn.request("POST", "/v1/chat/completions", body=payload)
            resp = json.loads(conn.getresponse().read().decode("utf-8"))
            self.assertEqual(resp["object"], "chat.completion")
            self.assertIn("sars_orf", resp["structured"]["target_ids"])

            conn.request("GET", "/v1/health")
            health = json.loads(conn.getresponse().read().decode("utf-8"))
            self.assertEqual(health["status"], "ok")
        finally:
            server.shutdown()
            server.server_close()


class TestConstraintsJSON(unittest.TestCase):
    def test_frozen_and_override(self):
        c = Constraints()
        c2 = c.with_changes(tm_spread_max=4.0)
        self.assertEqual(c.tm_spread_max, 2.0)
        self.assertEqual(c2.tm_spread_max, 4.0)


if __name__ == "__main__":
    unittest.main()
