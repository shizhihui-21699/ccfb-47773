"""命令行入口。

子命令：
  design   直接按 target_id 设计
  speak    模拟研发员口述，经假应答服务解析后设计
  relax    只跑放宽代价分析
  serve    启动假应答 HTTP 占位服务
"""
from __future__ import annotations

import argparse
import json
from typing import List, Sequence

from .constraints import Constraints
from .llm import MockLLMClient, run_http_server
from .relax import recommend
from .search import explain_empty, multiplex_search
from .sequence_db import SequenceDB


def _build_constraints(args: argparse.Namespace) -> Constraints:
    c = Constraints()
    overrides: dict = {}
    if args.constraints_json:
        overrides = json.loads(args.constraints_json)
    allowed = set(Constraints.__dataclass_fields__.keys())  # type: ignore[attr-defined]
    bad = [k for k in overrides if k not in allowed]
    if bad:
        raise SystemExit(f"未知约束字段: {bad}；可选: {sorted(allowed)}")
    return c.with_changes(**overrides)


def _print_header(title: str) -> None:
    print("\n" + "=" * 68)
    print(f" {title}")
    print("=" * 68)


def _print_candidate_stats(prepared) -> None:
    _print_header("各靶点候选统计")
    for tc in prepared:
        t = tc.target
        print(
            f"· {t.target_id:10s} {t.organism} {t.gene:8s} "
            f"候选引物对 {len(tc.pairs):3d}  "
            f"(正向窗口 {tc.stats.forward_windows} / 合格 {tc.stats.accepted_forward}, "
            f"反向窗口 {tc.stats.reverse_windows} / 合格 {tc.stats.accepted_reverse})"
        )
        top = sorted(tc.stats.reasons.items(), key=lambda kv: -kv[1])[:3]
        if top:
            print(f"    主要淘汰原因: " + "、".join(f"{r}×{n}" for r, n in top))


def _print_solution(sol, index: int) -> None:
    _print_header(f"可行组合 #{index}（总分 {sol.total_score:.2f}）")
    print(
        f"组内 Tm 极差 {sol.tm_spread:.2f}℃ | 最小扩增子间隔 {sol.min_length_gap}bp"
        + (" | ⚠ 节点预算耗尽，为近似最优" if sol.node_budget_exhausted else "")
    )
    print(f"{'靶点':10s} {'方向':4s} {'序列(5->3)':28s} {'坐标':12s} {'Tm':>6s} {'GC':>7s} 扩增子")
    for p in sol.pairs:
        f, r = p.forward, p.reverse
        print(
            f"{p.target_id:10s} {'F':4s} {f.seq:28s} "
            f"{f.start:4d}-{f.end:<5d} {f.tm:6.2f} {f.gc:6.1%} {p.amplicon_len}bp"
        )
        print(
            f"{'':10s} {'R':4s} {r.seq:28s} "
            f"{r.start:4d}-{r.end:<5d} {r.tm:6.2f} {r.gc:6.1%}"
        )
    if sol.dimer_violations:
        print("二聚体违规:")
        for d in sol.dimer_violations:
            print(f"  {d.pair_key} 3'互补 {d.max_three_prime_run}bp 总匹配 {d.max_matches}")


def _print_relax_report(report: dict) -> None:
    _print_header("放宽代价分析")
    if report.get("empty_targets"):
        print("无候选靶点诊断:")
        for item in report["empty_targets"]:
            reasons = "、".join(f"{r}×{n}" for r, n in item["top_rejections"])
            print(f"· {item['target_id']}（{item['organism']} {item['gene']}）: {reasons}")
    if report.get("single_axis"):
        print("\n单轴放宽方案（按代价排序）:")
        for o in report["single_axis"]:
            flag = "✓ 恢复可行" if o["feasible"] else "✗ 仍不可行"
            print(
                f"· {o['axis_label']:18s} {o['old']:>10s} → {o['new']:<10s} "
                f"代价 {o['cost']:5.1f}  {flag}"
            )
            print(f"    风险: {o['risk']}")
    if report.get("combined"):
        print(f"\n组合方案: {report['combined']['description']}（总代价 {report['combined']['cost']}）")
        print(f"风险: {report['combined']['risk']}")
    print(f"\n>>> 建议: {report['recommendation']}")


def cmd_design(args: argparse.Namespace) -> int:
    db = SequenceDB.from_json(args.db)
    targets = [db.get(tid) for tid in args.target_ids]
    c = _build_constraints(args)
    _print_header("约束条件")
    for line in c.summary_lines():
        print(f"· {line}")

    solutions, prepared = multiplex_search(targets, c, top_k=args.top_k)
    _print_candidate_stats(prepared)

    if solutions:
        for i, sol in enumerate(solutions, 1):
            _print_solution(sol, i)
    else:
        for line in explain_empty(prepared):
            print(f"⚠ {line}")
        report = recommend(targets, c)
        _print_relax_report(report)
        if args.json_out:
            with open(args.json_out, "w", encoding="utf-8") as fh:
                json.dump({"feasible": False, "relaxation": report}, fh, ensure_ascii=False, indent=2)
            print(f"\n报告已导出: {args.json_out}")
        return 2

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(
                {"feasible": True, "solutions": [s.to_dict() for s in solutions]},
                fh, ensure_ascii=False, indent=2,
            )
        print(f"\n结果已导出: {args.json_out}")
    return 0


def cmd_speak(args: argparse.Namespace) -> int:
    db = SequenceDB.from_json(args.db)
    client = MockLLMClient(db)
    parsed = client.parse(args.text)
    _print_header("假模型应答")
    print(parsed.reply)
    if parsed.needs_clarification or not parsed.target_ids:
        return 3
    args.target_ids = parsed.target_ids
    return cmd_design(args)


def cmd_relax(args: argparse.Namespace) -> int:
    db = SequenceDB.from_json(args.db)
    targets = [db.get(tid) for tid in args.target_ids]
    c = _build_constraints(args)
    report = recommend(targets, c)
    _print_relax_report(report)
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(report, fh, ensure_ascii=False, indent=2)
    return 0 if report["base_feasible"] else 2


def cmd_serve(args: argparse.Namespace) -> int:
    db = SequenceDB.from_json(args.db)
    run_http_server(db, host=args.host, port=args.port)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="multiplex-pcr",
        description="离线多重 PCR 引物设计助手（纯标准库）",
    )
    parser.add_argument("--db", help="靶点序列 JSON 路径", default=None)
    parser.add_argument("--constraints-json", help="约束覆盖 JSON", default=None)
    sub = parser.add_subparsers(dest="command", required=True)

    p_design = sub.add_parser("design", help="按 target_id 设计引物组合")
    p_design.add_argument("target_ids", nargs="+")
    p_design.add_argument("--top-k", type=int, default=3)
    p_design.add_argument("--json-out")
    p_design.set_defaults(func=cmd_design)

    p_speak = sub.add_parser("speak", help="口述文本经假应答服务解析后设计")
    p_speak.add_argument("text")
    p_speak.add_argument("--top-k", type=int, default=3)
    p_speak.add_argument("--json-out")
    p_speak.set_defaults(func=cmd_speak)

    p_relax = sub.add_parser("relax", help="只运行放宽代价分析")
    p_relax.add_argument("target_ids", nargs="+")
    p_relax.add_argument("--json-out")
    p_relax.set_defaults(func=cmd_relax)

    p_serve = sub.add_parser("serve", help="启动假应答 HTTP 服务")
    p_serve.add_argument("--host", default="127.0.0.1")
    p_serve.add_argument("--port", type=int, default=8765)
    p_serve.set_defaults(func=cmd_serve)
    return parser


def main(argv: List[str] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)
