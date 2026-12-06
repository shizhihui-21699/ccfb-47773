"""多靶点同管组合搜索。

每个靶点先各自得到候选引物对列表，再在笛卡尔积上做回溯：
  - MRV：候选数最少的靶点先展开，尽早暴露不可行靶点；
  - 增量剪枝：每选一对就检查组内 Tm 极差、扩增子长度间隔、与已选
    引物的两两二聚体，不满足立即回溯；
  - 节点预算保护：候选组合理论上极大，预算耗尽返回当前最优并标记。
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

from .constraints import Constraints
from .dimer import DimerResult, _cached_heterodimer
from .models import MultiplexSolution, Primer, PrimerPair, Target
from .candidates import RejectionStats, enumerate_pairs


@dataclass
class TargetCandidates:
    target: Target
    pairs: List[PrimerPair]
    stats: RejectionStats


def prepare_candidates(
    targets: Sequence[Target], c: Constraints
) -> List[TargetCandidates]:
    result = []
    for t in targets:
        pairs, stats = enumerate_pairs(t, c)
        result.append(TargetCandidates(t, pairs, stats))
    # MRV：候选少的在前；候选为 0 的排最前，让搜索立刻判死
    result.sort(key=lambda tc: len(tc.pairs))
    return result


def _dimer_ok(
    new_primers: Sequence[Primer],
    chosen_primers: Sequence[Primer],
    c: Constraints,
) -> Optional[DimerResult]:
    """新引物与已选引物两两检查；返回首个违规项，无违规返回 None。

    自身二聚体已在单条质控阶段拦截，这里只需跨引物检查；直接走序列级
    缓存，避免为每次比对构造标签字符串。
    """
    for np_ in new_primers:
        for cp in chosen_primers:
            three, total = _cached_heterodimer(np_.seq, cp.seq, c.allow_wobble)
            if three > c.dimer_three_prime_max or total > c.dimer_total_matches_max:
                return DimerResult(
                    pair_key=(np_.label(), cp.label()),
                    max_three_prime_run=three,
                    max_matches=total,
                    self_dimer=False,
                )
    return None


def _length_gap_ok(new_len: int, chosen_lens: Sequence[int], min_gap: int) -> bool:
    return all(abs(new_len - L) >= min_gap for L in chosen_lens)


def _tm_bounds(tms: Sequence[float]) -> Tuple[float, float]:
    return min(tms), max(tms)


def _solution_score(
    pairs: Sequence[PrimerPair], tm_spread: float, min_gap: int, c: Constraints
) -> float:
    pair_quality = sum(p.score for p in pairs)
    # 约束裕度奖励：Tm 极差越小、长度间隔越富余越好
    tm_margin = c.tm_spread_max - tm_spread
    gap_margin = min_gap - c.min_length_gap
    return pair_quality + 2.0 * tm_spread - 0.05 * gap_margin - 0.5 * tm_margin


def _length_geometry_feasible(
    prepared: Sequence["TargetCandidates"], min_gap: int
) -> bool:
    """长度间隔约束的几何可行性前置检查（必要条件）。

    只看扩增子长度、忽略 Tm 与二聚体：若连“每个靶点出一个长度、两两
    间隔 >= min_gap”都做不到，完整回溯必然无解，可立即否决。
    用最短可用长度贪心选择（区间调度经典策略），带 MRV 排序。
    """
    domains = [
        sorted({p.amplicon_len for p in tc.pairs})
        for tc in prepared
    ]
    # 候选长度域最小的靶点先选，尽早暴露无解
    order = sorted(range(len(domains)), key=lambda i: len(domains[i]))

    def backtrack(i: int, chosen: List[int]) -> bool:
        if i == len(order):
            return True
        for length in domains[order[i]]:
            if all(abs(length - L) >= min_gap for L in chosen):
                chosen.append(length)
                if backtrack(i + 1, chosen):
                    return True
                chosen.pop()
        return False

    return backtrack(0, [])


def multiplex_search(
    targets: Sequence[Target],
    c: Constraints,
    top_k: int = 3,
) -> Tuple[List[MultiplexSolution], List[TargetCandidates]]:
    """搜索可行同管组合，返回按总分排序的前 top_k 个解与候选统计。"""
    prepared = prepare_candidates(targets, c)

    # 硬死路：有靶点一个候选对都没有
    if any(not tc.pairs for tc in prepared):
        return [], prepared

    solutions = _backtrack_on(prepared, c, top_k)
    return solutions, prepared


def _backtrack_on(
    prepared: Sequence[TargetCandidates], c: Constraints, top_k: int
) -> List[MultiplexSolution]:
    """在已枚举候选上做回溯搜索（供主流程与放宽分析复用）。"""
    # 几何前置剪枝：长度间隔在长度域上都无法满足时，不必跑完整回溯
    if not _length_geometry_feasible(prepared, c.min_length_gap):
        return []

    solutions: List[MultiplexSolution] = []
    nodes = 0
    exhausted = False

    chosen: List[PrimerPair] = []
    chosen_primers: List[Primer] = []
    chosen_lens: List[int] = []
    chosen_tms: List[float] = []

    def current_spread() -> float:
        lo, hi = _tm_bounds(chosen_tms)
        return hi - lo

    def backtrack(idx: int) -> None:
        nonlocal nodes, exhausted
        if exhausted:
            return
        if idx == len(prepared):
            spread = current_spread()
            min_gap = _min_pairwise_gap(chosen_lens)
            score = _solution_score(chosen, spread, min_gap, c)
            solutions.append(
                MultiplexSolution(
                    pairs=list(chosen),
                    tm_spread=spread,
                    min_length_gap=min_gap,
                    dimer_violations=[],
                    total_score=score,
                )
            )
            solutions.sort(key=lambda s: s.total_score)
            if len(solutions) > top_k:
                solutions.pop()
            return

        tc = prepared[idx]
        for pair in tc.pairs:
            nodes += 1
            if nodes > c.node_budget:
                exhausted = True
                return

            new_tms = chosen_tms + [pair.forward.tm, pair.reverse.tm]
            lo, hi = _tm_bounds(new_tms)
            if hi - lo > c.tm_spread_max:
                continue
            if not _length_gap_ok(pair.amplicon_len, chosen_lens, c.min_length_gap):
                continue
            violation = _dimer_ok(
                (pair.forward, pair.reverse), chosen_primers, c
            )
            if violation is not None:
                continue

            chosen.append(pair)
            chosen_primers.extend((pair.forward, pair.reverse))
            chosen_lens.append(pair.amplicon_len)
            chosen_tms.extend((pair.forward.tm, pair.reverse.tm))
            backtrack(idx + 1)
            chosen.pop()
            chosen_primers.pop()
            chosen_primers.pop()
            chosen_lens.pop()
            chosen_tms.pop()
            chosen_tms.pop()
            if exhausted:
                return

    backtrack(0)

    if exhausted and solutions:
        for s in solutions:
            s.node_budget_exhausted = True
    return solutions


def _min_pairwise_gap(lengths: Sequence[int]) -> int:
    if len(lengths) < 2:
        return 10**6
    ordered = sorted(lengths)
    return min(b - a for a, b in zip(ordered, ordered[1:]))


def explain_empty(prepared: Sequence[TargetCandidates]) -> List[str]:
    """候选为空/稀少时的人工可读诊断。"""
    lines = []
    for tc in prepared:
        if not tc.pairs:
            top_reasons = sorted(tc.stats.reasons.items(), key=lambda kv: -kv[1])[:4]
            reason_txt = "、".join(f"{r}×{n}" for r, n in top_reasons) or "无统计信息"
            lines.append(
                f"靶点 {tc.target.target_id}（{tc.target.organism} {tc.target.gene}）"
                f"无合格候选对：{reason_txt}"
            )
    return lines
