"""单靶点候选引物与引物对枚举。

流程：
  1. 在正链上枚举所有长度窗口，分别构造正向引物（窗口本身）与
     反向引物（窗口的反向互补，坐标仍记正链）；
  2. 单条引物过质控，记录每条被拒原因，供放宽分析解释“为什么凑不齐”；
  3. 正-反引物按扩增子长度区间配对，检查 3' 端变异位点保护并打分，
     每靶点按质量分保留 beam 宽度内的候选对。
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .constraints import Constraints
from .dimer import check_self_dimer, dimer_exceeds, hairpin
from .models import Primer, PrimerPair, Target, reverse_complement
from .thermo import gc_content, max_homopolymer_run, tm_nearest_neighbor

@dataclass
class RejectionStats:
    """单靶点候选过滤统计（放宽分析的诊断依据）。"""

    forward_windows: int = 0
    reverse_windows: int = 0
    accepted_forward: int = 0
    accepted_reverse: int = 0
    reasons: Dict[str, int] = field(default_factory=dict)

    def reject(self, reason: str) -> None:
        self.reasons[reason] = self.reasons.get(reason, 0) + 1


def _tm(seq: str, c: Constraints) -> float:
    return tm_nearest_neighbor(
        seq,
        primer_conc=c.primer_conc,
        na_conc=c.na_conc,
        mg_conc=c.mg_conc,
        dntp_conc=c.dntp_conc,
    )


def _check_single(
    seq: str, c: Constraints, stats: RejectionStats, strand: str
) -> Tuple[bool, Optional[float], Optional[float]]:
    """单条引物质控，返回 (是否通过, Tm, GC)。失败原因计入 stats。"""
    gc = gc_content(seq)
    if not (c.gc_min <= gc <= c.gc_max):
        stats.reject(f"{strand}:GC 超范围")
        return False, None, None
    tm = _tm(seq, c)
    if not (c.tm_min <= tm <= c.tm_max):
        stats.reject(f"{strand}:Tm 超范围")
        return False, tm, gc
    if max_homopolymer_run(seq) > c.max_homopolymer:
        stats.reject(f"{strand}:连续重复碱基")
        return False, tm, gc
    tail_gc = sum(1 for b in seq[-2:] if b in "GC")
    if tail_gc < c.gc_clamp:
        stats.reject(f"{strand}:3'端缺 GC 夹")
        return False, tm, gc
    if hairpin(seq, stem_min=c.hairpin_stem_min) >= c.hairpin_stem_min:
        stats.reject(f"{strand}:发夹结构风险")
        return False, tm, gc
    # 自身二聚体是单条引物的固有属性，在单条阶段只算一次。
    # 两个阈值都要查：3' 连续配对管延伸风险，总匹配管整体结合倾向。
    sd = check_self_dimer(
        Primer(seq, strand, 0, len(seq), tm, gc, target_id=""),
        c.allow_wobble,
    )
    if sd.max_three_prime_run > c.dimer_three_prime_max:
        stats.reject(f"{strand}:自身二聚体 3' 互补超标")
        return False, tm, gc
    if sd.max_matches > c.dimer_total_matches_max:
        stats.reject(f"{strand}:自身二聚体总匹配超标")
        return False, tm, gc
    return True, tm, gc


def _seed_covers_variant(
    strand: str, start: int, end: int, variants: Tuple[int, ...], seed: int
) -> Tuple[int, ...]:
    """引物 3' 末端 seed 个碱基覆盖的正链坐标，返回落在其中的变异位点。"""
    if strand == "+":
        seed_start = end - seed
        seed_end = end
    else:
        seed_start = start
        seed_end = start + seed
    return tuple(v for v in variants if seed_start <= v < seed_end)


def enumerate_primers(
    target: Target, c: Constraints
) -> Tuple[List[Primer], List[Primer], RejectionStats]:
    """枚举靶点正、反向两条链上通过单条质控的全部引物。"""
    stats = RejectionStats()
    seq = target.sequence
    n = len(seq)
    forwards: List[Primer] = []
    reverses: List[Primer] = []

    for length in range(c.primer_len_min, c.primer_len_max + 1):
        for start in range(0, n - length + 1):
            end = start + length
            window = seq[start:end]

            # 正向引物
            stats.forward_windows += 1
            ok, tm, gc = _check_single(window, c, stats, "F")
            if ok:
                # 正向引物的 3' 端变异保护在单条阶段就检查（坐标固定）
                hits = _seed_covers_variant("+", start, end, target.variants, c.seed_region)
                if hits:
                    stats.reject("F:3'端种子区落在变异位点")
                else:
                    forwards.append(
                        Primer(window, "+", start, end, tm or 0.0, gc or 0.0, target.target_id)
                    )
                    stats.accepted_forward += 1

            # 反向引物（窗口的反向互补）
            stats.reverse_windows += 1
            rev_seq = reverse_complement(window)
            ok, tm, gc = _check_single(rev_seq, c, stats, "R")
            if ok:
                hits = _seed_covers_variant("-", start, end, target.variants, c.seed_region)
                if hits:
                    stats.reject("R:3'端种子区落在变异位点")
                else:
                    reverses.append(
                        Primer(rev_seq, "-", start, end, tm or 0.0, gc or 0.0, target.target_id)
                    )
                    stats.accepted_reverse += 1

    return forwards, reverses, stats


def _pair_score(pair: PrimerPair, c: Constraints) -> float:
    """单对质量分：偏好 Tm 居中、GC 居中、扩增子长度落在区间中部。"""
    tm_mid = (c.tm_min + c.tm_max) / 2
    gc_mid = (c.gc_min + c.gc_max) / 2
    amp_mid = (c.amplicon_min + c.amplicon_max) / 2
    tm_pen = abs(pair.forward.tm - tm_mid) + abs(pair.reverse.tm - tm_mid)
    gc_pen = abs(pair.forward.gc - gc_mid) + abs(pair.reverse.gc - gc_mid)
    len_pen = abs(pair.amplicon_len - amp_mid) / 50.0
    return tm_pen + gc_pen + len_pen


def _diverse_beam(pairs: List[PrimerPair], beam: int) -> List[PrimerPair]:
    """按扩增子长度分桶截断，保留长度多样性。

    若只按质量分取 top-N，候选会全部挤在扩增子区间中部，导致多靶点
    长度间隔约束几何无解。这里按长度聚类（桶宽 20bp），桶内按质量分
    排序，轮转取数直到 beam 用完，保证短/中/长扩增子都有代表。
    """
    if not beam or len(pairs) <= beam:
        return sorted(pairs, key=lambda p: p.score)
    buckets: Dict[int, List[PrimerPair]] = {}
    for p in pairs:
        buckets.setdefault(p.amplicon_len // 20, []).append(p)
    for bucket in buckets.values():
        bucket.sort(key=lambda p: p.score)
    ordered_buckets = sorted(buckets.values(), key=lambda b: b[0].score)
    picked: List[PrimerPair] = []
    while len(picked) < beam and any(ordered_buckets):
        for bucket in ordered_buckets:
            if bucket and len(picked) < beam:
                picked.append(bucket.pop(0))
    picked.sort(key=lambda p: p.score)
    return picked


def _pair_dimer_ok(pair: PrimerPair, c: Constraints) -> bool:
    """同靶点 F/R 二聚体是否达标（快速否决）。"""
    return not dimer_exceeds(
        pair.forward.seq, pair.reverse.seq,
        c.dimer_three_prime_max, c.dimer_total_matches_max,
        c.allow_wobble,
    )


def enumerate_pairs(
    target: Target, c: Constraints
) -> Tuple[List[PrimerPair], RejectionStats]:
    """枚举靶点合格引物对。

    两阶段以控制二聚体扫描成本：
      1. 几何阶段：只做坐标/扩增子长度等廉价检查，收集全部合格对并打分；
      2. 二聚体阶段：按长度多样性 beam 排好优先级后，仅对排在前面的候选
         做 F/R 二聚体检查，被拒则用后续候选递补，直到凑满 beam 或耗尽。
    这样昂贵的错位扫描只作用在 beam 规模而非全部 N² 组合上。
    """
    forwards, reverses, stats = enumerate_primers(target, c)
    geometric: List[PrimerPair] = []
    seen = set()

    for f in forwards:
        for r in reverses:
            start, end = f.start, r.end
            if not (f.end <= r.start):
                continue
            amp_len = end - start
            if not (c.amplicon_min <= amp_len <= c.amplicon_max):
                stats.reject("扩增子长度超范围")
                continue
            key = (f.seq, r.seq)
            if key in seen:
                continue
            seen.add(key)
            pair = PrimerPair(
                target_id=target.target_id,
                forward=f,
                reverse=r,
                amplicon_start=start,
                amplicon_end=end,
                amplicon_seq=target.sequence[start:end],
            )
            pair.score = _pair_score(pair, c)
            geometric.append(pair)

    # 先按多样性 beam 排好优先级（不截断，得到检查顺序）
    ordered = _diverse_beam(geometric, c.per_target_beam or len(geometric))
    accepted: List[PrimerPair] = []
    dimer_rejected = 0
    beam_limit = c.per_target_beam or len(geometric)
    for pair in ordered:
        if len(accepted) >= beam_limit:
            break
        if _pair_dimer_ok(pair, c):
            accepted.append(pair)
        else:
            dimer_rejected += 1
    if dimer_rejected:
        stats.reject(f"同靶点 F/R 二聚体超标×{dimer_rejected}")
    if c.per_target_beam and len(geometric) > beam_limit:
        stats.reject(f"候选对超 beam 截断({len(geometric)}->{beam_limit})")
    accepted.sort(key=lambda p: p.score)
    return accepted, stats
