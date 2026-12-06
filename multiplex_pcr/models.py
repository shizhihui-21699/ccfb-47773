"""核心数据结构。"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

# 碱基互补表（IUPAC 简并碱基，含弱配对 G-T）
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def reverse_complement(seq: str) -> str:
    """反向互补；支持 IUPAC 简并碱基。"""
    return seq.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Primer:
    """一条引物（始终以 5'->3' 方向保存）。"""

    seq: str                      # 5'->3' 序列
    strand: str                   # '+' 正向 / '-' 反向
    start: int                    # 在靶点正链上的 0 基起始坐标
    end: int                      # 半开区间结束坐标
    tm: float                     # 摄氏度
    gc: float                     # 0~1
    target_id: str

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def three_prime_end(self) -> int:
        """3' 末端在正链坐标上的位置（含）。"""
        return self.end - 1 if self.strand == "+" else self.start

    def label(self) -> str:
        return f"{self.target_id}_{'F' if self.strand == '+' else 'R'}_{self.start}"


@dataclass
class PrimerPair:
    """单靶点的一对引物及其扩增子信息。"""

    target_id: str
    forward: Primer
    reverse: Primer
    amplicon_start: int           # 正链 0 基
    amplicon_end: int             # 半开
    amplicon_seq: str
    variant_seed_hits: Tuple[int, ...] = field(default_factory=tuple)
    score: float = 0.0            # 单对质量分，越低越好

    @property
    def amplicon_len(self) -> int:
        return self.amplicon_end - self.amplicon_start

    @property
    def tm_mean(self) -> float:
        return (self.forward.tm + self.reverse.tm) / 2.0


@dataclass
class DimerResult:
    """两条引物间（或自身）互补检测结果。"""

    pair_key: Tuple[str, str]
    max_three_prime_run: int      # 任一侧 3' 端连续互补长度
    max_matches: int              # 最优错位下的互补碱基数
    self_dimer: bool

    def to_dict(self) -> dict:
        return {
            "pair": list(self.pair_key),
            "three_prime_run": self.max_three_prime_run,
            "max_matches": self.max_matches,
            "self_dimer": self.self_dimer,
        }


@dataclass
class Target:
    """靶点：病原 + 靶基因 + 参考序列 + 已知变异位点。"""

    target_id: str
    organism: str
    gene: str
    sequence: str                  # 正链 5'->3'，大写 ACGT
    variants: Tuple[int, ...]      # 正链 0 基变异坐标集合

    def __post_init__(self) -> None:
        bad = {b for b in set(self.sequence) if b not in "ACGT"}
        if bad:
            raise ValueError(f"靶点 {self.target_id} 含非 ACGT 碱基: {sorted(bad)}")
        n = len(self.sequence)
        out = [v for v in self.variants if not 0 <= v < n]
        if out:
            raise ValueError(f"靶点 {self.target_id} 变异位点越界: {out}")
        self.variants = tuple(sorted(set(self.variants)))


@dataclass
class RelaxOption:
    """单轴放宽方案及其代价。"""

    axis: str
    axis_label: str
    old_value: object
    new_value: object
    cost: float                    # 0~100，越大代价越高
    feasible: bool
    reason: str
    solution: Optional["MultiplexSolution"] = None


@dataclass
class MultiplexSolution:
    """一整组同管引物组合。"""

    pairs: List[PrimerPair]
    tm_spread: float               # 组内最高 Tm - 最低 Tm
    min_length_gap: int            # 相邻扩增子长度最小间隔
    dimer_violations: List[DimerResult]
    total_score: float
    node_budget_exhausted: bool = False

    def to_dict(self) -> dict:
        return {
            "pairs": [
                {
                    "target_id": p.target_id,
                    "forward": {
                        "seq": p.forward.seq,
                        "start": p.forward.start,
                        "end": p.forward.end,
                        "tm": round(p.forward.tm, 2),
                        "gc": round(p.forward.gc, 3),
                    },
                    "reverse": {
                        "seq": p.reverse.seq,
                        "start": p.reverse.start,
                        "end": p.reverse.end,
                        "tm": round(p.reverse.tm, 2),
                        "gc": round(p.reverse.gc, 3),
                    },
                    "amplicon_len": p.amplicon_len,
                    "amplicon_span": [p.amplicon_start, p.amplicon_end],
                }
                for p in self.pairs
            ],
            "tm_spread": round(self.tm_spread, 2),
            "min_length_gap": self.min_length_gap,
            "dimer_violations": [d.to_dict() for d in self.dimer_violations],
            "total_score": round(self.total_score, 3),
            "node_budget_exhausted": self.node_budget_exhausted,
        }
