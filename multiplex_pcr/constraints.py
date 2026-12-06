"""设计约束：所有阈值集中在一处，放宽分析也复用这套结构。"""
from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Tuple


@dataclass(frozen=True)
class Constraints:
    # ---- 单条引物 ----
    primer_len_min: int = 18
    primer_len_max: int = 25
    gc_min: float = 0.35
    gc_max: float = 0.65
    tm_min: float = 58.0
    tm_max: float = 62.0
    max_homopolymer: int = 4          # 连续相同碱基上限
    gc_clamp: int = 1                 # 3' 末端 2 碱基内至少 GC 数
    hairpin_stem_min: int = 4         # 茎区达到该长度判为发夹风险
    # ---- 3' 端变异位点保护 ----
    seed_region: int = 5              # 3' 末端最后 N 个碱基不得覆盖变异位点
    # ---- 扩增子 ----
    amplicon_min: int = 70
    amplicon_max: int = 500
    min_length_gap: int = 30          # 同管扩增子长度两两最小间隔（电泳分辨）
    # ---- 同管组合 ----
    tm_spread_max: float = 2.0        # 组内 Tm 极差上限（℃）
    dimer_three_prime_max: int = 3    # 3' 端连续互补上限（bp），3bp 为常用告警线
    dimer_total_matches_max: int = 10  # 错位总配对数参考上限
    # ---- 反应体系（Tm 计算） ----
    primer_conc: float = 200e-9
    na_conc: float = 0.05
    mg_conc: float = 0.0015
    dntp_conc: float = 0.0008
    allow_wobble: bool = True         # 二聚体扫描是否计 G-T 摆动
    # ---- 搜索 ----
    per_target_beam: int = 120        # 每靶点保留的候选对上限（按质量分+长度多样性）
    node_budget: int = 300_000        # 回溯节点预算

    def with_changes(self, **changes) -> "Constraints":
        return replace(self, **changes)

    def summary_lines(self) -> Tuple[str, ...]:
        return (
            f"引物长度 {self.primer_len_min}-{self.primer_len_max} nt",
            f"GC {self.gc_min:.0%}-{self.gc_max:.0%}",
            f"Tm {self.tm_min:.1f}-{self.tm_max:.1f} ℃",
            f"3' 端保护区域 {self.seed_region} nt",
            f"扩增子 {self.amplicon_min}-{self.amplicon_max} bp，长度间隔 ≥ {self.min_length_gap} bp",
            f"组内 Tm 极差 ≤ {self.tm_spread_max} ℃",
            f"3' 端互补 ≤ {self.dimer_three_prime_max} bp",
        )
