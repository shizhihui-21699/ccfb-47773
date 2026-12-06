"""熔解温度与基础序列指标。

Tm 采用 SantaLucia & Hicks (2004) 最近邻热力学模型（统一参数表，
cal/(mol·K)），盐校正用 SantaLucia 1998 公式；序列异常短时退回
Wallace 经验法则（4*GC + 2*AT）。全部纯标准库实现。
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Dict

# 最近邻焓 ΔH (cal/mol) 与熵 ΔS (cal/(mol·K))，10 个二联体（对称）
_NN_ENTHALPY: Dict[str, float] = {
    "AA": -7900, "TT": -7900,
    "AT": -7200,
    "TA": -7200,
    "CA": -8500, "TG": -8500,
    "GT": -8400, "AC": -8400,
    "CT": -7800, "AG": -7800,
    "GA": -8200, "TC": -8200,
    "CG": -10600,
    "GC": -9800,
    "GG": -8000, "CC": -8000,
}
_NN_ENTROPY: Dict[str, float] = {
    "AA": -22.2, "TT": -22.2,
    "AT": -20.4,
    "TA": -21.3,
    "CA": -22.7, "TG": -22.7,
    "GT": -22.4, "AC": -22.4,
    "CT": -21.0, "AG": -21.0,
    "GA": -22.2, "TC": -22.2,
    "CG": -27.2,
    "GC": -24.4,
    "GG": -19.9, "CC": -19.9,
}
_INIT_H = 200.0          # 起始 ΔH
_INIT_S = -5.7           # 起始 ΔS
_TERMINAL_AT_PENALTY_S = 4.1   # 两端任一为 A/T 的熵罚（每个）
_KCAL = 1.987            # 气体常数 cal/(mol·K)


def gc_content(seq: str) -> float:
    if not seq:
        return 0.0
    gc = sum(1 for b in seq.upper() if b in "GC")
    return gc / len(seq)


def wallace_tm(seq: str) -> float:
    """Wallace 经验法则，短序列兜底。"""
    s = seq.upper()
    gc = sum(1 for b in s if b in "GC")
    return 4.0 * gc + 2.0 * (len(s) - gc)


def tm_nearest_neighbor(
    seq: str,
    primer_conc: float = 200e-9,
    na_conc: float = 0.05,
    mg_conc: float = 0.0015,
    dntp_conc: float = 0.0008,
) -> float:
    return _tm_cached(
        seq.upper(), primer_conc, na_conc, mg_conc, dntp_conc
    )


@lru_cache(maxsize=None)
def _tm_cached(
    s: str,
    primer_conc: float,
    na_conc: float,
    mg_conc: float,
    dntp_conc: float,
) -> float:
    """最近邻模型 Tm（摄氏度），按序列缓存。

    primer_conc 为总引物浓度（摩尔）；盐浓度按 SantaLucia 1998 校正。
    非 ACGT 碱基按 A/T 保守处理，避免对简并碱基高估 Tm。
    """
    n = len(s)
    if n < 2:
        return wallace_tm(s)

    dh = _INIT_H
    ds = _INIT_S
    for i in range(n - 1):
        dinuc = s[i : i + 2]
        dh += _NN_ENTHALPY.get(dinuc, _NN_ENTHALPY["AT"])
        ds += _NN_ENTROPY.get(dinuc, _NN_ENTROPY["AT"])
    if s[0] in "AT":
        ds += _TERMINAL_AT_PENALTY_S
    if s[-1] in "AT":
        ds += _TERMINAL_AT_PENALTY_S

    # 等效一价阳离子浓度（Owczarzy 2004 简化式，Mg/dNTP 折算进 Na+）
    # 注意：折算结果与 na_conc 同为 mol/L，需把 nM 量级乘 1e-9
    mg_free = max(mg_conc - dntp_conc, 0.0)
    monovalent = na_conc + 120.0 * math.sqrt(mg_free) * 1e-9
    monovalent = max(monovalent, 1e-6)
    # SantaLucia 1998 盐校正：ln[Na+]（mol/L），盐浓度越低熵越不利（+）
    ds += 0.368 * (n - 1) * math.log(monovalent)

    # 非自身互补引物，引物浓度取总浓度的 1/4
    conc = max(primer_conc / 4.0, 1e-12)
    tm_k = dh / (ds + _KCAL * math.log(conc))
    tm_c = tm_k - 273.15
    if not math.isfinite(tm_c):
        return wallace_tm(s)
    return tm_c


def max_homopolymer_run(seq: str) -> int:
    """最长连续相同碱基长度。"""
    if not seq:
        return 0
    best = run = 1
    for a, b in zip(seq, seq[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best


def has_gc_clamp(seq: str, clamp: int = 2) -> bool:
    """3' 末端 clamp 个碱基内是否含 GC（通常要求最后 5 个有 1~2 个 GC）。"""
    tail = seq[-clamp:].upper()
    return any(b in "GC" for b in tail)
