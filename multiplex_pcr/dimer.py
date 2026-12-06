"""引物二聚体与发夹检测。

设计判定上最关键的是 **3' 端互补**：两条引物的 3' 末端一旦能连续配对，
聚合酶就会以对方为模板延伸，形成二聚体。本模块对所有错位方式做
O(n*m) 扫描，分别记录两侧 3' 端连续配对长度与总配对数。
"""
from __future__ import annotations

from functools import lru_cache
from typing import Dict, List, Tuple

from .models import DimerResult, Primer

# 严格 Watson-Crick 配对（用字典做 O(1) 查找，避免每次构造 frozenset）
_WC: Dict[tuple, bool] = {
    ("A", "T"): True, ("T", "A"): True,
    ("G", "C"): True, ("C", "G"): True,
}
# G-T 摆动配对（弱配对，计入总匹配，3' 连续配对同样计数，阈值上从严）
_WOBBLE_PAIRS = {("G", "T"), ("T", "G")}


def _compatible(a: str, b: str, allow_wobble: bool) -> bool:
    if _WC.get((a, b)):
        return True
    return allow_wobble and (a, b) in _WOBBLE_PAIRS


def heterodimer(seq_a: str, seq_b: str, allow_wobble: bool = True) -> Tuple[int, int]:
    """两条 5'->3' 序列的反平行互补扫描。

    返回 (任一侧最大 3' 端连续配对长度, 最优错位总配对数)。

    把 B 反转成 B_rev 后与 A 同向错位对齐：
    - A 的 3' 端是 A 的末位，从重叠区最大下标向下数连续配对；
    - B 的 3' 端（原 B 末位）对应 B_rev 的首位，从最小下标向上数；
    - 若某端末位本身不在重叠区，该端在该错位下贡献为 0。
    """
    a = seq_a.upper()
    b_rev = seq_b.upper()[::-1]
    n, m = len(a), len(b_rev)
    best_three = 0
    best_total = 0

    for shift in range(-(m - 1), n):
        positions = [(j + shift, j) for j in range(m) if 0 <= j + shift < n]
        if not positions:
            continue

        # A 的 3' 端连续配对：A 末位必须在重叠区内
        run_a3 = 0
        if any(i == n - 1 for i, _ in positions):
            for i, j in reversed(positions):
                if _compatible(a[i], b_rev[j], allow_wobble):
                    run_a3 += 1
                else:
                    break

        # B 的 3' 端连续配对：B_rev 首位（j=0）必须在重叠区内
        run_b3 = 0
        if any(j == 0 for _, j in positions):
            for i, j in positions:
                if _compatible(a[i], b_rev[j], allow_wobble):
                    run_b3 += 1
                else:
                    break

        total = sum(1 for i, j in positions if _compatible(a[i], b_rev[j], allow_wobble))
        best_three = max(best_three, run_a3, run_b3)
        best_total = max(best_total, total)

    return best_three, best_total


def _complement_potential(a: str, b: str) -> int:
    """两条引物互补碱基数的组成上界（忽略顺序的廉价估算）。

    A 只能配 T、G 只能配 C（摆动另计），可形成的配对数不超过
    两类碱基计数的对称求和。用于在昂贵的错位扫描前排除潜力不足的引物对。
    """
    ca = {x: a.count(x) for x in "ACGT"}
    cb = {x: b.count(x) for x in "ACGT"}
    wc = min(ca["A"], cb["T"]) + min(ca["T"], cb["A"]) + \
        min(ca["G"], cb["C"]) + min(ca["C"], cb["G"])
    wobble = min(ca["G"], cb["T"]) + min(ca["T"], cb["G"])
    return wc + wobble


def dimer_exceeds(
    seq_a: str,
    seq_b: str,
    three_prime_limit: int,
    total_limit: int,
    allow_wobble: bool = True,
) -> bool:
    """快速否决：仅判断二聚体是否超过任一阈值，越界立即短路。

    比 heterodimer 便宜：先做碱基组成上界预筛，再在错位扫描中一旦发现
    3' 连续配对或总配对越界即判不合格，供海量候选对筛查使用。
    """
    a = seq_a.upper()
    b = seq_b.upper()
    # 组成上界都够不到 total_limit，绝无越界可能，直接放行
    if _complement_potential(a, b) <= total_limit:
        return False

    b_rev = b[::-1]
    n, m = len(a), len(b_rev)

    for shift in range(-(m - 1), n):
        positions = [(j + shift, j) for j in range(m) if 0 <= j + shift < n]
        if not positions:
            continue

        run_a3 = 0
        if any(i == n - 1 for i, _ in positions):
            for i, j in reversed(positions):
                if _compatible(a[i], b_rev[j], allow_wobble):
                    run_a3 += 1
                else:
                    break
        if run_a3 > three_prime_limit:
            return True

        run_b3 = 0
        if any(j == 0 for _, j in positions):
            for i, j in positions:
                if _compatible(a[i], b_rev[j], allow_wobble):
                    run_b3 += 1
                else:
                    break
        if run_b3 > three_prime_limit:
            return True

        total = 0
        for i, j in positions:
            if _compatible(a[i], b_rev[j], allow_wobble):
                total += 1
                if total > total_limit:
                    return True
    return False


def hairpin(
    seq: str,
    loop_min: int = 3,
    loop_max: int = 6,
    stem_min: int = 4,
    allow_wobble: bool = False,
) -> int:
    return _hairpin_cached(seq.upper(), loop_min, loop_max, stem_min, allow_wobble)


@lru_cache(maxsize=None)
def _hairpin_cached(
    s: str, loop_min: int, loop_max: int, stem_min: int, allow_wobble: bool
) -> int:
    """发夹结构（按序列缓存）：返回最大茎区长度；小于 stem_min 返回 0。

    枚举环长 loop_min~loop_max 与环的位置，向两侧扩展统计连续互补茎区。
    """
    n = len(s)
    best = 0
    for loop in range(loop_min, loop_max + 1):
        for right in range(loop, n):
            left = right - loop
            stem = 0
            l, r = left - 1, right
            while l >= 0 and r < n:
                if _compatible(s[l], s[r], allow_wobble):
                    stem += 1
                    l -= 1
                    r += 1
                else:
                    break
            best = max(best, stem)
    return best if best >= stem_min else 0


@lru_cache(maxsize=None)
def _cached_heterodimer(a: str, b: str, allow_wobble: bool) -> Tuple[int, int]:
    return heterodimer(a, b, allow_wobble)


def check_pair(a: Primer, b: Primer, allow_wobble: bool = True) -> DimerResult:
    """两条引物的二聚体检测（带缓存）。"""
    three, total = _cached_heterodimer(a.seq, b.seq, allow_wobble)
    return DimerResult(
        pair_key=(a.label(), b.label()),
        max_three_prime_run=three,
        max_matches=total,
        self_dimer=False,
    )


def check_self_dimer(primer: Primer, allow_wobble: bool = True) -> DimerResult:
    """自身二聚体（序列与自身反平行对齐）。"""
    three, total = _cached_heterodimer(primer.seq, primer.seq, allow_wobble)
    return DimerResult(
        pair_key=(primer.label(), primer.label()),
        max_three_prime_run=three,
        max_matches=total,
        self_dimer=True,
    )


def evaluate_solution_pairs(primers: List[Primer], allow_wobble: bool = True) -> List[DimerResult]:
    """对一整管引物做两两（含自身）互补评估，仅返回有配对迹象的项。"""
    results: List[DimerResult] = []
    for p in primers:
        r = check_self_dimer(p, allow_wobble)
        if r.max_three_prime_run > 0 or r.max_matches >= 4:
            results.append(r)
    for i in range(len(primers)):
        for j in range(i + 1, len(primers)):
            r = check_pair(primers[i], primers[j], allow_wobble)
            if r.max_three_prime_run > 0 or r.max_matches >= 4:
                results.append(r)
    return results
