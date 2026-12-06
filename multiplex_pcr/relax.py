"""可行解不存在时的放宽代价分析。

思路：把每条约束视为一个可调“旋钮”，逐轴单独放宽并重跑完整搜索，
记录代价（0~100，归一化到该轴的放宽幅度）与是否恢复可行；单轴全部
失败时再做贪心组合放宽。代价不是拍脑袋——按相对放宽比例归一，
并在建议里写明实验室层面的实际含义与风险。
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .constraints import Constraints
from .models import RelaxOption, Target
from .search import _backtrack_on, _length_geometry_feasible, prepare_candidates


def _constraint_key(c: Constraints, targets: Sequence[Target]) -> tuple:
    return (
        tuple(getattr(c, f) for f in Constraints.__dataclass_fields__),
        tuple(t.target_id for t in targets),
    )


# 仅这些引物级/单靶点参数会影响候选枚举；组合级约束（长度间隔、Tm
# 极差、二聚体阈值、节点预算、beam 之外的搜索项）不改变候选集合，
# 因此放宽它们时可安全复用同一份候选，避免 79 次重复枚举。
# 影响候选枚举结果的字段（含 beam，因为 beam 决定截断后的候选列表），
# 用作候选枚举缓存键。
_PREP_RELEVANT_FIELDS = (
    "primer_len_min", "primer_len_max", "gc_min", "gc_max",
    "tm_min", "tm_max", "max_homopolymer", "gc_clamp", "hairpin_stem_min",
    "seed_region", "amplicon_min", "amplicon_max",
    "primer_conc", "na_conc", "mg_conc", "dntp_conc", "allow_wobble",
    "dimer_three_prime_max", "per_target_beam",
)


def _prep_key(c: Constraints, targets: Sequence[Target]) -> tuple:
    return (
        tuple(getattr(c, f) for f in _PREP_RELEVANT_FIELDS),
        tuple(t.target_id for t in targets),
    )


_PREP_CACHE: Dict[tuple, list] = {}
_RUN_CACHE: Dict[tuple, tuple] = {}


def clear_run_cache() -> None:
    """清空搜索与候选枚举的记忆化缓存（测试或更换靶点组时调用）。"""
    _RUN_CACHE.clear()
    _PREP_CACHE.clear()


def _prepare(targets: Sequence[Target], c: Constraints):
    """候选枚举记忆化：引物级约束与靶点组相同则复用。"""
    key = _prep_key(c, targets)
    if key not in _PREP_CACHE:
        _PREP_CACHE[key] = prepare_candidates(targets, c)
    return _PREP_CACHE[key]


def _theoretical_length_domains(c: Constraints, targets: Sequence[Target]):
    """各靶点在当前扩增子区间下的理论长度域。

    引物级阈值（Tm/GC/seed/二聚体）只决定哪些窗口合格，不改变“几何上
    可能出现的扩增子长度”。只要序列足够长，理论长度域就是扩增子区间
    与序列长度的交集。用它做几何否决是保守的：理论域都排不出间隔，
    实际（更窄的）候选域更不可能。
    """
    domains = []
    for t in targets:
        upper = min(c.amplicon_max, len(t.sequence))
        lower = min(c.amplicon_min, upper)
        domains.append(list(range(lower, upper + 1)))
    return domains


def _geometry_on_domains(domains: Sequence[list], min_gap: int) -> bool:
    """在给定长度域上验证能否选出两两间隔达标的代表（MRV + 回溯）。"""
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


def _run(c: Constraints, targets: Sequence[Target]):
    """带记忆化的可行性搜索（放宽分析专用）。

    提速策略：
      1. 完全相同的约束 -> 缓存命中；
      2. 几何短路：用只依赖扩增子区间的理论长度域判间隔，理论上都排不
         出可行间隔时零枚举直接否决（对纯几何不可行场景覆盖全部轴）；
      3. 否则才重新枚举，并收窄 beam/节点预算（这里只判可行性）。
    """
    key = _constraint_key(c, targets)
    if key in _RUN_CACHE:
        return _RUN_CACHE[key]

    trial = c
    if trial.node_budget > 2000:
        trial = trial.with_changes(node_budget=2000)
    # beam 取与主流程接近的宽度，避免“快速判定不可行但全量可行”的
    # 假阴性；仅在主流程 beam 异常大时收窄以控制单次试探成本。
    if trial.per_target_beam > 90:
        trial = trial.with_changes(per_target_beam=90)

    # 几何可行性只取决于扩增子长度区间与间隔要求，与引物级阈值无关
    theoretical = _theoretical_length_domains(trial, targets)
    if not _geometry_on_domains(theoretical, trial.min_length_gap):
        result = ([], [])
        _RUN_CACHE[key] = result
        return result

    prepared = _prepare(targets, trial)
    result = _search_from_prepared(prepared, trial)
    _RUN_CACHE[key] = result
    return result


def _search_from_prepared(prepared, c: Constraints):
    # 几何前置短路：长度间隔在长度域上无解时直接返回，跳过昂贵回溯
    if not _length_geometry_feasible(prepared, c.min_length_gap):
        return [], prepared
    # 与 multiplex_search 同形：返回 (解列表, 候选统计)
    return _backtrack_on(prepared, c, top_k=1), prepared


@dataclass(frozen=True)
class RelaxAxis:
    key: str
    label: str
    # (当前约束, 步数) -> 新约束；每步放宽幅度由轴自行定义
    relax: Callable[[Constraints, int], Constraints]
    max_steps: int
    # 每放宽一步的归一化代价（步间可比）
    step_cost: float
    risk: str


_AXES: Tuple[RelaxAxis, ...] = (
    RelaxAxis(
        key="tm_spread",
        label="组内 Tm 极差",
        relax=lambda c, k: c.with_changes(tm_spread_max=c.tm_spread_max + 1.0 * k),
        max_steps=3,
        step_cost=12.0,
        risk="极差每增 1℃，低 Tm 引物在共同退火温度下扩增效率下降，可能出现弱条带/丢靶",
    ),
    RelaxAxis(
        key="length_gap",
        label="扩增子长度间隔",
        relax=lambda c, k: c.with_changes(min_length_gap=max(c.min_length_gap - 10 * k, 10)),
        max_steps=2,
        step_cost=10.0,
        risk="间隔缩小到 20bp 以下时，琼脂糖电泳邻近条带可能难以判读，建议换毛细管电泳或提高胶浓度",
    ),
    RelaxAxis(
        key="dimer_run",
        label="二聚体互补阈值（3' 连续配对 + 总匹配）",
        # 两个阈值必须联动放宽：只松 3' 连续配对而总匹配仍卡在 8，
        # 搜索照样不可行，会产生“放宽了也没用”的假象。
        relax=lambda c, k: c.with_changes(
            dimer_three_prime_max=c.dimer_three_prime_max + k,
            dimer_total_matches_max=c.dimer_total_matches_max + 2 * k,
        ),
        max_steps=3,
        step_cost=22.0,
        risk="3' 端连续配对达到 3bp 即有明确二聚体延伸风险，放宽此轴应配合 BLAST/实验验证，代价最高",
    ),
    RelaxAxis(
        key="seed_region",
        label="3' 端变异保护区域",
        relax=lambda c, k: c.with_changes(seed_region=max(c.seed_region - k, 2)),
        max_steps=2,
        step_cost=16.0,
        risk="保护从 5nt 缩到 3nt，变异株漏检风险上升；需确认变异频率与人群流行数据",
    ),
    RelaxAxis(
        key="tm_window",
        label="单条引物 Tm 窗口",
        relax=lambda c, k: c.with_changes(
            tm_min=c.tm_min - 1.0 * k, tm_max=c.tm_max + 1.0 * k
        ),
        max_steps=3,
        step_cost=9.0,
        risk="窗口外扩会同时拉大组内极差，实际效果与 tm_spread 叠加，注意重复计数",
    ),
    RelaxAxis(
        key="gc_window",
        label="GC 含量窗口",
        relax=lambda c, k: c.with_changes(
            gc_min=round(max(c.gc_min - 0.05 * k, 0.25), 3),
            gc_max=round(min(c.gc_max + 0.05 * k, 0.75), 3),
        ),
        max_steps=2,
        step_cost=8.0,
        risk="极端 GC 引物二级结构与非特异结合风险升高，建议同步复查发夹与错配",
    ),
)


def _format_value(axis_key: str, c: Constraints) -> str:
    if axis_key == "tm_spread":
        return f"{c.tm_spread_max:.1f}℃"
    if axis_key == "length_gap":
        return f"{c.min_length_gap}bp"
    if axis_key == "dimer_run":
        return f"3'≤{c.dimer_three_prime_max}bp/总匹配≤{c.dimer_total_matches_max}"
    if axis_key == "seed_region":
        return f"{c.seed_region}nt"
    if axis_key == "tm_window":
        return f"{c.tm_min:.1f}-{c.tm_max:.1f}℃"
    if axis_key == "gc_window":
        return f"{c.gc_min:.0%}-{c.gc_max:.0%}"
    return str(c)


def relaxation_sweep(
    targets: Sequence[Target], base: Constraints
) -> List[RelaxOption]:
    """逐轴放宽，返回每个轴第一个恢复可行（或走到头仍不可行）的方案。"""
    base_solutions, _ = _run(base, targets)
    if base_solutions:
        return []  # 基约束已可行，无需放宽

    options: List[RelaxOption] = []
    for axis in _AXES:
        best: Optional[RelaxOption] = None
        for step in range(1, axis.max_steps + 1):
            trial = axis.relax(base, step)
            sols, prepared = _run(trial, targets)
            cost = round(axis.step_cost * step, 1)
            if sols:
                best = RelaxOption(
                    axis=axis.key,
                    axis_label=axis.label,
                    old_value=_format_value(axis.key, base),
                    new_value=_format_value(axis.key, trial),
                    cost=cost,
                    feasible=True,
                    reason=axis.risk,
                    solution=sols[0],
                )
                break
            best = RelaxOption(
                axis=axis.key,
                axis_label=axis.label,
                old_value=_format_value(axis.key, base),
                new_value=_format_value(axis.key, trial),
                cost=cost,
                feasible=False,
                reason=axis.risk,
                solution=None,
            )
        options.append(best)

    options.sort(key=lambda o: (not o.feasible, o.cost))
    return options


def _axis_ceiling_feasible(
    axis: RelaxAxis, current: Constraints, targets: Sequence[Target]
) -> bool:
    """把该轴从当前状态一路放宽到上限，探测是否能单独解锁可行解。"""
    remaining = axis.max_steps
    trial = axis.relax(current, remaining)
    sols, _ = _run(trial, targets)
    return bool(sols)


def combined_relaxation(
    targets: Sequence[Target], base: Constraints, max_rounds: int = 6
) -> Optional[RelaxOption]:
    """单轴全部失败时的可解锁感知贪心组合放宽。

    每轮对每个还能放宽的轴做“走满探测”：
      - 某轴走满即可行，说明它是关键瓶颈，优先叠加它一步（多个时取
        单位代价最低者），尽快把组合带到可行域；
      - 没有任何轴走满能可行，才退回按单位代价贪心。
    这样不会在与瓶颈无关的便宜轴上把轮次预算烧光。
    """
    current = base
    total_cost = 0.0
    applied: List[str] = []
    step_counts: Dict[str, int] = {a.key: 0 for a in _AXES}

    for _ in range(max_rounds):
        available = [a for a in _AXES if step_counts[a.key] < a.max_steps]
        if not available:
            return None

        unlocking = []
        for axis in available:
            trial = axis.relax(current, 1)
            sols, _ = _run(trial, targets)
            if sols:  # 单步即可行，直接收敛
                step_counts[axis.key] += 1
                applied.append(f"{axis.label}(+1)")
                return RelaxOption(
                    axis="combined",
                    axis_label="组合放宽: " + " + ".join(applied),
                    old_value="基约束",
                    new_value=f"{len(applied)} 步叠加",
                    cost=round(total_cost + axis.step_cost, 1),
                    feasible=True,
                    reason="单轴放宽均不可行，按可解锁性贪心叠加；各轴风险需合并评估",
                    solution=sols[0],
                )
            if _axis_ceiling_feasible(axis, current, targets):
                unlocking.append(axis)

        if unlocking:
            unlocking.sort(key=lambda a: a.step_cost)
            axis = unlocking[0]
        else:
            available.sort(key=lambda a: a.step_cost)
            axis = available[0]

        trial = axis.relax(current, 1)
        step_counts[axis.key] += 1
        total_cost += axis.step_cost
        applied.append(f"{axis.label}(+1)")
        current = trial
    return None


def recommend(targets: Sequence[Target], base: Constraints) -> dict:
    """对外主入口：给出结构化放宽建议报告。"""
    base_solutions, prepared = _run(base, targets)
    report: Dict[str, object] = {
        "base_feasible": bool(base_solutions),
        "empty_targets": [],
        "single_axis": [],
        "combined": None,
        "recommendation": "",
    }
    if base_solutions:
        report["recommendation"] = "基约束下存在可行组合，无需放宽。"
        return report

    for tc in prepared:
        if not tc.pairs:
            report["empty_targets"].append(
                {
                    "target_id": tc.target.target_id,
                    "organism": tc.target.organism,
                    "gene": tc.target.gene,
                    "top_rejections": sorted(
                        tc.stats.reasons.items(), key=lambda kv: -kv[1]
                    )[:5],
                }
            )

    options = relaxation_sweep(targets, base)
    report["single_axis"] = [
        {
            "axis": o.axis,
            "axis_label": o.axis_label,
            "old": o.old_value,
            "new": o.new_value,
            "cost": o.cost,
            "feasible": o.feasible,
            "risk": o.reason,
        }
        for o in options
    ]
    feasible = [o for o in options if o.feasible]
    if feasible:
        if len(feasible) == 1:
            pick = feasible[0]
            report["recommendation"] = (
                f"逐轴评估后，只有放宽【{pick.axis_label}】能恢复可行"
                f"（{pick.old_value} → {pick.new_value}，代价 {pick.cost}）；"
                f"其余各轴单独放宽均无效。注意：{pick.reason}"
            )
        else:
            pick = feasible[0]
            report["recommendation"] = (
                f"建议优先放宽【{pick.axis_label}】：{pick.old_value} → {pick.new_value}，"
                f"归一化代价 {pick.cost}（可行方案中最低）。注意：{pick.reason}"
            )
    else:
        combo = combined_relaxation(targets, base)
        if combo and combo.feasible:
            report["combined"] = {
                "description": combo.axis_label,
                "cost": combo.cost,
                "risk": combo.reason,
            }
            report["recommendation"] = (
                f"单轴放宽均无法恢复可行，最低代价组合方案：{combo.axis_label}，"
                f"总代价 {combo.cost}。{combo.reason}"
            )
        else:
            report["recommendation"] = (
                "所有放宽路径均未找到可行组合，建议：更换靶基因区域、"
                "补充更长参考序列，或拆分到两管反应。"
            )
    return report
