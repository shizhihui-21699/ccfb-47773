#!/usr/bin/env python3
"""生成演示用合成靶点序列（夹具）。

真实环境应替换为内部 LIMS/参考序列库导出的 JSON。这里用固定随机种子
构造 6 条长度 600~900 bp 的“病原-基因”序列，每条撒 8 个已知变异位点，
保证：
  1. 序列确定可复现（同种子同输出）；
  2. GC 含量落在 35%~65%，能产出合格引物；
  3. 变异位点避开序列两端 60 bp，保证无变异区也有候选，但部分候选
     必然触发 3' 端变异保护，便于演示该约束的作用。
"""
from __future__ import annotations

import json
import os
import random

BASES = ("A", "C", "G", "T")
# 略微压低 GC 到 ~48%，留出富含 AT 的候选以便演示 Tm 过滤
WEIGHTS = (0.27, 0.23, 0.23, 0.27)

SPECS = [
    # target_id, 病原, 基因, 长度
    ("fluA_pa",  "甲型流感病毒", "PA",  760),
    ("fluA_m",   "甲型流感病毒", "M",   680),
    ("sars_n",   "新冠病毒",     "N",   820),
    ("sars_orf", "新冠病毒",     "ORF1ab", 720),
    ("rsv_f",    "呼吸道合胞病毒", "F",  640),
    ("rnasep",   "人源内参",     "RNaseP", 600),
]

VARIANTS_PER_TARGET = 8
EDGE_MARGIN = 60


def _weighted_base(rng: random.Random) -> str:
    r = rng.random()
    acc = 0.0
    for base, w in zip(BASES, WEIGHTS):
        acc += w
        if r <= acc:
            return base
    return "A"


def build(seed: int = 20261207) -> dict:
    rng = random.Random(seed)
    targets = []
    for target_id, organism, gene, length in SPECS:
        seq = "".join(_weighted_base(rng) for _ in range(length))
        usable = list(range(EDGE_MARGIN, length - EDGE_MARGIN))
        variants = sorted(rng.sample(usable, VARIANTS_PER_TARGET))
        targets.append(
            {
                "target_id": target_id,
                "organism": organism,
                "gene": gene,
                "sequence": seq,
                "variants": variants,
                "notes": "合成演示序列，非真实病原基因组，固定随机种子生成",
            }
        )
    return {"schema_version": 1, "seed": seed, "targets": targets}


def main() -> None:
    out_dir = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "multiplex_pcr",
        "data",
    )
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "targets.json")
    payload = build()
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2)
    for t in payload["targets"]:
        gc = sum(b in "GC" for b in t["sequence"]) / len(t["sequence"])
        print(
            f"{t['target_id']:10s} {t['organism']:8s} {t['gene']:8s} "
            f"len={len(t['sequence']):4d} GC={gc:.2%} variants={t['variants']}"
        )
    print(f"\n已写入 {out_path}")


if __name__ == "__main__":
    main()
