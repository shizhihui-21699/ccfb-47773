"""本地靶点序列库：纯 JSON 文件加载，无任何网络依赖。"""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional, Tuple

from .models import Target

_DEFAULT_DB = os.path.join(os.path.dirname(__file__), "data", "targets.json")


class SequenceDB:
    """内存靶点库，按 target_id 索引。"""

    def __init__(self, targets: List[Target]):
        self._targets: Dict[str, Target] = {t.target_id: t for t in targets}
        if len(self._targets) != len(targets):
            raise ValueError("target_id 存在重复")

    @classmethod
    def from_json(cls, path: Optional[str] = None) -> "SequenceDB":
        path = path or _DEFAULT_DB
        with open(path, "r", encoding="utf-8") as fh:
            raw = json.load(fh)
        targets = [
            Target(
                target_id=item["target_id"],
                organism=item["organism"],
                gene=item["gene"],
                sequence=item["sequence"].upper(),
                variants=tuple(item.get("variants", [])),
            )
            for item in raw["targets"]
        ]
        return cls(targets)

    def get(self, target_id: str) -> Target:
        if target_id not in self._targets:
            raise KeyError(f"靶点库中不存在: {target_id}")
        return self._targets[target_id]

    def all(self) -> List[Target]:
        return list(self._targets.values())

    def ids(self) -> List[str]:
        return list(self._targets.keys())

    def find(self, organism: str, gene: Optional[str] = None) -> Optional[Target]:
        """按病原名（精确）与基因名查找；gene 为空时返回该病原第一个靶点。"""
        organism = organism.strip()
        hits = [t for t in self._targets.values() if t.organism == organism]
        if gene:
            gene = gene.strip()
            for t in hits:
                if t.gene == gene:
                    return t
        return hits[0] if hits else None

    def variants_in_region(self, target_id: str, start: int, end: int) -> Tuple[int, ...]:
        """半开区间 [start, end) 内的变异位点。"""
        target = self.get(target_id)
        return tuple(v for v in target.variants if start <= v < end)
