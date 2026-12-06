"""假模型应答服务（离线占位）。

实验室不通外网，真实 LLM 暂不可用。本模块提供两层占位：
  1. MockLLMClient：进程内调用，用关键词规则把研发员口述（中/英）
     解析成靶点清单，并生成结构化“模型回复”；
  2. run_http_server：OpenAI /v1/chat/completions 兼容的本地 HTTP
     服务，将来外网开通后，调用方只需把 base_url 指向真实网关。
解析逻辑刻意只做确定性匹配，不伪装成智能推理。
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Dict, List, Optional, Sequence, Tuple

from .sequence_db import SequenceDB

# 病原名 -> 别名（按长度降序匹配，避免“流感”抢先命中“甲型流感病毒”）
ORGANISM_ALIASES: Dict[str, List[str]] = {
    "甲型流感病毒": ["甲型流感病毒", "流感A型", "甲流", "flu a", "influenza a", "flu"],
    "新冠病毒": ["新冠病毒", "新冠", "新型冠状病毒", "sars-cov-2", "covid-19", "covid"],
    "呼吸道合胞病毒": ["呼吸道合胞病毒", "合胞病毒", "rsv"],
    "人源内参": ["人源内参", "内参", "rnase p", "rnasep", "rp"],
}

# 基因别名
GENE_ALIASES: Dict[str, List[str]] = {
    "PA": ["pa"],
    "M": ["m 基因", "m基因", "matrix", "m"],
    "N": ["n 基因", "n基因", "nucleocapsid", "n"],
    "ORF1ab": ["orf1ab", "orf1a", "orf"],
    "F": ["f 基因", "f基因", "fusion", "f"],
    "RNaseP": ["rnasep", "rnase p", "rp"],
}


@dataclass
class ParsedRequest:
    raw_text: str
    target_ids: List[str]
    mentions: List[Tuple[str, Optional[str]]]   # (病原, 基因或 None)
    unknown_terms: List[str]
    needs_clarification: bool
    reply: str


class MockLLMClient:
    """进程内假应答客户端，接口与未来真实客户端保持一致。"""

    def __init__(self, db: SequenceDB):
        self.db = db
        self._organism_index = self._build_organism_index()

    def _build_organism_index(self) -> List[Tuple[str, str]]:
        index: List[Tuple[str, str]] = []
        for canonical, aliases in ORGANISM_ALIASES.items():
            for alias in aliases:
                index.append((alias.lower(), canonical))
        index.sort(key=lambda x: -len(x[0]))
        return index

    def parse(self, text: str) -> ParsedRequest:
        low = text.lower()
        mentions: List[Tuple[str, Optional[str]]] = []
        unknown: List[str] = []
        seen_orgs: List[str] = []

        for alias, canonical in self._organism_index:
            if alias in low and canonical not in seen_orgs:
                seen_orgs.append(canonical)

        if not seen_orgs:
            # 也许用户直接报了 target_id
            for tid in self.db.ids():
                if tid.lower() in low:
                    t = self.db.get(tid)
                    seen_orgs.append(t.organism)
                    mentions.append((t.organism, t.gene))
            if not seen_orgs:
                unknown.append(text.strip()[:40])
                return ParsedRequest(
                    raw_text=text,
                    target_ids=[],
                    mentions=[],
                    unknown_terms=unknown,
                    needs_clarification=True,
                    reply=(
                        "【假应答服务】未识别到支持的病原。当前本地库支持："
                        + "、".join(sorted(set(ORGANISM_ALIASES.keys())))
                        + "。请确认名称后重试。"
                    ),
                )

        # 在每个病原出现位置附近找基因词；找不到则取该病原默认（首个）靶点
        for organism in seen_orgs:
            gene = self._find_gene_near(low, organism)
            mentions.append((organism, gene))

        target_ids: List[str] = []
        detail_lines: List[str] = []
        for organism, gene in mentions:
            target = self.db.find(organism, gene)
            if target is None:
                target = self.db.find(organism)
            if target is None:
                unknown.append(f"{organism}/{gene}")
                continue
            if target.target_id not in target_ids:
                target_ids.append(target.target_id)
            detail_lines.append(f"- {target.organism} {target.gene}（{target.target_id}）")

        reply = self._compose_reply(text, target_ids, detail_lines)
        return ParsedRequest(
            raw_text=text,
            target_ids=target_ids,
            mentions=mentions,
            unknown_terms=unknown,
            needs_clarification=not target_ids,
            reply=reply,
        )

    def _find_gene_near(self, low: str, organism: str) -> Optional[str]:
        # 全句基因词扫描：口述通常是“甲流 PA、新冠 N”这类并列，直接收集
        # 句中出现的全部基因别名，再由 db.find 在该病原下匹配；
        # 匹配不到则返回 None 走默认靶点。
        for canonical_gene, aliases in GENE_ALIASES.items():
            for alias in sorted(aliases, key=len, reverse=True):
                if re.search(r"(?<![a-z0-9])" + re.escape(alias) + r"(?![a-z0-9])", low):
                    return canonical_gene
        return None

    def _compose_reply(
        self, text: str, target_ids: Sequence[str], detail_lines: Sequence[str]
    ) -> str:
        if not target_ids:
            return "【假应答服务】识别到病原但未匹配到本地靶点，请补充靶基因名称。"
        return (
            "【假应答服务·本地规则解析，未调用外部模型】\n"
            f"口述内容：{text.strip()}\n"
            f"解析出 {len(target_ids)} 个同管检测靶点：\n"
            + "\n".join(detail_lines)
            + "\n将按本地序列工具为整组靶点设计引物，并统一校核 Tm、"
            "二聚体、3' 端变异与扩增子长度间隔。"
        )

    def chat(self, text: str) -> Dict[str, object]:
        parsed = self.parse(text)
        return {
            "role": "assistant",
            "content": parsed.reply,
            "structured": {
                "target_ids": parsed.target_ids,
                "needs_clarification": parsed.needs_clarification,
                "unknown_terms": parsed.unknown_terms,
            },
            "engine": "mock-local-rules",
        }


def make_openai_chunk(client: MockLLMClient, messages: List[dict]) -> Dict[str, object]:
    """构造 OpenAI Chat Completions 兼容响应体。"""
    user_text = ""
    for m in reversed(messages):
        if m.get("role") == "user":
            user_text = str(m.get("content", ""))
            break
    result = client.chat(user_text)
    return {
        "id": "chatcmpl-mock-0001",
        "object": "chat.completion",
        "model": "mock-local-rules",
        "choices": [
            {
                "index": 0,
                "message": {"role": "assistant", "content": result["content"]},
                "finish_reason": "stop",
            }
        ],
        "structured": result["structured"],
    }


def build_handler(client: "MockLLMClient"):
    """构造绑定了指定客户端的 HTTP Handler 类（便于测试换端口）。"""

    class Handler(BaseHTTPRequestHandler):
        def _send(self, code: int, payload: dict) -> None:
            body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self) -> None:  # noqa: N802
            if self.path.rstrip("/").endswith("models"):
                self._send(200, {"object": "list", "data": [{"id": "mock-local-rules"}]})
            elif self.path.rstrip("/").endswith("health"):
                self._send(200, {"status": "ok", "engine": "mock-local-rules"})
            else:
                self._send(404, {"error": "not found"})

        def do_POST(self) -> None:  # noqa: N802
            if not self.path.rstrip("/").endswith("chat/completions"):
                self._send(404, {"error": "not found"})
                return
            length = int(self.headers.get("Content-Length", 0))
            raw = self.rfile.read(length) if length else b"{}"
            try:
                req = json.loads(raw.decode("utf-8") or "{}")
                messages = req.get("messages", [])
                if not isinstance(messages, list):
                    raise ValueError("messages 必须是数组")
                self._send(200, make_openai_chunk(client, messages))
            except (json.JSONDecodeError, ValueError) as exc:
                self._send(400, {"error": f"请求格式错误: {exc}"})

        def log_message(self, fmt: str, *args) -> None:  # 安静一点
            pass

    return Handler


def run_http_server(db: SequenceDB, host: str = "127.0.0.1", port: int = 8765) -> None:
    """启动 OpenAI 兼容的本地占位 HTTP 服务（标准库，零依赖）。"""
    client = MockLLMClient(db)
    server = ThreadingHTTPServer((host, port), build_handler(client))
    print(f"假应答 HTTP 服务已启动: http://{host}:{port}/v1/chat/completions (Ctrl+C 停止)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
