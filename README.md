# 多重 PCR 引物设计助手（离线版）

面向分子诊断公司同管多重 PCR 的引物设计工具。研发员口述要同管检测的病原与
靶基因，工具调用**本地序列工具**为整组靶点挑选引物，并统一校核：

- 同管所有引物的**退火温度 Tm 相近**（组内极差约束）
- **任意两条引物 3' 端不互补**形成二聚体（含自身二聚体、同靶点 F/R）
- 引物 **3' 端最后几个碱基不落在已知变异位点**上（种子区保护）
- 各扩增产物**长度拉开间隔**，保证电泳可分辨
- 候选组合极多时用回溯 + MRV + 增量剪枝搜索；凑不齐时给出**放宽哪条约束代价最小**的可解释建议

**全程纯 Python 标准库实现，零第三方依赖，实验室无外网可直接运行。**

## 目录结构

```
multiplex_pcr/
  __init__.py
  models.py        # 引物/引物对/靶点/解等数据结构，反向互补
  thermo.py        # GC、Tm（SantaLucia 最近邻热力学 + 盐校正，Wallace 兜底）
  dimer.py         # 3' 端互补扫描、自身二聚体、发夹
  constraints.py   # 全部设计阈值，一处可调，frozen dataclass
  sequence_db.py   # 本地 JSON 靶点库（序列 + 已知变异位点）
  candidates.py    # 单靶点引物/引物对枚举、质控、长度多样性 beam
  search.py        # 多靶点组合回溯搜索（MRV、几何前置剪枝、增量剪枝）
  relax.py         # 不可行时的逐轴/组合放宽代价分析
  llm.py           # 假模型应答：本地规则解析 + OpenAI 兼容 HTTP 占位服务
  cli.py           # 命令行入口
  data/targets.json# 合成演示序列（固定随机种子，非真实病原基因组）
scripts/
  generate_fixtures.py  # 重新生成合成序列夹具
tests/             # unittest 测试，含端到端独立约束核验
```

## 快速开始

需要 Python 3.8+，无任何依赖安装步骤。

```bash
# 1. （可选）重新生成合成序列；仓库已自带一份，固定种子可复现
python3 scripts/generate_fixtures.py

# 2. 跑测试
python3 -m unittest discover -s tests

# 3. 直接按靶点 ID 设计 4 重 PCR
python3 -m multiplex_pcr design fluA_pa sars_n rsv_f rnasep --top-k 2

# 4. 模拟研发员口述（中英文均可），经假应答服务解析后设计
python3 -m multiplex_pcr speak "同管测甲流PA、新冠N，加RNaseP内参"

# 5. 凑不齐时的放宽代价分析（这里用极端长度间隔制造不可行）
python3 -m multiplex_pcr --constraints-json '{"min_length_gap":400}' \
    relax fluA_pa sars_n rsv_f rnasep

# 6. 启动假模型 HTTP 占位服务（OpenAI /v1/chat/completions 兼容）
python3 -m multiplex_pcr serve --port 8765
```

## 约束条件（`Constraints`，均可 JSON 覆盖）

| 类别 | 字段 | 默认 | 含义 |
|---|---|---|---|
| 引物 | primer_len_min/max | 18–25 nt | 引物长度 |
| 引物 | gc_min/max | 35%–65% | GC 含量 |
| 引物 | tm_min/max | 58–62 ℃ | 单条 Tm 窗口 |
| 引物 | max_homopolymer | 4 | 连续相同碱基上限 |
| 引物 | hairpin_stem_min | 4 | 发夹茎区告警长度 |
| 变异 | seed_region | 5 nt | 3' 端保护区域，不得覆盖变异位点 |
| 扩增子 | amplicon_min/max | 70–500 bp | 产物长度区间 |
| 电泳 | min_length_gap | 30 bp | 同管产物两两最小长度间隔 |
| 同管 | tm_spread_max | 2.0 ℃ | 组内 Tm 极差 |
| 二聚体 | dimer_three_prime_max | 3 bp | 3' 端连续互补上限 |
| 二聚体 | dimer_total_matches_max | 10 | 错位总配对数上限 |

覆盖方式：全局参数 `--constraints-json '{"字段": 值, ...}'`，字段名见
`constraints.py`。注意该参数位于子命令之前。

## Tm 模型

采用 SantaLucia & Hicks (2004) 统一最近邻热力学表，盐校正用 SantaLucia 1998
的 `0.368·(N−1)·ln[Na+]`（浓度单位 mol/L，Mg/dNTP 按 Owczarzy 2004 折算进
等效一价阳离子）；序列异常短时退回 Wallace 经验法则。所有 Tm 按序列缓存。

## 二聚体判定

对两条 5'→3' 引物做全错位反平行扫描，分别记录：

- **3' 端连续互补长度**（两条引物各自的 3' 端分别度量）——决定聚合酶能否以
  对方为模板延伸，是最硬的二聚体指标；
- **最优错位总配对数**——衡量整体结合倾向。

G-T 摆动配对默认计入。自身二聚体在单条引物质控阶段拦截（两个阈值都查），
同靶点 F/R 在配对阶段拦截，跨靶点在组合搜索阶段增量拦截。

## 组合搜索与“凑不齐”的处理

1. 每个靶点枚举合格引物对，按扩增子长度分桶做**多样性 beam**（避免候选全挤
   在区间中部导致长度间隔几何无解）；
2. MRV 排序（候选最少的靶点先选），回溯中每选一对就增量检查 Tm 极差、长度
   间隔、与已选引物的二聚体；
3. 搜索前先做**长度几何前置剪枝**，理论长度域排不开发间隔即零成本否决；
4. 不可行时 `relax` 逐轴单独放宽并重搜，按归一化代价排序；单轴全失败则做
   可解锁感知的组合贪心。每条建议都附带实验室层面的风险说明，例如：
   - 放宽 Tm 极差 → 低 Tm 引物扩增效率下降、可能弱条带/丢靶；
   - 放宽长度间隔 → 电泳邻近条带难判读；
   - 放宽二聚体阈值 → 二聚体延伸风险，需 BLAST/实验验证（代价最高）；
   - 缩小变异保护区域 → 变异株漏检风险。

## 假模型应答服务

外网不通期间用确定性关键词规则替代真实 LLM，只做“口述文本 → 靶点清单”的
解析，不伪装智能推理：

- 进程内：`MockLLMClient.chat(text)` / `.parse(text)`；
- HTTP：`serve` 子命令暴露 OpenAI 兼容的
  `POST /v1/chat/completions` 与 `GET /v1/health`、`/v1/models`。

将来外网开通后，调用方只需把 base_url 指向真实网关、保持相同消息结构，
业务代码无需改动；解析规则位于 `llm.py` 的 `ORGANISM_ALIASES` /
`GENE_ALIASES`，可按内部命名继续扩充。

## 替换为真实序列

`data/targets.json` 为合成演示数据。接入内部 LIMS/参考序列库时，导出为：

```json
{
  "schema_version": 1,
  "targets": [
    {"target_id": "fluA_pa", "organism": "甲型流感病毒", "gene": "PA",
     "sequence": "ACGT...", "variants": [60, 87]}
  ]
}
```

`variants` 为正链 0 基变异坐标。用 `--db /path/to/targets.json` 指定。
