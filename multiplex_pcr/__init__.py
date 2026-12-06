"""多重 PCR 引物设计助手（离线、纯标准库）。

模块一览
--------
- models       引物/引物对/靶点等数据结构
- sequence_db  本地靶点序列与已知变异位点库
- thermo       GC 含量、Tm（最近邻热力学 + Wallace 兜底）
- dimer        3' 端互补、引物二聚体、发夹结构检测
- constraints  全部设计阈值，一处可调
- candidates   单靶点引物对枚举与质控
- search       多靶点组合搜索（回溯 + MRV + 增量剪枝）
- relax        可行解不存在时的逐轴放宽代价分析
- llm          假模型应答服务（本地解析 + OpenAI 兼容 HTTP 占位）
- cli          命令行入口
"""

__version__ = "1.0.0"
