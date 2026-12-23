# 检索、核验与质控标准操作规程（SOP）

- **版本号**：v1.0（2026-12-23 锁定框架）
- **时间窗**：主检索窗口 `2021-01-01` 至 `2027-03-31`（重点覆盖 2024–2026）；1977–2020 奠基性文献与历史锚点按谱系回溯入库并标明 `seed_retrospective`。
- **封库截断日**：`2027-03-31`（该日完成最后一轮 2027 Q1 补检与撤稿/版本状态全量刷新后冻结所有统计分母）。

---

## 一、核心概念与方法学红线

1. **Q1 三层归因口径**（避免将正常观测约束误称为“数据垃圾”）：
   - `L1_natural_complexity`：自然本体复杂度（跨尺度非线性、演化路径依赖、构象动态、涌现因果）；
   - `L2_observation_proxy`：观测与代理约束（破坏性静态采样、体外细胞系/动物代理失真、微操作隐变量、仪器技术噪声）；
   - `L3_incentive_pollution`：激励扭曲与人为污染（发表偏倚、QRPs、评估泄漏、私有库封锁、论文工厂与蓄意造假）。
2. **口径防滑坡红线**：
   - 严禁将图像/文本/表格**异常筛查信号**表述为“确认学术不端”或“全领域真实造假率”；
   - 严禁将**不可复现**直接等同于**造假**；
   - 严禁直接照抄前期头脑风暴笔记里的预印本二手数字——封库前每条进入正文定量论证的数值必须对照最新原文复核。
3. **两层文献池用途硬隔离**：
   - **Tier 2（120–200 篇）**：宽覆盖全景图与**确定性元数据统计**（年份、文献属性、四子领域分布、Crossref/OpenAlex 撤稿/更正占比）。**不得**拿未经人工逐篇锚点核查的 AI 抽取细粒度数值充当正文定量证据。
   - **Tier 1（40–70 篇）**：正文全部核心定量发现、边界判定与分母口径的唯一真源，**100% 要求人工核对原文定位锚点**（章节/页码/图表号 + ≤30 词原文短引）。

---

## 二、三层漏斗检索与筛选规程

### 第 1 步：固定检索与扩检（目标候选池 300–500+ 篇）
1. 使用 `python scripts/fetch_candidates.py` 对 `config/queries.json` 中的 4 组固定检索式（Q1 归因与基准、Q2 污染量化与扩散、Q3 去噪/原库/闭环、Q4 治理政策与综述评测）批量抓取 OpenAlex、Europe PMC 与 arXiv；
2. **OpenAlex 强制防漏规则**：检索组 Q2（撤稿、论文工厂与污染案例）在 OpenAlex 查询中**必须启用 `include_pulled=true`**，防止 2026 年 12 月新政默认隐藏已被撤稿或撤回的文献；
3. 人工补充 Ai2 Asta / Undermind 扩检结果及 `data/seeds/seed_papers.csv` 种子文献（及中文官方通报/政策原文）；
4. 剔除无有效 DOI 且无官方权威 URL 的条目，合并导出 `data/processed/candidates_for_asreview.csv` 与检索日志 `data/processed/search_log.json`。

### 第 2 步：本地主动学习初筛（产出 Tier 2：120–200 篇）
1. 将去重后的候选池导入 **ASReview LAB**（本地离线运行，保留 `.asreview` 筛选工程与导出记录）；
2. 纳入标准：与 Q1–Q4 或 AI 文献综述评测直接相关，提供可核验定量数据、机制边界、反例对照或一手监管/资助政策文本；
3. 排除标准：纯观点随笔无数据/政策依据、与生物医学及生命科学无关的泛 AI 论文、重复版本（预印本已正式见刊的保留最新同行评议版并记录映射）；
4. 通过初筛的条目登记入 `data/tier2/tier2_metadata.csv`。

### 第 3 步：确定性撤稿与版本状态核验（全量覆盖 Tier 2 与 Tier 1）
1. 从 Crossref 官方 GitLab 仓库（`https://gitlab.com/crossref/retraction-watch-data`）下载最新 `retraction_watch.csv` 至 `data/external/retraction_watch.csv`；
2. 运行 `python scripts/verify_status.py` 自动完成：
   - DOI 统一标准化（去前缀、转小写、去空白）；
   - 全量比对 Crossref `RetractionNature`（捕获 Retraction / Expression of Concern / Correction / Retract-and-Replace）、`RetractionDate` 与 `Reason`；
   - 批量查询 OpenAlex `is_retracted`、`is_pulled`、近 10 年引用趋势及预印本关联发表状态；
   - 对无 DOI 的政策/审计报告标记为 `url_manual_check` 并做人工官方源确认。

### 第 4 步：Tier 1 客观晋级规则（40–70 篇，防“挑樱桃”）
满足以下**硬配额 + 客观优先级**的条目晋级至 `data/tier1/tier1_extraction.csv`：
* **刚性配额**：
  - Q1 四大子领域（蛋白结构与对接、单细胞扰动、肿瘤临床前、AI 制药临床 II/III 期）各保底 **6–8 篇**；
  - Q2/Q3 污染量化与 6×6 边界矩阵（6 类方法）每类保底 **3–4 篇**；
  - Q4 制度与政策文本（国际 + 国内）保底 **6–8 篇**；
  - AI 科研/综述评测元方法基准保底 **4–6 篇**。
* **晋级优先级**：
  1. 能提供反例分离或边界判定的决定性定量锚点（或一手监管/资助法规）；
  2. 评估严谨度三项硬开关（防泄漏切分 / 简单或传统基线对照 / 外部独立验证或公开审计表）得分高；
  3. 2024–2026 核心新证据优先，早期奠基文献仅保留必要谱系锚点。

---

## 三、Tier 1 九栏结构化抽取与质控

`data/tier1/tier1_extraction.csv` 的全部字段与受控枚举定义见 `config/taxonomy.json`，人工核验须确保以下 9 个逻辑模块无一缺失：
1. **标识与链接**（`paper_id`, `first_author`, `year`, `title`, `doi`, `url`）；
2. **属性与确定性状态**（`source_type`, `verification_status`, `verified_date`）；
3. **归属坐标**（`module_tags`, `q1_layer`, `matrix_pollution_ids`, `matrix_method_ids`）；
4. **对象与数据形态**（`task_and_scale`, `negative_data_type`, `data_level`）；
5. **评估严谨度三开关**（`leakage_control`, `simple_baseline_cmp`, `external_validation`）；
6. **定量发现与口径三段式**（`key_metric`, `denominator_and_sample`, `metric_caliber`）；
7. **反例与局限性**（`counterexample_and_limitations`）；
8. **原文定位锚点**（`anchor_location`, `anchor_quote`——Tier 1 必填，引文 ≤30 词，杜绝无源断言）；
9. **一致性标记**（`qc_status`，受控 5 选 1：`dual_agreed` / `disputed_pending` / `anchor_verified` / `paywall_abstract_only` / `community_contested`）。

### 双路预抽取与分歧处理（可选辅助，人工终裁）
- 若在预抽取阶段使用两组异构模型（或两名组员盲抽），分别输出 `data/qc/dual_extract_a.csv` 与 `data/qc/dual_extract_b.csv`；
- 运行 `python scripts/qc_audit.py` 自动重点捕获四类高频错误：**预印本误标同行评议、分母/置信区间错配、风险筛查误称实锤造假、无原文锚点断言**；
- 一切分歧经人工对照原文裁定后写入 `data/qc/adjudication_log.csv`，并在正文 2.5 节透明公开分歧率、API 未匹配率与闭源仅摘要占比；
- 若在合法文献分析或检索过程中遇到付费墙或工具误拒等执行摩擦，统一记录于 `data/qc/operational_log.csv`，作为附录透明披露（不侵入正文主线）。
