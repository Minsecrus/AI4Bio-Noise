# AI4Bio-Noise

**课题名称**：自然复杂度与数据污染：AI4Biology 的去噪边界、闭环突破与制度缺口  
**课程定位**：中国科学技术大学本科生《“科学与社会”研讨课》结题研究项目（直接面向 2027 年春季终稿与答辩）  
**检索与状态封库日**：`2027-03-31`

## [研究母题与六个核心问题](docs/RESEARCH_QUESTIONS.md)

**AI 在生物学领域面临的困难，究竟有多少来自生物世界本身的复杂性，又有多少来自人类认识、测量、记录和传播生物学知识的方式？**

从这个母题出发，我们追问 AI 能否突破既有知识的局限，把过去被视为噪声的变异识别为可验证的生物学规律。

[六问原文与进度](docs/RESEARCH_QUESTIONS.md#六问与进度) · [接下来先做什么](docs/RESEARCH_QUESTIONS.md#接下来先做什么) · [研究命题索引](propositions/README.md) · [结题报告提纲](docs/REPORT_OUTLINE.md)

## 单项研究与辅助成果

**[两名医生读过以后，模型还能多找出多少分歧？](propositions/H034-independent-review/five/README.md)**　同一批 188 张胸片有 59 项异常判断分歧。给 47 个复核名额，两人投票选片期望命中 31 项，加入模型处理同票也命中 31 项。每人一张时多 1.11 项。调换五人分工会同时改变参照和增量。[结果图](propositions/H034-independent-review/five/five.png) · [同票复算](propositions/H034-independent-review/five/results/boundary.csv)

**[模型能从旧标签中挑出值得复核的胸片吗？](propositions/H034-independent-review/heldout/README.md)**　408 张留出片重现了旧表未标结节或肿块时的差异。每人一张后，高分组 9/38 复核为 YES，余下 5/117。全片每个征象各查 101 项，结节或肿块能查到 24/46 项分歧，气胸为 29/51。若全部反转，分歧分别净增 53 项和 43 项。[结果图](propositions/H034-independent-review/heldout/heldout.png) · [来源与限制](propositions/H034-independent-review/data/README.md) · [验证试算](propositions/H034-independent-review/README.md)

**[同一种蛋白的样品差异能否预测？](propositions/H032-sample-context/README.md)**　31 种蛋白中，补样品组成使平均概率误差下降 10.66%。去掉 CDK2，正确对应样品相对同蛋白内重分配的优势仅余 0.000082。[日期核查](propositions/H032-sample-context/dates/README.md)另查明后公开结构中有 178/264 在分界时已采集。

**[数据库升级，采用了模型建议吗？](propositions/H033-revision-direction/README.md)**　四个片段原子记录全变，扣除整体移动和转动后，78 个 Cα 仍全部最近于同号位置。没有按建议整段移动一位的证据。

**[临床研究结果在哪一步消失？](propositions/H008-outcome-visibility/README.md)**　追踪 6 项满 24 个月的试验。找到的两篇论文摘要均报告主要疗效，另有同一试验部分结果可在欧盟找回、另一部分从未开始的实例。

**[144 个旧正例只复核 36 个，模型能多找出几个？](propositions/H026-training-labels/backtest/README.md)**　距离与 2023 年观测合用能选中 11–12 个后来入表项。按推定行序再加模型分数为 13 个，按较严标准只多 0–1 个。[两项名次变化](propositions/H026-training-labels/backtest/backtest.png) · [两对分数错配的反例](propositions/H026-training-labels/backtest/witness.csv)

**[旧正例被质疑后，继续沿用会有多大影响？](propositions/H026-training-labels/legacy/impact/README.md)**　按公开成品表复算，假设删去四个直接复核未获支持的旧正例，16 份样本的指数上升 0.17%–0.55%。若按距离一次删去 148 项，又会删到后来入表且比值较高的记录。[逐样本比较](propositions/H026-training-labels/legacy/impact/impact.png) · [原图与复算的差距](propositions/H026-training-labels/legacy/impact/bars.csv)

**[三票是否投给了同一条记录？](propositions/H026-training-labels/ordering/README.md)**　原刊图 2A 的四条曲线可以逐点复现。[隐去行序仍能倒查每行的三个分数](propositions/H026-training-labels/ordering/recovery/README.md)。若另一份代码提示的样本配对成立，第三票再准也最多到 78.84%，距公开表 80.83% 还差 52 条。[十折平均和取整](propositions/H026-training-labels/ordering/rounding/README.md)解释不了这一差额，原始编号仍待核实。

**[IKKβ 的两个直接关系标签，实验依据一样吗？](propositions/H031-ikk-evidence/README.md)**　H031 找到审稿中并列的三个检测。S92 有直接体外支持，T8 和 S180 未获同等支持，T8 与 S92 在 SIGNOR 的直接关系字段却相同。另从补表复算 3,984 条背景肽段，核对图注和方法段的细胞来源出入。[证据图](propositions/H031-ikk-evidence/results/evidence.png) · [审稿时间线](propositions/H031-ikk-evidence/evidence.md) · [背景核对](propositions/H031-ikk-evidence/results/background.csv)

**[找到了旧激酶，还会漏掉哪一种？](propositions/H030-kinome-cases/README.md)**　H030 追查第 2、36、251 名的三条关系。AFK 前十在三处都找到旧酶，仅一处找到跨家族增录酶。追到一次审稿后补做的直接实验、一张依赖比较背景的定量图，以及一处选点理由与参考序列的差异。[比较图](propositions/H030-kinome-cases/results/cases.png) · [三条证据](propositions/H030-kinome-cases/evidence.md) · [70 个位点](propositions/H030-kinome-cases/results/coverage.csv)

**[Gemini 筛掉的 1,689 个 AFK 候选负例里，有多少是真的？](propositions/H029-kinome-negatives/README.md)**　H029 核查预印本和公开图谱，仍缺逐项删留决定。另在两版 OmniPath 中找到 86 条跨家族增录，核到直接证据的三条在 AFK 中排第 2、36、251。它们的筛选身份未知。[分母与排名图](propositions/H029-kinome-negatives/results/families.png) · [公开资料边界](propositions/H029-kinome-negatives/availability.md) · [逐项判读](propositions/H029-kinome-negatives/data/review.csv)

**[同一种蛋白出现不同构象，补上条件能预测哪一种吗？](propositions/H028-conditions/README.md)**　H028 复算 31 种激酶的 264 条后期结构。蛋白等权时，加入构建体和结晶记录，四类概率误差从 0.518 到 0.526。再加测后的晶格信息，降到 0.458。逐条区分的收益集中在少数蛋白。[比较图](propositions/H028-conditions/results/conditions.png) · [Gemini 与 AlphaFold 的四项合作证据](propositions/H028-conditions/deepmind.md) · [CASP17 成对估读](propositions/H028-conditions/results/casp.png)

**[用一个模型预测查错，会不会误伤少数状态？](propositions/H027-rare-states/README.md)**　H027 在 10 种人类激酶中各选两种后来再现的构象。单个预测与历史少数状态分歧 10/10，与历史多数状态分歧 3/10。收紧历史分类条件后有两例反向。真实纠错工具的分组误报率仍未知。[逐对比较图](propositions/H027-rare-states/results/pairs.png) · [局部拟合](propositions/H027-rare-states/results/density.csv) · [实际警报核对](propositions/H027-rare-states/data/crosswalk.csv)

**[当模型不同意训练基准，后来哪边得到支持？](propositions/H026-training-labels/README.md)**　H026 追踪 1,233 个可唯一定位的酵母训练负例。按公开程序推定的行序，模型判阳组后来同位置入表 12/333，判阴组 0/900。另有 5 个旧表外位置获直接验证，后来名单仅指到其中 1 个。[对照图](propositions/H026-training-labels/results/labels.png) · [行序限制](propositions/H026-training-labels/data/README.md) · [四个旧正例的直接复核](propositions/H026-training-labels/history.md)

**[旧表优先，能多找到什么，又会漏掉什么？](propositions/H025-old-labels/README.md)**　H025 固定 206 个复查名额。优先旧标记让后续总命中从 50 增至 79，来自旧表外的命中从 31 降至 13。若只找表外线索，筛掉一类复算误报再等额补齐，命中从 33 降至 16，随机换出同量再补齐的期望为 19.10。[名额比较图](propositions/H025-old-labels/results/budget.png) · [历史证据与局限](propositions/H025-old-labels/data/README.md)

**[旧表未标记的位置，后来得到支持了吗？](propositions/H024-later-evidence/README.md)**　H024 用 2019 年公开分数先选出 206 个酵母位置。2024 年另一种方法指到其中 33 个，同背景、相近覆盖量的对照折合约 3 个。旧表用于评价，仍缺模型促成知识修订的证据。[位置与区域比较图](propositions/H024-later-evidence/results/later.png) · [逐项结果](propositions/H024-later-evidence/results/candidates.csv)

**[哪些位置的条件差异可以预测？](propositions/H023-known-sites/README.md)**　H023 对齐 369 个历史标记位置。六份材料覆盖都至少为 10 的 158 个位置上，逐位置预测比统一预测标记组均差少错 23.44%，放宽到全部标记位置反而多错 18.82%。[分组图](propositions/H023-known-sites/results/contrast.png) · [正文分母与补充表核对](propositions/H023-known-sites/data/README.md)

**[测量错误里藏着什么信号？](propositions/H022-error-information/README.md)**　对 97 对已知状态的材料，加入识别错误和质量分后，排对两种状态的位置由 49 个增至 96 个。另在 61,163 个酵母位置上，阴性对照也能预测野生型的模型得分，却很难从旧差值预测两组得分的新差值。[状态配对](propositions/H022-error-information/results/pairs.png) · [重复测量](propositions/H022-error-information/results/repeats.png)

[H021 · 可重复的异常能支持多大的科学主张？](propositions/H021-anomaly-evidence/README.md)　重查第 5、10、11、28、119 号猜想，结合独立复核中一个保留的信号与一个由测量偏差解释的现象，区分可复查的差异与尚待裁决的机制。

**[修改清单审核工具](link_audit/README.md)**　把拟写入的 ID 修改交给工具抽样，用[离线核验页](link_audit/reviewer.html)独立查源，得到新增、纠正、净增区间和逐条建议。Windows 可双击 [demo.cmd](link_audit/demo.cmd)，也可在仓库根目录运行 `python -X utf8 -m link_audit demo --open`。

[H020 · 核验预算有限，能判断这批修改该不该写入吗？](propositions/H020-link-audit/README.md) 在主模拟中，按票数比例分层把净增估计的均方根误差降低 3.99%，未观察到暂停或放行判断的改善。[另测接近打平的情况](propositions/H020-link-audit/results/boundary.png)，7,545 条提案若只会多错 3 条，随机核验 500 条后证据不足的概率达到 99.37%。

[H019 · 审核者同样准确、同样常达成一致，多数票能否产生相反后果？](propositions/H019-review-dependence/README.md) 即使每张票和每个人的误拒、误放次数都相同，两种可能的真值分配也能让多数票分别减少 3,611 次、增加 1,455 次错链。另用 PRISM 历史读数[重放三张规则票](propositions/H019-review-dependence/results/decisions.png)，比较查分歧与同额随机查源。

[H018 · 留多少原始记录，才能及时发现错链增加？](propositions/H018-monitoring/README.md) 在十轮复核的主模拟中，独立核验预算上限同为工作库的 1%。随机留档的十轮检出率为 22.62%，从实际复核名单抽查为 99.997%。另测[多快能报出](propositions/H018-monitoring/results/timing.png)和[按预测误差报警会误拦多少正确修改](propositions/H018-monitoring/results/proxy.png)。

[H017 · 模型参与清洗，为什么越改越准，错链却越来越多？](propositions/H017-feedback-loop/README.md) 在 PRISM 历史读数上模拟十轮复核。分歧优先、复核者有一半概率听从模型时，当前库的拟合误差下降 31.06%，错链率从 10.00% 升到 13.71%。留出板上的旧值重建误差连续八轮回升，末轮仍略低于起点。[逐轮图](propositions/H017-feedback-loop/results/rounds.png)与[听从概率对照](propositions/H017-feedback-loop/results/rates.png)属于单独的探索性分析。

[H016 · 只能复核 1%，应先查哪些记录？](propositions/H016-audit-budget/README.md) PRISM 随机错链一成，每批复核 241 条。按特征距离查，平均找到 76.04 条错误。按两种预测的分歧查，只找到 33.58 条，挽回的预测损失却是前者的 5.33 倍。

[H015 · 同样错一成，为什么模型排名会反转？](propositions/H015-error-structure/README.md) 在 PRISM 再测任务中，随机指错 10% 的旧记录，按标识取回比按特征匹配的均方误差低 3.43%。把同样多的错误集中到旧读数绝对值最大的一成，误差反而高 1.13%。这是固定两套预测规则的错链敏感性检验，真实错链率未知。

[一条异常记录的三种去向](propositions/SYNTHESIS.md)汇总清洗、纠错与发现的证据。[H011](propositions/H011-correction-vs-deletion/README.md)复算纠正能多保留多少有复核支持的记录，[H012](propositions/H012-anomaly-followup/README.md)追踪 Genome Gazing 的异常解释和实验支持范围。

[H014](propositions/H014-replicate-generalization/README.md) 检验同一组合的重复读数如何改变模型选择。[在其他组调权后再测试](propositions/H014-replicate-generalization/results/weights.md)，允许 80% 重叠的验证在 PRISM、NCI HTS384 和 GDSC 都提高了未见组合的预测误差，降低了同组合再测的误差。另在 PRISM [区分是否见过与能否找回旧记录](propositions/H014-replicate-generalization/results/routing.md)。[H013](propositions/H013-layer-separation/README.md) 核对 37 组评估与测量参照的可比性，[H002](propositions/H002-citation-retention/README.md) 检查集中撤稿与配对方式对引用结果的影响。这些探索材料与正式文献池分开。

[2026 年 12 月 26 日数据质量审计](docs/audit/README.md) 汇总候选编号、原文版本、统计分母和引文时间窗的核查结果。引用旧备忘录中的数值前，请先查看[口径更正](docs/audit/anchors.md)。[H005 公开资料复算](propositions/H005-cleaning-coverage/results/audit.md)已区分测量点、实验对、数据集和对象四种计数。

[命题索引](propositions/README.md) 按问题组织证据、分析和结果。第一项 [H001 · 移除撤稿来源后，表内比较会改变吗？](propositions/H001-retracted-comparisons/README.md) 从 9 篇施引论文出发，保留可重算的数值、不能重算的理由及原表位置。

---

## 一、研究边界与核心升级

1. **红线界定**：本项目为纯公开文献、基准报告与政策文本的系统证据合成研究——**不训练模型、不自造合成数据、不开展算法或湿实验复现、不做裸问 LLM 撤稿记忆测试、不推定未撤稿作者动机**。
2. **脚本定位**：`scripts/` 下的 Python 脚本仅用于**固定检索留痕、DOI 标准化、Crossref/OpenAlex 确定性撤稿状态核验、表结构与分歧审计及封库图表绘制**；核心流程仅依赖 Python 标准库（Python 3.10+ 开箱运行）。
3. **两层文献池统计隔离（防方法学反噬）**：
   - **Tier 2（宽覆盖全景库，120–200 篇）**：仅用于领域分布全景与 Crossref/OpenAlex 确定性元数据统计，不拿未人工全核的 AI 抽取数值作为正文论据。
   - **Tier 1（核心精核库，40–70 篇）**：正文引用的全部核心定量论据与边界判定，必须 100% 经人工回查原文定位锚点（章节/页码/图表号 + ≤30 词原文短引）。

---

## 二、目录结构

```text
AI4Bio-Noise/
├── config/
│   ├── queries.json                  # 4 组固定检索式与检索参数（含 OpenAlex include_pulled 开关）
│   └── taxonomy.json                 # 受控枚举词表（Q1 三层归因、6×6 矩阵坐标、证据与口径标签）
├── docs/
│   ├── RESEARCH_QUESTIONS.md         # 母题、六问、已有证据与下一步工作
│   ├── SOP.md                        # 检索、初筛、确定性核验、9 栏抽取与质控操作规程
│   ├── REPORT_OUTLINE.md             # 升级版结题报告蓝图（三层归因 + 原创五步实证 + 5 张核心图）
│   ├── RESEARCH_MEMO.md              # 12 月 25 日研究备忘录
│   └── audit/                        # 12 月 26 日数据审计、证据对应表与口径更正
├── data/
│   ├── seeds/seed_papers.csv         # 种子文献登记表（入库前须逐篇回查最新原文版本与 DOI）
│   ├── raw/                          # 原始检索导出与检索留痕日志
│   ├── external/                     # 放置 Crossref retraction_watch.csv（见该目录 README）
│   ├── tier2/tier2_metadata.csv      # 宽覆盖元数据与确定性状态表
│   ├── tier1/tier1_extraction.csv    # 核心精核 9 栏结构化抽取总表（正文定量唯一真源）
│   ├── qc/                           # 双路预抽取比对、分歧仲裁日志与执行观察日志
│   └── processed/                    # 脚本产出的核验汇总、PRISMA 流转数与封库快照
├── scripts/
│   ├── common.py                     # DOI 标准化、受控词表加载、CSV/HTTP 工具
│   ├── fetch_candidates.py           # 固定检索（OpenAlex / Europe PMC / arXiv）、同题+DOI双层去重与 ASReview 导出
│   ├── verify_status.py              # Crossref CSV + OpenAlex 批量确定性撤稿/更正/版本核验
│   ├── screen_candidates.py          # 可审计规则初筛与 PRISMA 排除日志生成，产出 Tier 2 宽覆盖表
│   ├── download_oa_pdfs.py           # 候选池 OA PDF 与 PMC OAI-PMH v1 全文断点续传拉取
│   ├── fetch_elsevier_fulltext.py    # 官方 ScienceDirect TDM API 全文拉取（严格校验 <body> 节点，读 .env）
│   ├── fetch_springer_nature.py      # 官方 Springer Nature OA/Meta API 全文与元数据拉取（读 .env）
│   ├── fetch_tier1_gaps.py           # Tier 1 缺口文献官方 OA/TDM API 拉取（零 Cloudflare 交互）
│   ├── analyze_retraction_watch.py   # Retraction Watch 全库（74,876 条）撤稿原因与滞后统计
│   ├── audit_ghost_citations_and_sync_gap.py # OpenAlex 撤稿标记快照与撤稿原因构成
│   ├── audit_citation_decay_v3_controlled.py # 旧版未配对引文快照，配对分析见 H002
│   ├── audit_citing_venues_mechanism.py      # 1,981 条撤稿后施引关系的来源和 PubMed 收录情况
│   ├── audit_citation_context_qualitative.py # 撤稿后活跃 OA 论文正文/对比表逐字引文语境审计
│   ├── audit_project.py              # 复核数据快照、跨表对应、候选文件和实证报告
│   ├── qc_audit.py                   # 强 Schema 校验、Tier 1 锚点检查、双路分歧率与 PRISMA 统计
│   └── make_figures.py               # 从封库与实证数据一键生成 5 张核心图表
├── figures/                          # 自动导出的高分辨率图表
├── propositions/                     # 每项可检验命题及其证据、分析与结果
├── link_audit/                       # 探索性工具，离线抽样、查源核验、批次报告
└── report/
    └── final_report_template.md      # 中科大官方结题报告 Markdown 模板
```

---

## 三、快速上手

复核当前快照时，先在仓库根目录运行 `python -B -X utf8 scripts/audit_project.py --check`。此命令不联网、不改表。下方的检索及抽取命令用于新一轮工作，会写入数据目录。

> 核心检索、元数据核验和命题小表复算只用 Python 标准库。绘图需要 `matplotlib`，本地 PDF 核查需要 PyMuPDF，H014 至 H019 的原件复算需要 NumPy。

```powershell
# 1. 试跑检索配置检查（不发网络请求）
python scripts/fetch_candidates.py --dry-run

# 2. 按固定检索式抓取候选池并导出 ASReview 兼容 CSV（按需加 --mailto your@mail.ustc.edu.cn 走 OpenAlex 礼貌池）
python scripts/fetch_candidates.py --groups Q1 Q2 Q3 Q4 --per-source 80 --mailto your@mail.ustc.edu.cn

# 3. 对种子表 / Tier 2 / Tier 1 做确定性撤稿与版本状态核验
#    先将 Crossref retraction_watch.csv 下载到 data/external/retraction_watch.csv
python scripts/verify_status.py --input data/tier2/tier2_metadata.csv --rw-csv data/external/retraction_watch.csv --output data/processed/tier2_verified.csv

# 4. 运行 9 栏抽取 Schema 校验、双路分歧审计与 PRISMA 统计
python scripts/qc_audit.py --tier1 data/tier1/tier1_extraction.csv --tier2 data/tier2/tier2_metadata.csv --pass-a data/qc/dual_extract_a.csv --pass-b data/qc/dual_extract_b.csv --out-dir data/processed

# 5. 安装 matplotlib 后从数据快照生成 5 张核心图表
pip install -r requirements.txt
python scripts/make_figures.py --summary data/processed/qc_summary.json --out-dir figures
```

---

## 四、关键时间节点

- **2027-01**：执行 4 组固定检索 + 种子文献归集，经 ASReview LAB 初筛产出 300–500+ 候选池；
- **2027-02 – 03-15**：建立 Tier 2（120–200 篇）确定性元数据全景表，并完成 Tier 1（40–70 篇）原文定位锚点精核；
- **2027-03-31**：执行 2027 Q1 补检，一键重跑 `verify_status.py` 与 `qc_audit.py`，**冻结全库数据与分母**；
- **2027-04**：依据冻结数据撰写 `report/final_report_template.md` 并出图、交叉互审；
- **2027-05**：小班结题答辩与终稿归档。
