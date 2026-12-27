# H013 拆层表

由 [analyze.py](../analyze.py) 离线生成，规则见 [protocol.md](../protocol.md)。
差值的单位是各指标自身的单位，表示到完美值的距离之差；区间值按保守端解读。
“比较行”为校正值；标 `(报告值)` 的阶梯没有校正行，直接以报告值对上限。

| 阶梯 | 指标 | 方法与比较条件 | 人为水分 | 测量上限条件（级） | 测量限制 | 剩余差距 | 遮住份额下限 |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: |
| drug-1<br>(drug) | RMSE (pK单位) | Pafnucy(重训)：仅换训练集为PDBbind CleanSplit(去除711个泄漏复合物 | 0.438 | 跨实验室/混源: ChEMBL v12公开Ki数据独立重复测量, 对间差标准差(（B） | 0.54 | 0.944（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | Pafnucy(重训)：仅换训练集为PDBbind CleanSplit(去除711个泄漏复合物 | 0.438 | 跨实验室/混源: ChEMBL公开IC50数据独立重复测量, 对间差sigma(（B） | 0.68 | 0.804（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | Search top5 complexes(近邻基线)：同上基线, 训练库换CleanSplit | 0.131 | 跨实验室/混源: ChEMBL v12公开Ki数据独立重复测量, 对间差标准差(（B） | 0.54 | 1.108（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | Search top5 complexes(近邻基线)：同上基线, 训练库换CleanSplit | 0.131 | 跨实验室/混源: ChEMBL公开IC50数据独立重复测量, 对间差sigma(（B） | 0.68 | 0.968（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | GEMS(图神经网络+语言模型嵌入)：换CleanSplit训练, 其余不变 | 0.085 | 跨实验室/混源: ChEMBL v12公开Ki数据独立重复测量, 对间差标准差(（B） | 0.54 | 0.768（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | GEMS(图神经网络+语言模型嵌入)：换CleanSplit训练, 其余不变 | 0.085 | 跨实验室/混源: ChEMBL公开IC50数据独立重复测量, 对间差sigma(（B） | 0.68 | 0.628（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | GenScore(重训)：换CleanSplit重训 | — | 跨实验室/混源: ChEMBL v12公开Ki数据独立重复测量, 对间差标准差(（B） | 0.54 | 0.822（仅平行读数） | — |
| drug-1<br>(drug) | RMSE (pK单位) | GenScore(重训)：换CleanSplit重训 | — | 跨实验室/混源: ChEMBL公开IC50数据独立重复测量, 对间差sigma(（B） | 0.68 | 0.682（仅平行读数） | — |
| drug-2<br>(drug) | Pearson R | Search top5 complexes(近邻基线)：训练库换CleanSplit | 0.063 | 跨实验室/混源公开Ki数据噪声下的大数据集最大可能R²（B） | 0.1 | 0.247（仅平行读数） | — |
| drug-2<br>(drug) | Pearson R | Pafnucy(重训)：换CleanSplit重训 | — | 跨实验室/混源公开Ki数据噪声下的大数据集最大可能R²（B） | 0.1 | 0.154（仅平行读数） | — |
| drug-2<br>(drug) | Pearson R | GenScore(重训)：换CleanSplit重训 | — | 跨实验室/混源公开Ki数据噪声下的大数据集最大可能R²（B） | 0.1 | 0.12（仅平行读数） | — |
| drug-2<br>(drug) | Pearson R | GEMS：换CleanSplit训练 | — | 跨实验室/混源公开Ki数据噪声下的大数据集最大可能R²（B） | 0.1 | 0.097（仅平行读数） | — |
| drug-3<br>(drug) | 两两RMSE (kcal/mol) | FEP+(OPLS4)（报告值）：回顾性基准, 作者重新精备蛋白/配体输入结构后的FEP+表现; 物理方法 | — | 跨检测(cross-assay)重复: 同一系列化合物在至少两个独立试验中测得的（B） | 0.91 | 0.34（仅平行读数） | — |
| drug-3<br>(drug) | 两两RMSE (kcal/mol) | FEP+(OPLS4)（报告值）：回顾性基准, 作者重新精备蛋白/配体输入结构后的FEP+表现; 物理方法 | — | 同一试验内重复(技术/批内): 由350个化合物15个试验的报告SD换算的两次测（B） | 0.33 | 0.92（仅平行读数） | — |
| drug-3<br>(drug) | 两两RMSE (kcal/mol) | FEP+(OPLS4)（报告值）：回顾性基准, 作者重新精备蛋白/配体输入结构后的FEP+表现; 物理方法 | — | Covid Moonshot子集(调查中最大公开数据集), 含处于检测上限/下限（B） | 0.85 | 0.4（仅平行读数） | — |
| drug-3<br>(drug) | 两两RMSE (kcal/mol) | FEP+(OPLS4)（报告值）：回顾性基准, 作者重新精备蛋白/配体输入结构后的FEP+表现; 物理方法 | — | 同一子集, 去除超出检测限的截断值后（B） | 0.79 | 0.46（仅平行读数） | — |
| drug-4<br>(drug) | Kendall τ | FEP+(OPLS4)（报告值）：同drug-3的回顾性FEP+基准 | — | 跨检测独立试验间排序一致性（B） | 0.29 | 0.2（仅平行读数） | — |
| drug-5<br>(drug) | Kendall τ(独立试验间) | （无可比较行） | — | IC50, 仅活性过滤(最低限度清洗), 跨论文/跨实验室混合（A） | 0.49 | — | — |
| drug-5<br>(drug) | Kendall τ(独立试验间) | （无可比较行） | — | IC50, 最大化自动清洗(同单位/无变体/同文去重等)（A） | 0.29 | — | — |
| drug-5<br>(drug) | Kendall τ(独立试验间) | （无可比较行） | — | Ki, 仅活性过滤（A） | 0.57 | — | — |
| drug-5<br>(drug) | Kendall τ(独立试验间) | （无可比较行） | — | Ki, 最大化自动清洗（A） | 0.73 | — | — |
| drug-5<br>(drug) | Kendall τ(独立试验间) | （无可比较行） | — | Ki, 最大化清洗+人工溯源剔除239个问题试验（A） | 0.33 | — | — |
| drug-6<br>(drug) | 阶段成功率(%) | AI驱动药物发现(>100家AI原生Biotech管线汇总)（报告值）：I期: 2023年底前完成I期的AI发现分子 | — | 未找到 | — | — | — |
| drug-6<br>(drug) | 阶段成功率(%) | AI驱动药物发现(同上)（报告值）：II期: 同口径完成II期者 | — | 未找到 | — | — | — |
| preclinical-1<br>(preclinical) | Pearson r(预测 vs 实测 lnIC5 | DIPK(深度学习)：同一模型、同一 LPO 预测,改为按药物分组计算组内相关(剔除药物均值效 | 0.35 | 未找到 | — | — | — |
| preclinical-1<br>(preclinical) | Pearson r(预测 vs 实测 lnIC5 | DIPK(深度学习)：对照条件:按细胞系分组计算组内相关(药物均值方差仍保留在组内) | 0.02 | 未找到 | — | — | — |
| preclinical-2<br>(preclinical) | R2(真实 vs 预测 lnIC50) | DIPK(深度学习)：LCO(未见细胞系)+ 归一化指标(真/预测值均减去药物与细胞系均值效应 | — | 未找到 | — | — | — |
| preclinical-2<br>(preclinical) | R2(真实 vs 预测 lnIC50) | Random Forest(调参)：LCO(未见细胞系)+ 归一化指标 | — | 未找到 | — | — | — |
| preclinical-2<br>(preclinical) | R2(真实 vs 预测 lnIC50) | 所有被测模型：LTO(未见组织)+ 归一化指标;原文给出的是上界 | — | 未找到 | — | — | — |
| preclinical-2<br>(preclinical) | R2(真实 vs 预测 lnIC50) | 所有被测模型(含用分子指纹/MolGNet 药物特征者)：LDO(未见药物) | — | 未找到 | — | — | — |
| preclinical-3<br>(preclinical) | 归一化 Pearson(减去均值效应后,预测 v | Random Forest(调参)：LTO:整个组织不出现在训练集,超参亦面向 LTO 调优 | 0.14 | 未找到 | — | — | — |
| preclinical-4<br>(preclinical) | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练)：preserved-site 交叉验证(凸优化把每个站点隔离到单一折,并 | 0.291 | 未找到 | — | — | — |
| preclinical-5<br>(preclinical) | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练)：preserved-site 交叉验证(凸优化把每个站点隔离到单一折,并 | 0.104 | 未找到 | — | — | — |
| preclinical-6<br>(preclinical) | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练)：preserved-site 交叉验证(凸优化把每个站点隔离到单一折,并 | 0.274 | 未找到 | — | — | — |
| preclinical-7<br>(preclinical) | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练)：preserved-site 交叉验证(凸优化把每个站点隔离到单一折,并 | 0.263 | 未找到 | — | — | — |
| preclinical-8<br>(preclinical) | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练)：preserved-site 交叉验证(凸优化把每个站点隔离到单一折,并 | 0.076 | 未找到 | — | — | — |
| preclinical-9<br>(preclinical) | 重复成功率(同向且显著,%) | 独立实验室按原方案重复实验：预注册、完整结果报告的跨实验室重复(消除重复实验侧的发表偏倚与选择性报告 | — | 若原效应量估计准确,按各重复实验的统计功效期望的成功率(Mathur & Van（A） | 13 | 44 | — |
| protein-1<br>(protein) | 成功率（配体重原子对称感知RMSD<=2A的预测 | DiffDock：同一样本、同一指标，加物理合理性要求：RMSD<=2A且通过全部Pose | 25 | 未找到 | — | — | — |
| protein-1<br>(protein) | 成功率（配体重原子对称感知RMSD<=2A的预测 | DiffDock：再去训练泄漏：换为PoseBusters Benchmark集（2021 | — | 未找到 | — | — | — |
| protein-1<br>(protein) | 成功率（配体重原子对称感知RMSD<=2A的预测 | AutoDock Vina：同一样本加PB-valid物理检查 | 2 | 未找到 | — | — | — |
| protein-1<br>(protein) | 成功率（配体重原子对称感知RMSD<=2A的预测 | AutoDock Vina：无泄漏的PoseBusters Benchmark集；正文同一数值同时代 | — | 未找到 | — | — | — |
| protein-2<br>(protein) | AUROC | ESMC（SAE特征PPI打分）：换Flock Leaked集：显式文献挖掘负样本（非随机对），但目标在共 | — | 未找到 | — | — | — |
| protein-2<br>(protein) | AUROC | ESMC（SAE特征PPI打分）：Flock Leakage-Free集：显式负样本+时间截止+序列与接口 | — | 未找到 | — | — | — |
| protein-3<br>(protein) | GDT_TS | CASP14最优模型（AlphaFold2主导，group （报告值）：盲测；最优模型对目标难度的趋势线：易端起点约95、难端约85 | — | 历届CASP趋势线在Y轴（最易目标）的截距约90；作者称因实验误差与伪影GDT_（B） | 10 | -5（仅平行读数，可能已到上限） | — |
| protein-4<br>(protein) | Kendall tau | CASP16最优参赛组（报告值）：盲测两阶段；按各数据集测量数加权的最高平均tau（摘要中最大tau=0. | — | 假设3x IC50实验不确定度（对数标度SD=0.66 kcal/mol）对实验（A） | 0.27 | 0.34 | — |
| protein-5<br>(protein) | LDDT-LP>0.8的系统占比（%） | AlphaFold3：仅计冗余聚类代表（去除测试集内相似系统的重复计数） | 5 | 未找到 | — | — | — |
| protein-6<br>(protein) | RMSE（pK单位） | Pafnucy（Graber等按原作者流程以PDBbind ：仅换训练集为PDBbind CleanSplit（结构化过滤去训练-测试 | 0.438 | 未找到 | — | — | — |
| single_cell-1<br>(single_cell) | Perturbation Discriminat | （无可比较行） | — | 拆半重复: 每个扰动与对照的细胞各随机分两半, 一半预测另一半, 各用自己的对照（A） | 0.016 至 0.077 | — | — |
| single_cell-10<br>(single_cell) | DEG分数加权R2w(Delta), 参照为全扰 | GEARS(MSE损失训练)：校准评估: Delta参照从对照细胞改为全扰动均值(去系统性对照偏倚)+ | — | 未找到 | — | — | — |
| single_cell-11<br>(single_cell) | 绝对表达谱Pearson相关 | （无可比较行） | — | 独立生物学重复板Plate 6 vs Plate 14, 匹配(细胞系,药物,剂（B） | 0.025 | — | — |
| single_cell-12<br>(single_cell) | DE基因重合准确率(top-N重合) | PerturbNet(13模型中最优)：以DE恢复类指标替代绝对表达相关作为主读出; 模型与数据不变 | — | 未找到 | — | — | — |
| single_cell-13<br>(single_cell) | 扰动平均表达谱相关(中位r) | （无可比较行） | — | 同一细胞系在day 8与day 6两次取样(跨时间点+跨批次重复, 非纯技术重复（B） | 0.5 | — | — |
| single_cell-14<br>(single_cell) | 重复间gamma相关r | （无可比较行） | — | 生物学重复筛选(day 6-16富集)间比较; 残差>0.2的50个离群基因被置（A） | 0.06 | — | — |
| single_cell-15<br>(single_cell) | 低/高CIN二分类ROC-AUC(随机=0.5) | scGPT(微调)：Systema框架: 以扰动centroid为参照、用预测centroi | — | 未找到 | — | — | — |
| single_cell-2<br>(single_cell) | 表达误差(平方误差, 相对无变化预测归一) | （无可比较行） | — | 对采样噪声做了校正后的表达误差, 同一拆半重复（A） | 0.025 至 0.069 | — | — |
| single_cell-3<br>(single_cell) | 倍数变化误差(无变化预测=1) | （无可比较行） | — | 拆半重复: 倍数变化来自两半, 显著基因与分母来自完整参照（A） | 0.36 至 0.45 | — | — |
| single_cell-4<br>(single_cell) | 显著基因集一致性(Jaccard指数) | （无可比较行） | — | 拆半重复, 两半各自做显著性检验后比较显著基因集（A） | 0.57 至 0.65 | — | — |
| single_cell-5<br>(single_cell) | 方向保真度yield(正确方向数/max(预测显 | （无可比较行） | — | 拆半重复（A） | 0.17 至 0.26 | — | — |
| single_cell-6<br>(single_cell) | top-50 DE基因重合率 | 九个模型(六预测器+三参考基线)的平均：用STACK对照表达嵌入引导的留出供体划分, 拉大测试背景与训练背景距离 | — | 未找到 | — | — | — |
| single_cell-7<br>(single_cell) | PDCorr(相对匹配对照的表达变化相关) | 九个模型全部：同single_cell-6的STACK引导OOD划分 | — | 未找到 | — | — | — |
| single_cell-8<br>(single_cell) | top-50 DE基因重合率 | 九个模型全部：组合中两个单基因都在训练中出现过(two-seen), 但该组合本身未见 | — | 未找到 | — | — | — |
| single_cell-9<br>(single_cell) | PDCorr | （无可比较行） | — | 未找到 | — | — | — |

每个子领域的阶梯数：protein 6，single_cell 15，preclinical 10，drug 6。

## 方向性记录

- **preclinical-10**（preclinical，中位标准化均数差(SMD)）：无方向与完美值，只作方向性记录，见数据表各行注释。
