# H013 · 同一指标能比较到哪一步

由 [分析脚本](../analyze.py) 根据[合并表](../data/ladders.csv)生成。见[判定规则](../protocol.md)。

共 102 行、37 条阶梯。分母按阶梯去重，每条阶梯可含多种方法。同一论文或同一对数值可能复用。

| 检查 | 阶梯数 | 编号 |
| --- | ---: | --- |
| 四种角色均有登记，暂不论可比性 | 2 | preclinical-1, protein-2 |
| 可作同方法、同指标 A 级评估差 | 8 | drug-1, drug-2, preclinical-4, preclinical-5, preclinical-6, preclinical-7, preclinical-8, protein-6 |
| 可与重复读数并列，但样本或论文不同 | 2 | drug-3, drug-4 |
| 有同口径的 A 级模型与重复读数比较 | 0 | — |
| 可按原规则计算遮蔽份额下限 | 0 | — |

## 同方法对照与重复测量

评估差为校正后到理想值的距离减去校正前距离，正值表示校正后表现下降。它也可能包括训练样本量或分布变化。重复读数只作参照，不能直接当作预测极限。空格以破折号表示，不能按零处理。

| 阶梯 | 指标 | 方法 | 报告值 | 校正值 | 评估差 | 重复测量参考 | A 级差距 | 遮蔽份额下限 |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| drug-1 | RMSE (pK单位) | Pafnucy（重训） | 1.1280 | 1.4836 | 0.3556 | — | — | — |
| drug-1 | RMSE (pK单位) | Search top5 complexes(近邻基线) | 1.517 | 1.648 | 0.131 | — | — | — |
| drug-2 | Pearson R | Search top5 complexes(近邻基线) | 0.716 | 0.653 | 0.063 | — | — | — |
| drug-3 | 两两RMSE (kcal/mol) | FEP+(OPLS4) | 1.25 | — | — | 0.91（B）跨检测相对结合自由能的两两 RMSE，62 对检测 | — | — |
| drug-3 | 两两RMSE (kcal/mol) | FEP+(OPLS4) | 1.25 | — | — | 0.85（B）Covid Moonshot子集(调查中最大公开数据集), 含处于检测上限/下限的截断值 | — | — |
| drug-3 | 两两RMSE (kcal/mol) | FEP+(OPLS4) | 1.25 | — | — | 0.79（B）同一子集, 去除超出检测限的截断值后 | — | — |
| drug-4 | Kendall τ | FEP+(OPLS4) | 0.51 | — | — | 0.71（B）跨检测独立试验间排序一致性 | — | — |
| preclinical-4 | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练) | 0.798 | 0.507 | 0.291 | — | — | — |
| preclinical-5 | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练) | 0.589 | 0.485 | 0.104 | — | — | — |
| preclinical-6 | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练) | 0.678 | 0.404 | 0.274 | — | — | — |
| preclinical-7 | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练) | 0.733 | 0.470 | 0.263 | — | — | — |
| preclinical-8 | AUROC(3 折交叉验证均值) | Xception CNN(ImageNet 预训练) | 0.788 | 0.712 | 0.076 | — | — | — |
| protein-6 | RMSE（pK单位） | Pafnucy（重训） | 1.1280 | 1.4836 | 0.3556 | — | — | — |

protein-6 与 drug-1 中的 Pafnucy 为同一组数值。五项站点隔离分析也来自同一篇研究。

## 估计量与非同口径参照

以下各项单列，不参与上表的差距计算。

| 阶梯 | 数值 | 定义 | 适用范围 |
| --- | ---: | --- | --- |
| drug-1 | 0.54 | 异质公开 pKi 测量不确定度 σ，ChEMBL v12 | Kalliokoski 等将除以 √2 后的 0.47 与此前未截断的 0.54 比较。非 CASF 同批测量，不作为重复差 RMSE。 |
| drug-1 | 0.68 | 异质公开 pIC50 单次测量 σ，作者已做 √2 换算 | 0.68 为单次估计。20,356 对为筛选后规模，非截断后有效分母。不能从 CASF 的 RMSE 中扣除。 |
| drug-2 | 0.90 | ChEMBL 由最大 R²=0.81 取正平方根 r≈0.90 | 推导的参考值，非 CASF 独立重复，不能用来算模型剩余差距。 |
| drug-3 | 0.33 | 同一检测内技术重复的两读数差，按 √2 × 0.23 估计 | 350 个化合物、15 项检测的报告 SD 均方根为 0.23。假设高斯误差得到 0.33，与跨检测 0.91 分列。 |
| preclinical-9 | 87 | 若原效应量估计准确,按各重复实验的统计功效期望的成功率(Mathur & VanderWeele 方法) | 原效应量准确假设下的功效期望，非实测。43% 与 87% 不能拆成测量和剩余两种误差。 |
| protein-3 | 90 | 历届CASP趋势线在Y轴（最易目标）的截距约90；作者称因实验误差与伪影GDT_TS=100不可及、90约为期望上限 | 作者按历届趋势线截距给出的约数。不同目标集合，无独立重复或可计算的置信区间。 |
| protein-4 | 0.73 | 假设3x IC50实验不确定度（对数标度SD=0.66 kcal/mol）对实验标签重采样，完美方法期望最佳tau：chymase 0.54(SD0.11)、autotaxin 0.76(SD0.02)，加权均值0.73 | 噪声重抽样模拟，122 个目标。与真实重复测量分开列示。 |
| protein-6 | 0.47 | pKi 成对差截断拟合后换算的单次测量 σ，采用正文值 | 表 3 的 0.68 除以 √2 约为 0.48，与正文 0.47 略有差异。不能直接替代 CASF 的 RMSE。 |

## 尚不能进入主比较的阶梯

drug-5、drug-6、preclinical-1、preclinical-10、preclinical-2、preclinical-3、preclinical-9、protein-1、protein-2、protein-3、protein-4、protein-5、single_cell-1、single_cell-10、single_cell-11、single_cell-12、single_cell-13、single_cell-14、single_cell-15、single_cell-2、single_cell-3、single_cell-4、single_cell-5、single_cell-6、single_cell-7、single_cell-8、single_cell-9。

可逐条查看[数据表](../data/ladders.csv)中的判据、方法、样本量与出处。改变成功定义、切换汇总方式、只有重复测量、只有加数据结果或没有方向的效应量，均不能单独支持归因。
