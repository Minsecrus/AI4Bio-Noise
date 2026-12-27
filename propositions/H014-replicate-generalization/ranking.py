"""Exact random-order control with and without the target in the training set."""
import argparse
import math
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = runpy.run_path(str(HERE / "selection.py"))


def shuffled(losses):
    """Uniform nonself ranks. Recover moments from scores alone, averaging over all queries."""
    c4, f4 = losses["mean", 4][:2]
    c8, f8 = losses["mean", 8][:2]
    own = losses["1NN", 8][1]
    square, cross = 7*c4 - 6*c8, 2*c8 - c4
    paired = (16*f4 - own - 3*square - 6*cross) / 6

    def risk(m):
        t = m - 1
        return ((square + t*cross) / m,
                (own + t*(2*paired + square) + t*(t-1)*cross) / m**2)

    if not math.isclose(risk(8)[1], f8, abs_tol=1e-10):
        raise ValueError("强制命中与均值基线的二阶矩不一致")
    return {"1NN": risk(1), "3NN": risk(3)}


def report():
    ext = S["G"]
    data, _ = ext["load"]()
    panels = [("eLife", S["source"]())]
    for t in ("ln", "auc"):
        for d, label in (("H014", "十个一组"), ("all", "全池")):
            values = ext["values"](data, t, d)
            panels.append((t + " · " + label, {k: (v["clean"], v["seen"]) for k, v in values.items()}))
    lines = ["# H014 · 找回自己和找对邻居是两件事", "",
             "事后对照。固定 8 个训练标签。若抽到同一组合，仍把它排第一。对其余候选彻底打乱相似度排名，"
             "对所有随机排列取精确期望。这个对照适用于同批查询特征的主设计与 GDSC，不套用到异批查询。", "",
             "## 未见组合上，相似度有没有用", "",
             "| 面板 | 方法 | 随机排名 MSE | 按相似度 MSE | 相对随机降低 | 8 标签均值 MSE |",
             "| --- | --- | ---: | ---: | ---: | ---: |"]
    flips = []
    for name, losses in panels:
        null = shuffled(losses)
        for m in ("1NN", "3NN"):
            observed, random = losses[m, 8][0], null[m][0]
            lines.append(f"| {name} | {m} | {random:.6f} | {observed:.6f} | {1-observed/random:.2%} | "
                         f"{losses['mean',8][0]:.6f} |")
        for label, risks in (("真实相似度", {m: losses[m, 8][:2] for m in null}), ("仅保留自身优先", null)):
            x = risks["1NN"][0] - risks["3NN"][0]
            y = risks["1NN"][1] - risks["3NN"][1]
            flips.append(f"| {name} | {label} | {x:+.6f} | {.2*x+.8*y:+.6f} | {y:+.6f} |")
    lines += ["", "所有行的相似度排序都优于抽取同样少的随机邻居，但没有超过对 8 个标签全取均值。"
              "近邻排序带来信息，少取几个对象又损失平均带来的稳定性。上述比较只描述这两个面板。", "",
              "## 不知道其他对象谁更相似，还会不会翻转", "",
              "各列为单近邻减三近邻的 MSE，正值代表三近邻较好。把所有面板的 q 固定在相同水平。"
              "全池的 80% 是人为重叠压力测试，均匀抽样实际为 8/716。", "",
              "| 面板 | 排序规则 | q=0 | q=80% | q=100% |",
              "| --- | --- | ---: | ---: | ---: |", *flips, "",
              "eLife 中仅保留自身优先，q 从 0 变为 80% 仍能复现反转。两种 GDSC 终点在同样条件下均未复现。"
              "能否反转还取决于同组合跨批次或跨平台的可重复程度，以及多对象平均的收益。", "",
              "## 为何无需模拟排列", "",
              "对每个测试读数，从训练标签中减去该读数，得到误差。记 A 为随机一个其他对象的误差平方期望，"
              "B 为无放回随机两个不同其他对象的误差乘积期望。U 为自身误差平方期望，V 为自身误差与另一个随机对象误差乘积的期望。"
              "每个式子都可以先对查询和测试批求平均。", "",
              "在均匀训练子集里随机排序，前 m 个非自身对象仍是所有其他候选的简单随机样本。"
              "记 Cₘ 与 Fₘ 分别为严格留出与强制自身排第一时，取 m 个对象平均的预期平方误差。展开平方即得", "",
              "    Cₘ = [A + (m−1)B] / m",
              "    Fₘ = [U + (m−1)(2V+A) + (m−1)(m−2)B] / m²", "",
              "取均值基线的 C₄ 和 C₈，解得 A = 7C₄−6C₈，B = 2C₈−C₄。"
              "强制重叠单近邻直接给出 U，用 F₄ 解 V，再用未参与求解的 F₈ 核对。"
              "最后代入 m=1 和 3。此计算只需[主查询](queries.csv)和[外部汇总](../external/errors.csv)，"
              "见[脚本](../ranking.py)。", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = report()
    path = HERE / "results/ranking.md"
    if args.check:
        if path.read_text(encoding="utf-8") != text:
            raise ValueError("随机排名报告与复算不符")
    else:
        path.write_text(text, encoding="utf-8", newline="\n")
    print("H014 随机排名分析通过")
