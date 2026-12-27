"""Offline NCI selection and overlap summaries. No third-party dependencies."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
PROTOCOL = "7e09e741b11e3b1dd0ae4d198b1eb13fdbd56f0189f4832c9e5b394df9979828"
TAGS = {"main": "主面板", "alternate": "重新分组", "drop": "去除两条细胞系",
        "wide": "扩大药物范围", "fixed": "同一较小交集，前 26 项",
        "other": "另一实验号对", "recent": "前缀 24–26 拼接"}
MODELS = ("3NN", "1NN", "mean")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def rows(name):
    with (HERE / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def load():
    protocol = (HERE / "protocol.md").read_text(encoding="utf-8")
    require(hashlib.sha256(protocol.encode()).hexdigest() == PROTOCOL, "Protocol fingerprint changed")
    files = [rows(f) for f in ("identifiers", "groups", "errors")]
    require(all({r["design"] for r in table} == TAGS.keys() for table in files), "Missing design")
    out = {}
    for tag in TAGS:
        drugs, cells, errors = ([r for r in table if r["design"] == tag] for table in files)
        n, d = len(cells), len(drugs)
        blocks = range(1, n//10 + 1)
        require(len({r["nsc"] for r in drugs}) == d and d >= 4, "Repeated or missing drug")
        require(len({r["cell_id"] for r in cells}) == n and n >= 10, "Repeated or missing cell")
        seed = "alternate" if tag == "alternate" else "H014"
        order = sorted(cells, key=lambda r: hashlib.sha256((seed + ":" + r["cell_id"]).encode()).digest())
        require(cells == order, "Cell order")
        for i, r in enumerate(cells):
            require(r["block"] == (str(i//10+1) if i//10+1 in blocks else "tail"), "Block assignment")
        scores = {}
        for r in errors:
            key = (int(r["block"]), int(r["train_side"]), int(r["k"]), r["method"])
            require(key not in scores and int(r["drugs"]) == d, "Repeated result or panel mismatch")
            scores[key] = tuple(float(r[s + "_mse"]) for s in ("heldout", "exposed"))
            require(all(x >= 0 and math.isfinite(x) for x in scores[key]), "Invalid MSE")
        require(set(scores) == {(b, s, k, m) for b in blocks for s in (1, 2)
                               for k in (4, 8) for m in MODELS}, "Missing result")
        out[tag] = (n, d, scores)
    return out


def risk(scores, method, q=0, k=8, block=None, side=None):
    return mean(
        (1-q)*held + q*seen for (b, s, labels, model), (held, seen) in scores.items()
        if labels == k and method == model and (block is None or b == block) and (side is None or s == side))


def winner(scores, q, k=8):
    return min(MODELS, key=lambda m: risk(scores, m, q, k))


def change(scores, q=0, **kwargs):
    a, b = (risk(scores, method, q, **kwargs) for method in ("mean", "1NN"))
    return f"{b/a-1:+.2%}" if a else f"绝对差 {b-a:+.4f}"


def report():
    all_data = load()
    n, d, scores = all_data["main"]
    counts = {r["measure"]: int(r["count"]) for r in rows("counts")}
    ids = rows("identifiers")
    pair = {t: next((r["exp1"], r["exp2"]) for r in ids if r["design"] == t) for t in ("main", "other")}
    require(set(pair["main"]).isdisjoint(pair["other"]), "Shared experiment IDs")
    a, b = (risk(scores, m) for m in ("mean", "1NN"))
    verdict = "主分组支持正方向" if b > a else "主分组推翻正方向外推"
    lines = [
        "# H014 · 同一量程重测时，重叠造成的模型选择代价能迁移吗？", "",
        "[所有分组的平均与随机重排](partitions.md) · [留一组再调权](weight_partitions.md) · [H014 总览](../README.md)", "",
        f"**{verdict}，换一种分组后方向反转。** 从 eLife 搬来的两条规则预测 NCI 未见组合时，"
        f"单近邻相对均值的 MSE 变化为 **{change(scores)}**。更换分组顺序后为 "
        f"**{change(all_data['alternate'][2])}**。固定分组的结果不足以认定均值普遍优于单近邻。", "",
        "[方案](protocol.md)在计算 NCI 预测结果前写下。已知原表覆盖和此前其他面板的结果，无外部时间戳。"
        "[来源、字段及复算](README.md) · [逐组误差](errors.csv) · [细胞分组](groups.csv) · [药物及实验号](identifiers.csv)", "",
        "## 一、先固定 eLife 的选择", "",
        f"原表 {counts['rows']:,} 行，{counts['experiments']} 个实验号。"
        f"排除遍及所有实验号的一个编号后，{counts['repeated_nsc']} 个 NSC 在至少一对实验号中有相同的五点量程且共同覆盖至少十个细胞系。"
        f"主对 {' / '.join(pair['main'])} 共有 {all_data['wide'][1]} 个合格 NSC。"
        f"取覆盖最高的 {d} 个，两侧均完整的细胞系有 {n} 个，{n//10*10} 个参与分组。"
        "一个标签是同一实验号下五个发布点的平均值。误差单位为该百分数读数的平方。", "",
        "8 标签时，eLife 严格留出选均值 A，允许重叠选单近邻 B。二者在 NCI 各自重新用相同训练子集预测。"
        "先平均 MSE，再算 B/A−1。主判断只看首行。", "",
        "| NCI 任务 | A 的 MSE | B 的 MSE | B/A−1 |",
        "| --- | ---: | ---: | ---: |",
    ]
    for label, q in (("未见组合", 0), ("均匀抽 8 个", .8), ("已见组合再测", 1)):
        lines.append(f'| {label} | {risk(scores, "mean", q):.6f} | {risk(scores, "1NN", q):.6f} | {change(scores, q)} |')
    lines += ["", "4 标签时 eLife 两种评估都选三近邻，因而选择代价按定义为零。", "",
              "## 二、改变分组与药物范围", "",
              "下表均为 8 标签。除末列外，误差针对未见组合。组内先对两个方向等权平均，再计单近邻更差的组数。"
              "方向 1 用第一实验号的其余药物构造特征，方向 2 互换。", "",
              "| 设计 | NSC | 完整细胞系 | A 的 MSE | B 的 MSE | B/A−1 | B 更差组数 | 方向 1 | 方向 2 | 再测 B/A−1 |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for tag, (cells, drugs, sub) in all_data.items():
        w = sum(risk(sub, "1NN", block=j) > risk(sub, "mean", block=j) for j in range(1, cells//10+1))
        lines.append(f'| {TAGS[tag]} | {drugs} | {cells} | {risk(sub, "mean"):.4f} | {risk(sub, "1NN"):.4f} | '
                     f'{change(sub)} | {w}/{cells//10} | {change(sub, side=1)} | {change(sub, side=2)} | {change(sub, 1)} |')
    lines += ["", "重新分组时尾部被舍去的细胞系也可能变化。去除两条细胞系指排除 SNB-19 和 U251 后重新分组。"
              "扩大药物范围与下一行使用完全相同的细胞系和分组。缩小交集并保留 26 项时方向已改变，"
              "无法将反转全部归因于纳入更多药物。", "",
              f"另一实验号对为 {' / '.join(pair['other'])}。拼接组由各 NSC 在前缀 24–26 范围内各自选择实验号，"
              "两侧并非各自共享一个实验号。这些对照共享数据，不以组数作独立样本量。", "",
              "## 三、如果直接在 NCI 中比较三种方法", "",
              "此处重新选法，与第一节固定的两条规则分开。对每个查询，均匀抽取的 MSE 等于严格留出与强制重叠的加权平均，"
              "命中概率为标签数除以十。", "",
              "| 主面板标签数 | 方法 | 严格留出 | 均匀抽取 | 强制重叠 |", "| ---: | --- | ---: | ---: | ---: |"]
    for k in (4, 8):
        for m in MODELS:
            lines.append(f"| {k} | {m} | " + " | ".join(f"{risk(scores,m,q,k):.6f}" for q in (0, k/10, 1)) + " |")
    lines += ["", "8 标签时，若按两种条件各选最优方法，再统一移到各自面板的未见组合上，下表给出相对代价。"
              "这是同一批记录上的重评分，未另设模型选择后的独立测试集。", "",
              "| 设计 | 严格最优 | 均匀最优 | 同面板重评分代价 | 3NN 的 MSE 低估 | 相对低估 | 严格 4 至 8 收益 |",
              "| --- | --- | --- | ---: | ---: | ---: | ---: |"]
    for tag, (_, _, sub) in all_data.items():
        first, second = winner(sub, 0), winner(sub, .8)
        loss = risk(sub, second)/risk(sub, first) - 1
        base = risk(sub, "3NN")
        bias = base - risk(sub, "3NN", .8)
        gain = risk(sub, "3NN", 0, 4) - base
        lines.append(f"| {TAGS[tag]} | {first} | {second} | {loss:+.2%} | {bias:.4f} | {bias/base:.2%} | {gain:.4f} |")
    lines += ["", "3NN 低估为严格留出减均匀抽取，百分比以严格留出为分母。覆盖收益为 4 标签减 8 标签的严格留出 MSE。"
              "即便两个实验号逐点量程完全一致，是否重测、记录完整性、共享预处理和上游批次差异仍会影响表现。"
              "本分析无法把两次读数的差当作独立测量噪声，也不评价 NCI 原研究的拆分。", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "report.md"
    text = report()
    if args.check:
        require(path.read_text(encoding="utf-8") == text, "NCI report changed")
    else:
        path.write_text(text, encoding="utf-8", newline="\n")
    print("NCI-60 HTS384 offline report OK")
