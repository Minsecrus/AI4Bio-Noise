"""Draw the two distinct contrasts from the archived, time-split vote tables."""
import csv
from math import isclose
from pathlib import Path
import runpy
from statistics import mean

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
style = runpy.run_path(str(HERE.parent / "H016-audit-budget/plot.py"))
plt, label, BODY, ROMAN, BOLD, INK, GREEN = (
    style[k] for k in ("plt", "label", "BODY", "ROMAN", "BOLD", "INK", "GREEN"))
BLUE, MUTED, LINE = "#315892", "#4d6274", "#cfdce4"


def read(name, **fields):
    with (OUT / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if all(r[k] == v for k, v in fields.items())]


def comparisons():
    main = dict(split="time", method="vote")
    summary = {r["model"]: r for r in read("summary", scope="all", **main)}
    controls = {r["scope"]: r for r in read("control", model="M")}
    paired = {r["gene"]: r for r in read("reassignment", model="M")}
    base = {r["gene"]: r for r in read("proteins", model="B", **main)}
    aligned = {r["gene"]: r for r in read("proteins", model="M", **main)}
    assert paired.keys() == base.keys() == aligned.keys()
    for gene, row in paired.items():
        assert isclose(float(row["aligned"]), float(aligned[gene]["brier"]), abs_tol=1e-8)
    for scope in ("all", "omit_CDK2"):
        keep = [g for g in paired if scope == "all" or g != "CDK2"]
        control = controls[scope]
        assert len(keep) == int(control["proteins"])
        scores = {
            "B": [float(base[g]["brier"]) for g in keep],
            "independent": [float(paired[g]["independent"]) for g in keep],
            "M": [float(paired[g]["aligned"]) for g in keep],
        }
        if scope == "all":
            for key in ("B", "M"):
                assert isclose(mean(scores[key]), float(summary[key]["brier"]), abs_tol=1e-8)
        for key, other in [("M", "aligned"), ("independent", "independent")]:
            assert isclose(mean(scores[key]), float(control[other]), abs_tol=1e-8)
        data = dict(n=len(keep), entries=sum(int(base[g]["entries"]) for g in keep),
                    papers=int(summary["M"]["papers"]), aligned=mean(scores["M"]))
        for key in ("B", "independent"):
            # Compare at a common precision within each source table. The
            # protein table has eight decimals, the control table has ten.
            ref = [float(aligned[g]["brier"]) for g in keep] if key == "B" else scores["M"]
            difference = [b-m for b, m in zip(scores[key], ref)]
            better = sum(d > 1e-9 for d in difference)
            worse = sum(d < -1e-9 for d in difference)
            if key == "independent":
                assert isclose(mean(difference), float(control["gain"]), abs_tol=1e-8)
            data[key] = dict(value=mean(scores[key]), gain=mean(difference),
                             counts=(better, worse, len(keep)-better-worse))
        yield data


def main():
    rows = list(comparisons())
    all_data = rows[0]
    fig = plt.figure(figsize=(12.5, 6.6), dpi=180)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 2500), ylim=(1320, 0))
    ax.set_axis_off()

    def text(x, y, s, size=11.5, color=INK, face=BODY, align="left"):
        label(ax, x, y, s, face, size, color, align)

    text(50, 76, "样品信息降低了平均误差，逐条对应的优势主要来自 CDK2", 19.6)
    text(50, 157, f"历史加权投票  ·  评估 2021 年底后首次公开的 {all_data['entries']} 个结构，"
         f"涉及 {all_data['papers']} 篇论文。按蛋白等权，同一蛋白内按论文等权。", 11.6, MUTED)
    ax.plot([50, 2450], [217]*2, color=INK, lw=.8)
    ax.plot([1250]*2, [258, 1095], color=LINE, lw=.65)
    for start, key, color, title, note, baseline in [
        (50, "B", BLUE, "增加样品信息后，平均误差降低多少？",
         "在构建体和结晶条件上，增加其他聚合物、磷酸化和配体记录。", "未加样品信息 B"),
        (1300, "independent", GREEN, "样品信息与原记录逐条对应，有多少优势？",
         "保留原条件，将新增字段在同一蛋白内按论文权重重新分配。", "重新分配后"),
    ]:
        text(start, 293, title, 13.7)
        text(start, 369, note, 10.7, MUTED)
        origin = start + 285
        for tick in (0, .02, .04, .06):
            x = origin + tick * 11100
            ax.plot([x]*2, [490, 783], lw=.65, color=LINE if tick else MUTED)
            text(x, 452, f"{tick:.2f}", 11.6, MUTED, ROMAN, "center")
        for i, r in enumerate(rows):
            y = 553 + 162*i
            text(start, y-23, ["全部蛋白", "去掉 CDK2"][i], 11.7)
            text(start, y+31, f"{r['n']} 种", 10.6, MUTED)
            gain = r[key]["gain"]
            width = gain * 11100
            ax.barh(y, width, left=origin, height=57, color=color, zorder=3)
            ax.text(origin+width+20, y, f"{gain:.6f}", ha="left", va="center",
                    fontproperties=BOLD, fontsize=13.6, color=color,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
        ax.plot([start, start+1147], [838]*2, color=LINE, lw=.65)
        for x, name in [(0, "蛋白数"), (355, baseline), (672, "按原记录 M"), (982, "改善 / 变差 / 持平")]:
            text(start+x, 897, name, 10.6, MUTED, BODY, "left" if x == 0 else "center")
        for i, r in enumerate(rows):
            y = 977 + 79*i
            text(start, y, f"{r['n']} 种", 11.2)
            for x, s in [(355, f"{r[key]['value']:.6f}"), (672, f"{r['aligned']:.6f}"),
                         (982, "  /  ".join(map(str, r[key]["counts"])))]:
                text(start+x, y, s, 12.2, color if x == 672 else INK, ROMAN, "center")
    ax.plot([50, 2450], [1138]*2, color=INK, lw=.8)
    text(50, 1202, "两图横轴均为四类 Brier 分数的降幅。左图以未加样品信息的误差为基准，右图以重新分配后的期望误差为基准。", 11.3)
    text(50, 1271, "H032    右图为事后对照。样品字段取自结构档案，未逐项确认在测量前已知。", 10.9, MUTED)
    fig.savefig(OUT / "context.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
