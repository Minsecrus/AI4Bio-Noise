"""Plot conditional test losses and mean fold weights from H014's saved summaries."""
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
STYLE = runpy.run_path(str(HERE/"plot.py"))
plt = STYLE["plt"]
INK, SUB, GRID, BLUE, GOLD, TEAL = (STYLE[n] for n in ("INK","SUB","GRID","BLUE","GOLD","TEAL"))
W = runpy.run_path(str(HERE/"weights.py"))


def main():
    runs, _ = W["run"](check=True)
    fig, (left, right) = plt.subplots(1, 2, figsize=(13.3, 5.95), dpi=150)
    fig.subplots_adjust(left=.175, right=.963, bottom=.232, top=.704, wspace=.255)
    fig.text(.037, .91, "验证时允许重叠，三个面板都给单近邻更高的权重", weight="bold", fontsize=18)
    fig.text(.038, .841, "十个候选中用八个标签。逐板或逐组留出，在其他数据上调权，再分别预测未见组合和已见组合的另一次读数。",
             fontsize=10.5, color=SUB)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.set_ylim(-.55, 3.58)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, labelcolor=SUB, pad=7, labelsize=9)
        ax.grid(axis="x", color=GRID, lw=.85)
        ax.axhline(.52, color="#B4C6D1", lw=.9, ls=(0,(4,4)))
    left.set_title("A    单近邻占预测值的权重", loc="left", pad=26, weight="bold", fontsize=12)
    right.set_title("B    用重叠验证调权后，测试误差怎样变化？", loc="left", pad=26, weight="bold", fontsize=12)
    for ax, labels, colors in [(left, ("严格留出","80% 重叠"),(BLUE,GOLD)),
                               (right, ("已见组合再测","未见组合"), (TEAL,GOLD))]:
        for j, (name, color) in enumerate(zip(labels,colors)):
            off = .015 + j*.435
            ax.scatter(off, 1.044, transform=ax.transAxes, color=color, marker="o" if not j else "D",
                       s=34, clip_on=False)
            ax.text(off+.038, 1.044, name, transform=ax.transAxes, color=color, va="center", fontsize=9.4)
    left.set_xlim(-7, 91)
    left.set_xticks(range(0,81,20), [f"{i}%" for i in range(0,81,20)])
    left.set_yticks([3,2,1,0], ["PRISM    9 板", "NCI HTS384    5 组", "GDSC    71 组", "PRISM 同组 MFI    9 板"])
    right.set_yticks([])
    right.set_xlim(-22.5, 8)
    right.set_xticks([-20,-15,-10,-5,0,5], ["−20%","−15%","−10%","−5%","0","+5%"])
    right.axvline(0, color="#758997", lw=1.15)
    for i, rows in enumerate(runs.values()):
        y = 3-i
        a, b = (100*W["mean_weight"](rows, j) for j in (0,1))
        left.plot([a,b], [y,y], lw=3, color="#AEBECD", zorder=1)
        for x, color, marker, sign in [(a,BLUE,"o",-1), (b,GOLD,"D",1)]:
            left.scatter(x, y, color=color, s=54, marker=marker, ec="white", lw=.9, zorder=3)
            left.text(x+3*sign, y, f"{x:.1f}%", color=color, ha="left" if sign>0 else "right",
                      va="center", fontsize=9.6, weight="bold")
        for j, color, marker, sign in [(2,TEAL,"o",-1),(0,GOLD,"D",1)]:
            x = 100*W["change"](rows, j)[2]
            right.plot([0,x], [y,y], lw=2.6, color=color, alpha=.72, zorder=2)
            right.scatter(x, y, color=color, s=54, marker=marker, ec="white", lw=.9, zorder=3)
            right.text(x+.9*sign, y, f"{x:+.2f}%".replace("-", "−"), color=color,
                       ha="left" if sign>0 else "right", va="center", fontsize=9.6, weight="bold")
    fig.text(.038,.101,"左图按测试组数平均各折权重，剩余权重给训练均值。右图先逐折计分，再按组合平均 MSE，以严格留出调权的 MSE 为分母。", color=SUB, fontsize=9.4)
    fig.text(.038,.047,"PRISM 按来源板留出并排除同细胞系。虚线下换用同一批对象的另一种归一化。NCI 和 GDSC 按十个细胞系一组留出。", color=SUB, fontsize=9.4)
    fig.savefig(HERE/"results/weights.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
