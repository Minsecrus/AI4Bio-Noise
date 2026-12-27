"""Two figures from the published scores and H022 results. Use the H016 project fonts."""
import csv
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
styles = runpy.run_path(str(ROOT.parent/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = [
    styles[x] for x in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST")]


def rows(file):
    with (ROOT/file).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def paired():
    points = {}
    for r in rows("data/paired.csv"):
        points.setdefault(r["pair"], {})[r["state"]] = r
    fig, axes = plt.subplots(1, 2, figsize=(7.6,4.24), dpi=320)
    fig.subplots_adjust(left=.102, right=.971, top=.775, bottom=.16, wspace=.23)
    for ax,arm,title in zip(axes, ("current","joint"), ("只看平均电流","加入识别错误与质量分")):
        xy = [(float(p["0"][arm]),float(p["1"][arm])) for p in points.values()]
        ax.fill_between([0,1],[0,1],1,color="#eaf5f1",lw=0)
        ax.plot([0,1],[0,1],lw=.95,ls=(0,(4,3)),color="#76818b")
        for good, col in ((True,GREEN),(False,RUST)):
            p = [(x,y) for x,y in xy if (x<y)==good]
            ax.scatter(*zip(*p),s=22,facecolor=col,alpha=.77,edgecolors="white",lw=.44)
        ax.set(xlim=(-.02,1.02),ylim=(-.02,1.02),aspect="equal")
        ax.set_xticks([0,.25,.5,.75,1],["0",".25",".50",".75","1"],fontproperties=ROMAN,fontsize=10.5)
        ax.set_yticks([0,.25,.5,.75,1],["0",".25",".50",".75","1"],fontproperties=ROMAN,fontsize=10.5)
        ax.tick_params(length=3,color=INK,labelcolor=INK,pad=4)
        ax.spines[["right","top"]].set_visible(False)
        for sp in ax.spines.values():
            sp.set_color(INK)
            sp.set_linewidth(.7)
        ax.set_title(title,pad=32,fontproperties=TITLE,fontsize=14,color=INK)
        ax.text(.5,1.05,f"{sum(x<y for x,y in xy)} / {len(xy)}",transform=ax.transAxes,
                fontproperties=BOLD,fontsize=15,ha="center",color=GREEN)
    axes[0].set_ylabel("已修饰样本的模型得分",fontproperties=BODY,fontsize=12,color=INK,labelpad=6)
    fig.text(.54,.022,"未修饰样本的模型得分",fontproperties=BODY,fontsize=12,ha="center",color=INK)
    fig.savefig(ROOT/"results/pairs.png",bbox_inches="tight",pad_inches=.1)
    plt.close(fig)


def stability():
    transfer, rep = rows("results/transfer.csv"), rows("results/repeats.csv")
    fig=plt.figure(figsize=(8.45,3.23),dpi=320)
    ax=fig.add_axes([0,0,1,1],xlim=(0,1800),ylim=(688,0))
    ax.set_axis_off()
    label(ax,18,53,"每份样本的",TITLE,11.6,INK,"left")
    label(ax,18,119,"最低覆盖量",TITLE,11.6,INK,"left")
    label(ax,357,83,"位置数",TITLE,11.6)
    label(ax,1145,49,"沿用同一位置的旧分数后，均方误差如何变化？",TITLE,13.2)
    for pct in [-75,-50,-25,0,25,50]:
        x=1240+8.6*pct
        ax.plot([x,x],[156,583],color="#d8ddde" if pct else INK,lw=.65)
        label(ax,x,119,("0" if not pct else f"{pct:+d}%".replace("-","−")),ROMAN,11.5)
    for j,(t,r) in enumerate(zip(transfer,rep)):
        y=226+137*j
        label(ax,115,y,t["min_depth"],BOLD,14)
        label(ax,357,y,f"{int(t['n']):,}",ROMAN,13.5)
        for dy,(val,col) in enumerate([(-float(t["gain_ko"]),GREEN),(-float(r["gain_vs_zero"]),RUST)]):
            v=val*100
            x=1240+8.6*v
            yy=y-20+40*dy
            ax.plot([1240,x],[yy,yy],color=col,lw=3.3,solid_capstyle="butt")
            ax.plot(x, yy,"o",color=col,ms=5.1)
            label(ax,x+(26 if v>0 else -26),yy,f"{v:+.1f}%".replace("-","−"),
                  BOLD,11.6,col,"left" if v>0 else "right")
    for x,c,caption in [(102,GREEN,"以阴性对照预测野生型得分"),(962,RUST,"用既往组间差预测新组间差")]:
        ax.plot(x,636,"o",color=c,ms=6)
        label(ax,x+39,636,caption,BODY,12,c,"left")
    fig.savefig(ROOT/"results/repeats.png")
    plt.close(fig)


if __name__=="__main__":
    paired()
    stability()
