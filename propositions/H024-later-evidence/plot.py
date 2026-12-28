"""Compare later table membership with later region coverage on separate scales."""
from pathlib import Path
import csv
import runpy

BASE = Path(__file__).resolve().parent
style = runpy.run_path(str(BASE.parent/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN = [
    style[k] for k in ("plt","label","BODY","TITLE","ROMAN","BOLD","INK","GREEN")]


def main():
    with (BASE/"results/comparisons.csv").open(encoding="utf8") as f:
        rows = {(r["rule"],r["endpoint"],r["subset"]):r for r in csv.DictReader(f)}
    fig = plt.figure(figsize=(10.5,5.3),dpi=240)
    ax = fig.add_axes([0,0,1,1], xlim=(0,2300), ylim=(1160,0))
    ax.set_axis_off()
    slate, line = "#53667a","#d3dce0"
    label(ax,42,67,"2013 年清单未标记的位置，哪些后来有了新证据？",TITLE,17,INK,"left")
    label(ax,44,150,"按 2019 年三份野生型和三份对照的模型分数筛选",BODY,11.5,slate,"left")
    for x,c,s in [(1520,GREEN,"候选"),(1760,slate,"同背景、覆盖量相近的对照")]:
        ax.plot(x,149,"o",color=c,ms=6)
        label(ax,x+35,149,s,BODY,11,c,"left")
    ax.plot([38,2260],[209,209],lw=.9,color=INK)
    label(ax,40,282,"2024 年补表中同位置、同方向的比例",TITLE,13,INK,"left")
    label(ax,42,352,"按每次筛选的候选构成，分别给对照加权",BODY,10.8,slate,"left")
    label(ax,1205,282,"另一批样本中落入信号区间的比例",TITLE,13,INK,"left")
    label(ax,1207,352,"限主名单中能唯一对应的 152 个位置",BODY,10.8,slate,"left")
    ax.plot([1136,1136],[260,950],lw=.7,color=line)
    for tick in range(0,31,10):
        x = 416+18*tick
        ax.plot([x,x],[478,952],color=line,lw=.65)
        label(ax,x,442,f"{tick}%",ROMAN,10,slate)
    for j,(rule,txt) in enumerate([("wt","只看野生型"),("primary","两组间隔 > 0.10"),("strict","两组间隔 > 0.20")]):
        row = rows[rule,"listed","all"]
        y = 555+159*j
        label(ax,41,y-27,txt,BODY,11,INK,"left")
        label(ax,41,y+34,f'{row["hits"]} / {row["candidates"]}',ROMAN,11.5,slate,"left")
        for k,(tag,c) in enumerate([("rate",GREEN),("weighted",slate)]):
            v = float(row[tag])
            x = 416+1800*v
            mid = y-25+k*54
            ax.barh(mid,x-416,height=33,left=416,color=c)
            label(ax,x+16,mid,f"{v:.1%}",BOLD,11.4,c,"left")
    for tick in range(0,41,10):
        y = 944-12*tick
        ax.plot([1380,2225],[y,y],lw=.65,color=line)
        label(ax,1344,y,f"{tick}%",ROMAN,10,slate,"right")
    for i,(tag,c) in enumerate([("rate",GREEN),("weighted",slate)]):
        xs = [1410+j*192 for j in range(5)]
        vs = [float(rows["primary",t,"all"][tag]) for t in ("t1","t3","t5","t7","t9")]
        ys = [944-1200*v for v in vs]
        ax.plot(xs,ys,lw=1.9,marker="o" if i==0 else "s",ms=5,color=c)
        for j,(x,y,v) in enumerate(zip(xs,ys,vs)):
            label(ax,x,y+(-46 if not i else 43),f"{v:.1%}",BOLD,10.7,c)
            if not i:
                label(ax,x,995,str(2*j)+" h",ROMAN,11.4,slate)
    ax.plot([38,2260],[1041,1041],lw=.8,color=INK)
    label(ax,45,1098,"左图比较推定位置，右图比较五个时间点的区域覆盖。入表和区间重合都不能单独确认该位置存在修饰。",BODY,11.1,slate,"left")
    fig.savefig(BASE/"results/later.png",facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
