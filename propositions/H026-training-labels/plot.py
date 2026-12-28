"""Render a denominator-preserving comparison and the separate direct check."""
import csv
from pathlib import Path
import runpy

BASE = Path(__file__).resolve().parent
style = runpy.run_path(str(BASE.parent/"H016-audit-budget/plot.py"))
plt,label,BODY,TITLE,ROMAN,BOLD,INK,GREEN,RUST = (
    style[k] for k in ("plt","label","BODY","TITLE","ROMAN","BOLD","INK","GREEN","RUST"))


def read(path):
    with (BASE/path).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def main():
    listed = next(r for r in read("results/comparisons.csv") if
                  (r["label"],r["scope"],r["endpoint"],r["model"])==("0","all","listed","1"))
    checks = [r for r in read("data/panels.csv") if r["panel"]=="3K"]
    fig = plt.figure(figsize=(11.1,5.45),dpi=210)
    ax = fig.add_axes([0,0,1,1],xlim=(0,2350),ylim=(1150,0))
    ax.set_axis_off()
    slate,light,rule = "#4a6273","#dbe6eb","#cedadf"
    def left(x,y,s,size=11,color=INK,face=BODY):
        label(ax,x,y,s,face,size,color,"left")
    left(42,76,"旧负例里，哪些位置后来又被指认？",18,INK,TITLE)
    left(44,158,"以 2024 年补表 S3 的同向同位置记录为准。模型判别依赖公开程序所示的行序。",12,slate)
    ax.plot([42,2300],[211,211],color=INK,lw=.75)
    ax.plot([1450,1450],[265,982],color=rule,lw=.75)
    left(42,285,"2015 年基准中能唯一定位的 1,233 个旧负例",13.4,INK,TITLE)
    left(44,367,"每点代表一个位置，深色点为后来入表。组内按是否入表排列。",10.8,slate)
    for tag,name,y in [("yes","模型判阳",454),("no","模型判阴",712)]:
        n,h = int(listed[tag]),int(listed[tag+"_hit"])
        left(44,y,name,12,INK,TITLE)
        left(43,y+86,f"{h} / {n}",16,GREEN if h else slate,BOLD)
        left(43,y+154,f"{h/n:.2%}",12.5,slate,ROMAN)
        for a,b,col in [(h,n,light),(0,h,GREEN)]:
            ax.scatter([326+i%60*17.75 for i in range(a,b)],[y-8+i//60*17.75 for i in range(a,b)],
                       s=16,marker="o",color=col,linewidths=0)
    left(1515,284,"后续名单会漏掉什么？",13.4,INK,TITLE)
    left(1516,365,"另一项研究从旧表外的预测中",11,slate)
    left(1516,433,"选了 5 个，2019 年直接验证了 5 个。",11,slate)
    for j,r in enumerate(checks):
        x = 1595+j*144
        color=GREEN if int(r["listed"]) else slate
        ax.scatter([x],[577],s=445,color=GREEN if int(r["listed"]) else "white",
                   edgecolor=color,lw=1.1)
        label(ax,x,578,r["direct_pct"]+"%",BOLD,10.7,"white" if int(r["listed"]) else slate)
        label(ax,x,690,"入表" if int(r["listed"]) else "未入表",BODY,10.4,color)
    left(1516,795,"圆内为原图测得的修饰比例。",11,slate)
    left(1516,873,"后来同位置入表的只有 1 个。",12,RUST,TITLE)
    left(1516,945,"这 5 个均不在左侧的基准中。",10.7,slate)
    ax.plot([42,2300],[1015,1015],color=rule,lw=.7)
    left(43,1085,"左图用 PSNP 单项判别。右图按 Garcia-Campos 等图 3K 原序。样本和方法有变化，入表与否不能单独判定旧标签对错。",10.2,slate)
    fig.savefig(BASE/"results/labels.png",facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
