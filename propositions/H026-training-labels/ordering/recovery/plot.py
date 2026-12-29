"""Compare RFHC-GAC with the same-method reference within each archived block."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
style = runpy.run_path(str(HERE.parents[2]/"H016-audit-budget/plot.py"))
plt, label, BODY, BOLD, ROMAN, INK, GREEN = (
    style[k] for k in ("plt","label","BODY","BOLD","ROMAN","INK","GREEN"))
RUST, GRAY = "#9d4326", "#506377"


def main():
    with (HERE/"blocks.csv").open(encoding="utf8",newline="") as f:
        data = list(csv.DictReader(f))
    fig = plt.figure(figsize=(10,5.1),dpi=205)
    canvas = fig.add_axes([0,0,1,1],xlim=(0,1000),ylim=(510,0))
    canvas.set_axis_off()
    def note(x,y,text,size=12,color=INK,align="left"):
        label(canvas,x,y,text,BODY,size,color,align)

    note(28,34,"按候选顺序匹配后，20 个分块的相关都超过 0.92",19)
    note(28,77,"RFHC-GAC 留出分数与同方法参照表的 Pearson 相关",12,GRAY)
    for x,c,name,m in [(640,RUST,"文件顺序","s"),(807,GREEN,"候选顺序","o")]:
        canvas.plot([x,x+37],[77,77],c=c,lw=1.3)
        canvas.plot(x+18,77,marker=m,ms=6,c=c)
        note(x+47,77,name,12,c)
    for ix,(k,title) in enumerate([("1","旧正例"),("0","旧负例")]):
        row = [r for r in data if r["label"]==k]
        block_ids = [int(r["block"]) for r in row]
        if block_ids != list(range(1,11)) or sum(int(r["n"]) for r in row)!=1307:
            raise ValueError(title)
        center = 270+ix*480
        note(center,120,title+"    1,307 条",13,INK,"center")
        ax = fig.add_axes([.061+ix*.48,.255,.418,.464])
        ax.set(xlim=(.55,10.45),ylim=(-.22,1.05),xticks=range(1,11))
        ticks = [-.2,0,.2,.4,.6,.8,1.]
        ax.set_yticks(ticks,[f"{t:.1f}".replace("-","−") for t in ticks])
        ax.tick_params(colors=GRAY,length=0,pad=7)
        for tick in [*ax.get_xticklabels(),*ax.get_yticklabels()]:
            tick.set_fontproperties(ROMAN)
            tick.set_fontsize(11)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for t in ticks:
            ax.axhline(t,c="#8796a1" if t==0 else "#dce4e7",lw=.9 if t==0 else .65,zorder=0)
        for key,c,m in [("candidate",GREEN,"o"),("file",RUST,"s")]:
            ax.plot(range(1,11),[float(r[key]) for r in row],color=c,lw=1.4,marker=m,
                    ms=6.2,mec="white",mew=.65)
        note(center,426,"原分表的块号",11.2,GRAY,"center")
    canvas.plot([28,970],[450,450],c=INK,lw=.6)
    note(28,479,"每块 130 或 131 条。只改变与参照表的配对。参照表没有原编号，相关性无法单独确定逐行身份。",11.4,GRAY)
    fig.savefig(HERE/"blocks.png",facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
