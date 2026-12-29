"""Render a conditional ceiling on majority accuracy from the two fixed vote tables."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
style = runpy.run_path(str(HERE.parents[1] / "H016-audit-budget/plot.py"))
plt, label, BODY, ROMAN, BOLD, INK, GREEN = (
    style[k] for k in ("plt", "label", "BODY", "ROMAN", "BOLD", "INK", "GREEN"))
MUTED, RUST = "#475c70", "#933f2b"


def main():
    with (HERE/"votes.csv").open(encoding="utf8", newline="") as stream:
        rows = {r["order"]:{k:int(r[k]) for k in ("n","both","split","majority","pc_max")}
                for r in csv.DictReader(stream) if r["label"]=="all"}
    orig, alt = rows["file"], rows["rf_inverse"]
    n, reported = orig["n"], orig["majority"]
    ceiling = alt["both"] + alt["split"]
    if n != alt["n"] or ceiling != alt["pc_max"] or reported <= ceiling:
        raise ValueError("Check labels and bounds before plotting")
    fig = plt.figure(figsize=(10,5.1),dpi=220)
    ax = fig.add_axes([0,0,1,1], xlim=(0,1000), ylim=(510,0))
    ax.set_axis_off()

    def note(x,y,t,s=12,c=INK,align="left",face=BODY):
        label(ax,x,y,t,face,s,c,align)
    note(25,34,"第三票最多能挽回多少条记录？",21)
    note(25,75,f"固定 PSNP 和 RFHC-GAC 的判别，共 {n:,} 条。两票一致时，第三票改变不了多数结果。",12,MUTED)
    colors = [GREEN,"#c9dcf2","#efcfc1"]
    for x, c, name in zip([181,457,761],colors,["两票都符合旧标签","两票分歧，第三票决定","两票都不符合"]):
        ax.barh(126,17,left=x,height=15,color=c)
        note(x+26,126,name,11.8)
    scale = 786/n
    for row, y, title in [(orig,184,"文件顺序"),(alt,269,"假定回排后")]:
        note(25,y,title,13)
        left = 181
        for width,c,fg in zip([row["both"],row["split"],n-row["both"]-row["split"]],
                              colors,["white",INK,INK]):
            ax.barh(y,width*scale,left=left,height=56,color=c,edgecolor="white",linewidth=1)
            note(left+width*scale/2,y+2,f"{width:,}",14,fg,"center",BOLD)
            left += width*scale
    x = 181 + scale*ceiling
    ax.plot([x,x,x-58],[298,329,329],c=RUST,lw=1.1)
    note(x-69,329,f"条件上限   {ceiling:,} / {n:,}   ({ceiling/n:.2%})",13,RUST,"right")
    ax.plot([25,970],[365,365],lw=.8,c=INK)
    note(25,398,f"文件顺序下，三票共命中 {reported:,} 条（{reported/n:.2%}）。若回排成立，第三票即使在 {alt['split']} 处分歧上全部投对，",12.4)
    note(25,432,f"也比公开记录少 {reported-ceiling} 条。该上限只适用于这两张表的假定配对，原始行号仍待核对。",12.4)
    note(25,481,"H026    按公开判别表复算。命中指与历史标签一致，不能当作生物学真值。",10.8,MUTED)
    fig.savefig(HERE/"ceiling.png",facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
