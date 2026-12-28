"""Rebuild dated comparisons from published tables. No sequence or coordinates in outputs."""
from collections import Counter
import csv
import gzip
import hashlib
import json
from math import fsum, isclose
from pathlib import Path
import runpy
import sys
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
PRIOR = BASE.parent / "H024-later-evidence"
sys.path.insert(0, str(PRIOR))
try:
    import evidence as ev
    from freeze import METRICS, csv_bytes, frozen, require, strata
    h24 = runpy.run_path(str(PRIOR/"analyze.py"))
finally:
    sys.path.pop(0)

WINDOWS = ("window", "twice", "method", "reverse_mean", "half", "higher", "lower_all")


def verify(root):
    with (BASE/"data/sources.csv").open(encoding="utf8") as f:
        for r in csv.DictReader(f):
            path = root/r["file"]
            require(hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], str(path))
    folder = root/"H025"
    for name, date in [("geo13","Nov 22 2013"), ("m19","Jul 01 2019"),
                       ("epigeo","Sep 09 2019"), ("rmegeo","Jun 07 2019")]:
        require("Public on "+date in (folder/(name+".txt")).read_text("utf8"), name)
    for name, date, doi in [("525741","2019-01-21","10.1038/s41467-019-11713-9"),
                            ("571679","2019-03-08","10.1016/j.cell.2019.06.013")]:
        item = json.loads((folder/(name+".json")).read_bytes())["collection"][0]
        require((item["date"],item["published"]) == (date,doi), name)
    require((folder/"gse.xlsx").read_bytes() == (folder/"rme1.xlsx").read_bytes(), "GSE130104")


def gaps(root, index):
    ex = runpy.run_path(str(BASE.parent/"H022-error-information/extract.py"))
    with ZipFile(root/"H021"/ex["ARCHIVE"]) as z:
        data = [ex["sample"](z,tag) for tag in METRICS["ORDER"]]
    result = {}
    for key in set.intersection(*(set(s) for s in data)):
        ref, window, context = key
        i, _, expected = index[ref, int(window.split(":")[2])]
        require(context == expected and i not in result, "score id")
        scores = [s[key][0] for s in data]
        result[i] = min(scores[3:])-max(scores[:3]),fsum(scores[3:])/3
    require(len(result) == len(index), "score coverage")
    return result


def peaks(folder, stats):
    with gzip.open(folder/"geo13.bed.gz", "rt") as f:
        raw = list(csv.reader(f, delimiter="\t"))
    with (folder.parent/"H023/known.txt").open(encoding="utf8") as f:
        old = {(r[0],int(r[1]),r[2]) for r in csv.reader(f, delimiter="\t")}
    rows = ev.sheet(folder/"s1.xlsx", 1, "TableS1CerPeaks")
    require(next(rows)["D"] == "Peak genomic coordinate", "S1")
    published = {(r["C"],int(float(r["D"]))):int(float(r["F"])) for r in rows}
    original = {(r[0],int(r[2]),r[5]) for r in raw}
    require(all(int(r[1])+1 == int(r[2]) for r in raw), "peak width")
    require(len(original) == len(raw) == len(published) == 1308, "peak count")
    require({(c,p) for c,p,_ in original} == set(published), "S1 vs BED")
    require({(c,p) for c,p,s in old & original} ==
            {key for key,v in published.items() if v == 0}, "S1 distance zero")
    stats.update(peaks_2013=len(original), same_as_reference=len(old & original))
    near = ev.Intervals()
    for c,p,s in original:
        near.add(c,s,p-101,p+100,1)
    return original, near


def applicability(folder, refs, index, stats):
    """Verify all S4 rows against the same oriented reference, independent of outcome."""
    src = ev.sheet(folder/"maz4.xlsx",1,"Sheet1")
    header = next(src)
    require([header[k] for k in ("B","C","D","G","W","AB")] ==
            ["chr","start","end","strand","confGroup","SCARLET_m6A_percent"], "S4")
    seen = set()
    for r in src:
        c,p,s = r["B"],int(float(r["C"])),r["G"]
        require(float(r["C"]) == p == float(r["D"]) and s in ("+","-"), "S4 point")
        local = refs[c][p-3:p+2]
        require((local if s=="+" else ev.reverse(local))[2:] == "ACA", "S4 reference")
        stats["s4_rows"] += 1
        stats["s4_grouped"] += int(r["W"] != "NA")
        stats["s4_ge2"] += int(r["W"] not in ("NA","0","1"))
        stats["s4_direct"] += int(r["AB"] != "NA")
        seen.add((c,p,s))
    stats["s4_unique"] = len(seen)
    for (c,p),(_,s,context) in index.items():
        local = context if s=="+" else ev.reverse(context)
        stats["old_compatible"] += int(local[2:] == "ACA")
        stats["s4_exact"] += int((c,p,s) in seen)
        stats["old_final_"+local[-1]] += 1
    require(stats["old_compatible"] == stats["s4_exact"] == 0, "revisit S4 classification")


def windows(folder, stats):
    names = {r[9]:r[6].split(".")[0] for r in csv.reader(
        (folder.parent/"H024/r64info.txt").read_text().splitlines(),delimiter="\t")
             if len(r)>=10 and not r[0].startswith("#")}
    regions = ev.Intervals()
    src = ev.sheet(folder/"rme1.xlsx",1,"Sheet1")
    header = next(src)
    require([header[k] for k in "ABCDEFGHIJKLN"] ==
            "Chr|Window Start|Window End|WT1|WT2|WT3|MEAN|MUT1|MUT2|MUT3|MEAN2|FC|SGD_Symbol".split("|"),
            "Bushkin columns")
    strong = set()
    for r in src:
        ref, lo, hi, gene = names[r["A"]], int(r["B"]), int(r["C"]), r["N"]
        require(gene[0] == "Y" and gene[6] in "WC" and 0 < lo <= hi, "window")
        stats["b_width_not_multiple_50"] += int((hi-lo+1)%50 != 0)
        strand = "+" if gene[6] == "W" else "-"
        a,b = ([float(r[x]) for x in keys] for keys in ("DEF","HIJ"))
        ratio = float(r["L"])
        require(isclose(fsum(a)/3,float(r["G"])) and isclose(fsum(b)/3,float(r["K"]))
                and isclose(fsum(a)/fsum(b),ratio), "means and FC")
        flags = (True,ratio>=2,ratio>=1.75,ratio<1,ratio<=.5,min(a)>max(b),max(a)<min(b))
        if flags[1]:
            strong.add(gene)
        for key,flag in zip(WINDOWS,flags):
            stats["b_"+key] += int(flag)
        regions.add(ref,strand,lo-1,hi,(gene,lo,flags,stats["b_window"],ratio))
    stats["b_twice_genes"] = len(strong)
    require((stats["b_window"],stats["b_twice"],len(strong)) == (6952,118,117), "Bushkin totals")
    return regions


def window_flags(regions, target, strand, gene):
    hits = []
    if target:
        ref, pos, flipped = target
        if flipped:
            strand = "-" if strand=="+" else "+"
        hits = regions.at(ref,strand,pos)
    same = [(lo,v,i,ratio) for name,lo,v,i,ratio in hits if name == gene]
    require(len(same)<=1, "multiple windows need separate adjudication")
    values = {t:int(any(v[j] for _,v,_,_ in same)) for j,t in enumerate(WINDOWS)}
    values.update(any_gene=int(any(v[1] for _,_,v,_,_ in hits)),
                  open_left=int(any(v[1] and pos>lo for lo,v,_,_ in same)),
                  region=same[0][2] if same else 0, ratio=same[0][3] if same else "")
    return values


def rebuild(root, index, rows):
    verify(root)
    folder = root/"H025"
    stats = Counter()
    original, near = peaks(folder,stats)
    refs = ev.reference(root/"H024/epiref.fa")
    applicability(folder,refs,index,stats)
    keys = ev.anchors(refs,index)
    r64 = {k.split(".")[0]:v for k,v in ev.reference(root/"H024/r64.fa.gz").items()}
    mapping = ev.find_once(r64,keys)
    genes = sorted(ev.gene_info(root/"H024",Counter())[0])
    regions = windows(folder,stats)
    gap = gaps(root,index)
    data,labels = [],{}
    for (ref,p),(i,strand,_) in sorted(index.items(),key=lambda item:item[1][0]):
        r = rows[i-1]
        require(r["id"] == i and r["r64"] == (i in mapping), "R64 map")
        if r["lower"]<10:
            continue
        gene = genes[r["gene"]-1] if r["gene"] else None
        obs = window_flags(regions,mapping.get(i),strand,gene)
        if obs["region"]:
            obs["region"] = labels.setdefault(obs["region"],len(labels)+1)
        data.append(dict(id=i,gap=gap[i][0],wt_mean=gap[i][1],peak=int((ref,p,strand) in original),
                         peak100=int(bool(near.at(ref,strand,p))),
                         **obs))
    stats["linked_windows"] = len(labels)
    return {"records":data,"checks":[dict(item=k,n=v) for k,v in sorted(stats.items())]}


def save(name, rows, check, folder="results"):
    path = BASE/folder/(name+".csv")
    formatted = [{k:format(v,".12g") if isinstance(v,float) and folder=="results" else v
                  for k,v in r.items()} for r in rows]
    buf = csv_bytes(formatted,list(rows[0]))
    if check:
        require(buf == path.read_bytes().replace(b"\r\n",b"\n"), str(path))
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(buf)


def load(root=None,check=True):
    rows,index = frozen(root)
    if root is not None:
        prior = ev.extract(root,index)
        for k,items in prior.items():
            h24["save"]("data",k,items,True)
    else:
        prior = {k:h24["table"](k) for k in ("context","matches","calls")}
    h24["observations"](rows,prior["context"],prior["matches"])
    h24["historical"](rows,prior["calls"])
    if root is not None:
        for name,data in rebuild(root,index,rows).items():
            save(name,data,check,"data")
    eligible = [r for r in rows if r["lower"] >= 10]
    with (BASE/"data/records.csv").open(encoding="utf8") as f:
        for r,a in zip(eligible,csv.DictReader(f),strict=True):
            require(r["id"] == int(a["id"]), "missing or misordered row")
            r.update({k:float(v) if v and k in ("gap","wt_mean","ratio") else
                      ("" if k=="ratio" else int(v)) for k,v in a.items()})
            require(bool(r["region"]) == bool(r["window"]) == bool(r["ratio"]), "region")
            r["both"] = r["ge"] * r["gt"]
            r["comparable"] = int(bool(r["r64"] and r["gene"]))
            require(r["primary"] == (not r["old"] and r["gap"]>.1), "primary")
            require(r["peak"] <= r["peak100"] and r["twice"]<=r["method"]<=r["window"]
                    <=r["comparable"] and r["open_left"]<=r["twice"]<=r["any_gene"], "nested flags")
    require(len(eligible)==17281 and sum(r["old"] for r in eligible)==158, "eligibility")
    return eligible
