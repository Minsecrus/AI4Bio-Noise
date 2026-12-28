"""Recover anonymous historical labels and check the identity of published tables."""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from math import fsum, sqrt
from bisect import bisect_left
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
PRIOR = BASE.parent / "H024-later-evidence"
sys.path.insert(0, str(PRIOR))
try:
    import evidence as ev
    from freeze import csv_bytes, frozen, require
finally:
    sys.path.pop(0)

N = 1307
SIZES = (131,)*7 + (130,)*3
FOLDS = [j for j, size in enumerate(SIZES, 1) for _ in range(size)] * 2
SINGLE = ("PSNP", "PSDNP", "PSTNP", "PSFNP", "PSFiveNP")
# One-based worksheet rows, including the header. Left to right as printed.
PANELS = {"3K": (104593,80371,73267,68640,116768), "S3D": (21561,44061,14890,33592)}
OTHER = ("PCP_predict", "GAC_RFH_independent_test__")
VOTE = "PCP_RFHC-GAC_vote_psnp"
TABLE2 = [(74.28,74.89,73.67,.4860), (73.82,72.75,74.90,.4774),
          (70.07,69.99,70.16,.4020), (67.32,67.70,66.95,.3469), (65.26,65.72,64.80,.3054)]


def verify(root):
    for folder in [BASE, PRIOR, BASE.parent/"H025-old-labels"]:
        for r in csv.DictReader((folder/"data/sources.csv").read_text("utf8").splitlines()):
            p = root/r["file"]
            require(hashlib.sha256(p.read_bytes()).hexdigest() == r["sha256"], p.name)
    folder = root/"H026"
    with gzip.open(folder/"historical/geo.soft.gz", "rt", encoding="utf8") as f:
        geo = f.read().splitlines()
    require(sum(x.startswith("^SAMPLE =") for x in geo) == 67 and
            [x for x in geo if x.startswith("!Sample_supplementary_file")] ==
            ["!Sample_supplementary_file_1 = NONE"]*67, "2013 SOFT")
    require((folder/"priority/geo.txt").read_text().count("genes.expression.txt.gz") == 6,
            "GSE126213 file list")
    neg = folder/"neg"
    log = json.loads((neg/"EL_psnp_history.json").read_bytes())
    require(log[-1]["commit"]["author"]["date"].startswith("2017-11-28") and
            (neg/"EL_psnp_early.csv").read_bytes()==(neg/"EL_PSNP.csv").read_bytes(), "PSNP date")
    require("randomly partitioned" in (neg/"EL_PMC6082921.1.xml").read_text("utf8"), "EL text")
    for name in ("PCP","RFH_independent_test","PSNP"):
        notebook = json.loads((neg/f"EL_{name}.ipynb").read_bytes())
        code = "".join("".join(c["source"]) for c in notebook["cells"])
        require("KFold(n_splits=division_num,shuffle=False)" in code.replace(" ",""), name)


def labelled(lines):
    rows = [x.strip() for x in lines if x.strip() and not x.strip().isdigit()]
    ids = [i for i,t in enumerate(rows) if t.startswith(">")]
    require([rows[i] for i in ids] == [f">{g}{j}" for g in "PN" for j in range(1,N+1)],
            "benchmark order")
    require([i+1 for i in ids] == [i for i,t in enumerate(rows) if re.fullmatch("[ACGU]{51}",t)],
            "benchmark content")
    return [(rows[i],rows[i+1]) for i in ids]


def benchmark(folder, stats):
    import pymupdf
    with ZipFile(folder/"neg/mmc1.doc") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    a = labelled("".join(x.text or "" for x in p.findall(".//{*}t")) for p in doc.findall(".//{*}p"))
    with pymupdf.open(folder/"lineage/ab15_1.pdf") as pdf:
        b = labelled(line for page in pdf for line in page.get_text().splitlines())
    c = labelled((folder/"neg/EL_m6a_data.txt").read_text("ascii").splitlines())
    require(a == b == c, "two publication attachments vs EL input")
    stats["identical_input_rows"] = len(a)
    return [v.replace("U","T") for _,v in a]


def accuracy(y):
    tp, fn, tn, fp = [sum((r[0],r[1]) == k for r in y) for k in ((1,1),(1,0),(0,0),(0,1))]
    return (100*(tp+tn)/len(y), 100*tp/(tp+fn), 100*tn/(tn+fp),
            (tp*tn-fp*fn)/sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)))


def scores(folder, name):
    with (folder/f"EL_{name}.csv").open(encoding="utf8") as f:
        rows = [tuple(map(float,r)) for r in csv.reader(f)]
    pattern = [1]*N+[0]*N if name == VOTE else [label for size in SIZES
                                                for label in (1,0) for _ in range(size)]
    require([a for a,b,s in rows] == pattern and all(b in (0,1) and 0<=s<=1 for a,b,s in rows), name)
    return sorted(rows,key=lambda r:-r[0])  # stable, retaining the order within classes


def audit(folder, groups, stats):
    dup = [v for v in groups.values() if len(v)>1]
    require(len(dup) == 2 and all(len(d)==2 and FOLDS[d[0]]==FOLDS[d[1]] and d[0]>=N
                                 for d in dup), "duplicate structure")
    tables, checks = {}, []
    for name in (*SINGLE,*OTHER,VOTE):
        y = tables[name] = scores(folder,name)
        folds = [accuracy([r for r,k in zip(y,FOLDS) if k==i]) for i in range(1,11)]
        avg = [fsum(v)/10 for v in zip(*folds)]
        metric = accuracy(y)
        equal = sum(y[i][2]==y[j][2] for i,j in dup)
        repeats = Counter(r[2] for r in y[N:] if r[2]!=.5)
        checks.append(dict(table=name,duplicate_scores_equal=equal,
                      tied_negative_pairs_excluding_half=sum(n*(n-1)//2 for n in repeats.values()),
                      **dict(zip(("fold_acc","fold_sn","fold_sp","fold_mcc"),avg)),
                      **dict(zip(("pool_acc","pool_sn","pool_sp","pool_mcc"),metric))))
        if name in SINGLE:
            require(equal == 2 and all(y[i]==y[j] for i,j in dup), "inconsistent duplicate "+name)
            require(tuple(round(x,d) for x,d in zip(avg,(2,2,2,4))) == TABLE2[SINGLE.index(name)],
                    f"check table 2 {name} {avg}")
    for i,(a,b,s) in enumerate(tables[VOTE]):
        votes = [tables[n][i] for n in (*OTHER,SINGLE[0])]
        require(b == (sum(t[1] for t in votes)>=2) and abs(s-fsum(t[2] for t in votes)/3)<1e-11,
                "cannot recover vote")
        stats["vote_ne_half"] += int(b != (s>=.5))
        stats[f"vote_{int(a)}_{int(b)}"] += 1
    notebook = json.loads((folder/"EL_PSNP.ipynb").read_bytes())
    log = notebook["cells"][0]["outputs"][1]["text"]
    printed = [float(line) for line in log if re.fullmatch(r"0\.\d+",line.strip())]
    require(len(printed)==10,"notebook log")
    for k,y in enumerate(printed,1):
        actual = accuracy([r for r,j in zip(tables["PSNP"],FOLDS) if j==k])[0]/100
        stats["psnp_matching_printed_folds"] += int(abs(actual-y)<1e-9)
    return {name:tables[name] for name in SINGLE}, checks


def old_sites(root, stats):
    with (root/"H023/known.txt").open(encoding="utf8") as f:
        rows = list(csv.reader(f,delimiter="\t"))
    ids = {r[6]:r for r in rows}
    raw = list(ev.sheet(root/"H025/s1.xlsx",1,"TableS1CerPeaks"))[1:]
    peaks = {(r["C"],int(float(r["D"]))):r for r in raw}
    with gzip.open(root/"H025/geo13.bed.gz","rt") as f:
        bed = list(csv.reader(f,delimiter="\t"))
    old = {}
    for c,lo,p,record,score,strand in bed:
        gene,ident = record.rsplit("_",1)
        b, a = ids[ident], peaks[c,int(p)]
        d = int(float(a["F"]))
        require(gene == b[14] == a["A"] and c == b[0] and strand == b[2] and d==int(b[5])
                and all(abs(float(x)-float(score))<1e-10 for x in (a["E"],b[3])), "peak crosswalk")
        key = (c,int(b[1]),strand)
        old[key] = (d,(c,int(p),strand),gene)
    require(len(old)==len(rows)==len(ids)==len(bed)==len(raw)==len(peaks)==1308, "2013")
    stats["unique_gene_ids"] = len({r[2] for r in old.values()})
    stats["distance_conflicts"] = sum(abs(k[1]-p[1])!=d for k,(d,p,_) in old.items())
    return old


def followup(root, stats):
    data = list(ev.sheet(root/"H024/hybrid3.xlsx",2,"tableS3_m6Apeaks_Yeasts"))
    require([data[0][c] for c in "GHIJKL"] == [f"m6Ascore_RS{g}_rep{j}"
             for g in (87,122) for j in (1,2,3)], "S3 columns")
    later = {}
    for r in data[1:]:
        k = ev.chrom(r["C"]),int(r["D"]),r["B"]
        v = [float(r[c]) for c in "GHIJKL"]
        strong,sep,rev = ev.parent(v[:3],v[3:])
        alt = int(float(r["AE"])>3 and float(r["AE"])>3*float(r["AF"]))
        later[k] = (r["A"],dict(strong=strong,separated=strong*sep,reverse=rev,alt=alt))
        stats["s3_mean_change"] += int(strong!=alt)
    require(len(later)==len(data)-1==2349, "S3 uniqueness")
    return later


def find_keys(refs, groups):
    # Exact whole-record lookup only. Never assign the first of several matches.
    keys, locations = {}, defaultdict(list)
    for v in groups:
        require(v[25]=="A", "center")
        keys[v],keys[ev.reverse(v)] = (v,"+"),(v,"-")
    for c,s in refs.items():
        for start in range(len(s)-50):
            hit = keys.get(s[start:start+51])
            if hit:
                locations[hit[0]].append((c,start+26,hit[1]))
    return locations


def other_method(root, targets, old, later, unique, stats):
    rows = ev.sheet(root/"H025/maz4.xlsx",1,"Sheet1")
    require(next(rows)["AC"]=="prevKnown_m6ASeqSite","S4")
    hits = defaultdict(set)
    tagged = set()
    panels = {}
    labels = {i:(name,j) for name,ids in PANELS.items() for j,i in enumerate(ids,1)}
    for i,r in enumerate(rows,2):
        stats["s4_rows"] += 1
        k = r["B"],int(float(r["C"])),r["G"]
        if i in labels:
            name,j = labels[i]
            panels[name,j] = (k,dict(panel=name,column=j,old=int(k in old),
                     benchmark=int(k in unique),s4=r["W"],direct_pct=r["AB"],
                     listed=int(k in later),strong=later[k][1]["strong"] if k in later else 0))
        if k in targets:
            hits[k].add(-1 if r["W"]=="NA" else int(r["W"]))
            if k in old:
                stats["s4_old_rows"] += 1
                require(r["AB"]=="NA", "SCARLET cell")
            else:
                stats["s4_other_direct_rows"] += int(r["AB"]!="NA")
        if r["AC"] in ("TRUE","1"):
            require(k in old and k not in tagged, "S4 flag")
            tagged.add(k)
    require(tagged == (old.keys() & hits.keys()) and len(tagged)==590,"S4 vs old")
    stats["s4_multiple_groups"] = sum(len(v)>1 for v in hits.values())
    require([int(panels["3K",j][1]["direct_pct"]) for j in range(1,6)]==[32,4,32,7,9],
            "figure 3K left-to-right")
    direct = [panels["S3D",j][0] for j in range(1,5)]
    require([old[k][0] for k in direct]==[311,242,160,128], "figure S3D left-to-right")
    return ({k:next(iter(v)) if len(v)==1 else -3 for k,v in hits.items()},
            set(direct),[panels[k][1] for k in sorted(panels)])


def displaced(words, where, scores, later):
    """Circular offsets within each original negative fold, before exclusions."""
    result = []
    for shift in (0,-1,1,-2,2,"reverse"):
        start = N
        pairs = []
        for size in SIZES:
            for j in range(size):
                hits = where[words[start+j]]
                if len(hits)==1:
                    idx = size-1-j if shift=="reverse" else (j+shift)%size
                    pairs.append((int(scores[start+idx][1]),int(hits[0] in later)))
            start += size
        result.append(dict(shift=shift,n=len(pairs),yes=sum(v for v,h in pairs),
                           total=sum(h for v,h in pairs),yes_hit=sum(v*h for v,h in pairs)))
    return result


def rebuild(root):
    stats = Counter()
    verify(root)
    baseline, index = frozen(root)
    old = old_sites(root,stats)
    later = followup(root,stats)
    words = benchmark(root/"H026",stats)
    groups = defaultdict(list)
    for i,w in enumerate(words):
        groups[w].append(i)
    tables, checks = audit(root/"H026/neg",groups,stats)
    refs = ev.reference(root/"H024/epiref.fa")
    where = find_keys(refs,groups)
    unique = {v[0] for v in where.values() if len(v)==1}
    s4,direct_sites,panels = other_method(root,unique|old.keys(),old,later,unique,stats)
    shifts = displaced(words,where,tables["PSNP"],later)
    annotations,genes,near,_,_ = ev.gene_info(root/"H024",Counter())
    contexts = {v:i for i,v in enumerate(sorted({w[23:28] for w in groups}),1)}
    pho,pm,timing,tm = ev.regions(root/"H024",ev.anchors(refs,{(c,p):(i,d,refs[c][p-3:p+2])
                  for i,(c,p,d) in enumerate(sorted(unique))}),Counter())
    ref_id = {k:i for i,k in enumerate(sorted(unique))}
    require(len(ref_id)==len({k[:2] for k in unique}), "same point in both directions")
    def outcome(k):
        rec = later.get(k)
        return dict(s4=s4.get(k,-2), listed=int(bool(rec)),
                    **(rec[1] if rec else dict(strong=0,separated=0,reverse=0,alt=0)))

    history = []
    for k,(d,p,gene) in old.items():
        direct = int(k in direct_sites)
        stats["old_gene_disagreement"] += int(k in later and later[k][0]!=gene)
        history.append(dict(distance=d,actual=abs(k[1]-p[1]),direct=direct,
                            peak=int(p in later),**outcome(k)))
    require(sum(r["direct"] for r in history)==4,"S3D identities")
    records = []
    for w,ids in groups.items():
        i = ids[0]
        positive = int(i<N)
        require(all((j<N)==positive for j in ids), "contradictory labels")
        hits = where[w]
        stats[f"class_{positive}_keys"] += 1
        stats[f"class_{positive}_rows"] += len(ids)
        if len(hits)!=1:
            stats[f"class_{positive}_ambiguous" if hits else f"class_{positive}_absent"] += 1
            stats[f"class_{positive}_excluded_any_s3"] += int(any(k in later for k in hits))
            continue
        k = hits[0]
        c,p,strand = k
        gene = genes.at(c,strand,p)
        end = 0
        if len(gene)==1:
            _,_,lo,hi = annotations[next(iter(gene))]
            end = 1+bisect_left([100,250,500,1000],hi-p if strand=="+" else p-lo-1)
        j = ref_id[k]
        time = int(bool(ev.labels(j,strand,timing,tm) & {1,2,3,4,5})) if j in tm else -1
        bound = int(bool(ev.labels(j,strand,pho,pm) & {"High-score","Lower-score"})) if j in pm else -1
        require(w[23] in "AGT" and w[24] in "AG" and w[25:27]=="AC", "S3 broad context")
        extended = int(w[20]=="A" and w[23] in "AG" and w[24:27]=="GAC" and w[29]=="T")
        h = index.get((c,p))
        base = baseline[h[0]-1] if h and h[1]==strand else None
        if base:
            require(base["old"] == (k in old), "H024 status")
        r = dict(label=positive,copies=len(ids),fold=FOLDS[i],distance=old[k][0] if k in old else -1,
                 near=int(bool(near.at(c,strand,p))),gene=min(len(gene),2),end=end,
                 context=contexts[w[23:28]],extended=extended,time=time,bound=bound,
                 epi=int(bool(base)),primary=base["primary"] if base else 0,**outcome(k))
        for j,name in enumerate(SINGLE,1):
            _,vote,score = tables[name][i]
            r.update({f"call{j}":int(vote),f"score{j}":score})
        records.append(r)
    for data in (history,records):
        data.sort(key=lambda r:tuple(r.values()))
    return dict(history=history,records=records,alignment=checks,panels=panels,offsets=shifts,
                checks=[dict(item=k,n=v) for k,v in sorted(stats.items())])
