"""Verify the author archives and build compact, anonymous score tables."""
from collections import Counter, defaultdict
import csv
import hashlib
from math import fsum
from pathlib import Path
import runpy
import xml.etree.ElementTree as ET
import zipfile

from metrics import ORDER, band, call, keep, per_site, require, settings, sums

BASE = Path(__file__).resolve().parent
H22 = runpy.run_path(str(BASE.parent/"H022-error-information/extract.py"))
REPO = "https://raw.githubusercontent.com/novoalab/EpiNano/2ca4b058409f8452d314e6760a04e61d66086ac4/Reference_sequences/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC6734003.1/"
SOURCES = [
    ("H021/"+H22["ARCHIVE"], H22["DIGESTS"]["H021/"+H22["ARCHIVE"]], PMC+H22["ARCHIVE"]),
    ("H021/PMC6734003.xml", "4dc0c853368c824fc946adf82b6ef40c6e20edc8d86b1c63adb01621bfe06dff", PMC+"PMC6734003.1.xml"),
    ("H023/2019.docx", "2c239ba3f202e4d5390f7ae004ddc60f4f0e4c2e929a27d543b674934b789ac7", PMC+"41467_2019_11713_MOESM1_ESM.docx"),
    ("H023/known.txt", "d4c6d25378d83c41670acf89070a4b15858e6d0a08822d0469572d9b70aaa49a", REPO+"known.modifications.txt"),
    ("H023/sites.md", "f91d1b6ecde0cd3fbafb7655d1f63cf08b3017e585eaf502d7db86ba561914ea", REPO+"readme.md"),
    ("H023/Schwartz.xml", "edbaaaa695e8c45d292ea2318db720ea400b76f9cc90d4d5e71bfa49b92854b7",
     "https://pmc-oa-opendata.s3.amazonaws.com/PMC3956118.1/PMC3956118.1.xml"),
]


def verify(root):
    for path, digest, _ in SOURCES:
        require(hashlib.sha256((root/path).read_bytes()).hexdigest() == digest, path)
    note = (root/"H023/sites.md").read_text(encoding="utf8")
    require("1-based" in note and "PMC3956118" in note, "reference legend")
    older = "".join(ET.parse(root/"H023/Schwartz.xml").find(".//abstract").itertext())
    require("1,308 putatively methylated sites" in older, "2013 scope")
    body = " ".join("".join(ET.parse(root/"H021/PMC6734003.xml").getroot().itertext()).split())
    for text in ("117 out of 363", "60,794", "61,163", "61,363", "s1 ≥ 0.5", "(Mwt/Mko) > 1.5", "Mwt > 0.5"):
        require(text in body, text)
    with zipfile.ZipFile(root/"H023/2019.docx") as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    tables = [t for t in doc.iter() if t.tag.endswith("}tbl")]
    t = tables[3]
    values = [["".join(c.itertext()).strip() for c in r if c.tag.endswith("}tc")]
              for r in t if r.tag.endswith("}tr")]
    require(values[0][1] == "EPINANO v.1.0" and [r[0] for r in values[1:5]] == ["TP","FN","FP","TN"], "Table 4")
    counts = [int(r[1].replace(",", "")) for r in values[1:6]]
    require(sum(counts[:4]) == counts[4] == 61163, "Table 4 total")
    return counts[:4]


def positions(root):
    with (root/"H023/known.txt").open(encoding="utf8") as f:
        reference = {}
        for row in csv.reader(f, delimiter="\t"):
            coord = row[0], int(row[1])
            require(coord not in reference and row[8] == "Methylated" and len(row[9]) == 9, "reference entry")
            require(row[2] in ("+","-") and row[9][4] == "A", "reference orientation")
            stored = row[9][2:7]
            if row[2] == "-":
                stored = stored.translate(str.maketrans("ATGC","TACG"))[::-1]
            reference[coord] = (stored,row[2])
    with zipfile.ZipFile(root/"H021"/H22["ARCHIVE"]) as z:
        samples = [H22["sample"](z,s) for s in ORDER]
    keys = sorted(set.intersection(*(set(s) for s in samples)))
    groups = {s:i+1 for i,s in enumerate(sorted({k[2] for k in keys}))}
    seen, strands = set(), Counter()
    marked, other = [], []
    for key in keys:
        chrom, window, context = key
        offsets = list(map(int,window.split(":")))
        require(offsets == list(range(offsets[0],offsets[0]+5)), "window order")
        coord = chrom, offsets[2]
        require(coord not in seen, "ambiguous position")
        seen.add(coord)
        scores, depths = zip(*(s[key] for s in samples))
        record = (groups[context], scores, depths)
        if coord in reference:
            expected, strand = reference[coord]
            require(context == expected, "context mismatch")
            strands[strand] += 1
            marked.append(record)
        else:
            other.append(record)
    require(len(reference)==1308 and len(seen)==61163, "source totals")
    info = dict(reference=len(reference), shared=len(seen), marked=len(marked), plus=strands["+"],
                minus=strands["-"], outside=len(reference)-len(marked), unmarked=len(other),
                half_scores=sum(v.count(.5) for _,v,_ in marked+other),
                half_sites=sum(.5 in v for _,v,_ in marked+other))
    return marked, other, info


def strata(marked, other):
    groups = defaultdict(list)
    for c,v,h in marked:
        groups[c,band(min(h))].append(per_site(v))
    controls = defaultdict(list)
    for c,v,h in other:
        key = c,band(min(h))
        if key in groups:
            controls[key].append(per_site(v))
    for (c,lower), cases in sorted(groups.items()):
        rest = controls[c,lower]
        require(rest, "no comparable unmarked positions")
        stat = dict(context=c, lower=lower, n_marked=len(cases), n_unmarked=len(rest))
        for tag,group in (("marked",cases),("unmarked",rest)):
            for field, vec in zip(("wt","ko","delta","zero","site"),zip(*group)):
                stat[tag+"_"+field] = fsum(vec)/len(vec)
        for name,idx in (("wt",0),("ko",1),("delta",2)):
            # Twice the number of pairwise wins, ties count once.
            stat[name+"_wins2"] = sum(int(a[idx]>u[idx])*2+int(a[idx]==u[idx]) for a in cases for u in rest)
        yield stat


def extract(root):
    tp,fn,fp,tn = verify(root)
    marked, other, info = positions(root)
    observed = [dict(method="supplement_4", in_called=tp, in_other=fn, out_called=fp, out_other=tn)]
    for incl in (True,False):
        a,b = [sum(call(v,incl) for _,v,_ in group) for group in (marked,other)]
        observed.append(dict(method="pseudocode_ge" if incl else "prose_gt",
                             in_called=a, in_other=len(marked)-a, out_called=b, out_other=len(other)-b))
    stats = []
    for cut,rule,w,k in settings():
        batch = [v for _,v,h in other if keep(h,cut,w,k,rule)]
        avg = None
        if cut == 1:
            avg = fsum(v[i] for _,v,_ in marked+other for i in (3,4,5) if i != w+3)/(2*info["shared"])
        stats.append(dict(cut=cut, selection=rule, wt_out=w+1, ko_out=k+1,
                          overall_wt=avg if avg is not None else "", **sums(batch,w,k,avg)))
    return {
        "sources":[dict(file=p,sha256=h,url=u) for p,h,u in SOURCES],
        "alignment":[info], "classification":observed,
        "marked":[dict(id=i,context=c,**dict(zip(ORDER,v)),**{"n_"+s:t for s,t in zip(ORDER,h)})
                  for i,(c,v,h) in enumerate(marked,1)],
        "unmarked":stats, "strata":list(strata(marked,other))
    }
