"""Read publication tables, cross-check coordinate systems, emit anonymous flags only."""
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import runpy
from io import BytesIO
from math import fsum, isfinite
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from freeze import BASE, METRICS, OLD, require


def verify(root):
    with (BASE / "data/sources.csv").open(encoding="utf8") as f:
        for r in csv.DictReader(f):
            path = root / r["file"]
            require(hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], str(path))
    texts = {
        "hybrid": ["2482", "2349 identified m6A sites", "nearest DRAC", "GSE232450"],
        "annotation": ["1308 previously well-defined"],
        "varier": ["1286", "SK1 MvO", "GSE193561"],
        "PMC9881176": ["627 Ime4-dependent peaks", "GSE200089"],
        "PMC13461074": ["R64-3-1", "Dierks et al., 2021"],
        "PMC13143229": ["GSE126213"],
    }
    for name, phrases in texts.items():
        body = " ".join("".join(ET.parse(root/"H024"/(name+".xml")).getroot().itertext()).split())
        require(all(p in body for p in phrases), name)
    paper = ET.parse(root/"H021/PMC6734003.xml")
    text = " ".join("".join(paper.getroot().itertext()).split())
    require("previously trained with m6A-modified and unmodified in vitro constructs" in text
            and "GSE126213" in text, "training and yeast sample provenance")


def sheet(file, n, label):
    """Read cached cell values by column name. Never execute spreadsheet content."""
    with ZipFile(file) as z:
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(sheets[n-1].get("name") == label, label)
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open(f"xl/worksheets/sheet{n}.xml") as stream:
            for _, row in ET.iterparse(stream):
                if not row.tag.endswith("}row"):
                    continue
                values = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if cell.get("t") == "s":
                        value = strings[int(value)]
                    elif cell.get("t") == "inlineStr":
                        value = "".join(cell.itertext())
                    if value is not None:
                        values[cell.get("r").rstrip("0123456789")] = value
                if values:
                    yield values
                row.clear()


def chrom(s):
    if s == "chrm":
        return s
    return "chr" + str(int(s.removeprefix("chr")))


class Intervals:
    """BED intervals keyed by reference and strand. Queries use one-based centers."""
    def __init__(self):
        self.bins = defaultdict(list)

    def add(self, ref, strand, start, end, label):
        require(strand in ("+", "-") and start < end, "interval")
        for k in range(start//1000, (end-1)//1000+1):
            self.bins[ref, strand, k].append((start, end, label))

    def at(self, ref, strand, pos):
        return {v for lo,hi,v in self.bins.get((ref, strand, (pos-1)//1000), ()) if lo < pos <= hi}


def gene_info(folder, stats):
    genes = {}
    intervals = Intervals()
    for r in sheet(folder/"s3annotation.xlsx", 1, "tableS6_Yeasts_BED"):
        if r["D"].endswith("__SK1"):
            gene = r["D"][:-5]
            key = chrom(r["A"]), r["F"], int(r["B"]), int(r["C"])
            require(gene not in genes, "duplicate S6 gene")
            genes[gene] = key
            intervals.add(*key, gene)
    require(len(genes) == 6844, "S6 genes")
    with (folder.parent/"H023/known.txt").open(encoding="utf8") as f:
        old = {(r[0], r[2], int(r[1])) for r in csv.reader(f, delimiter="\t")}
    repeated = list(sheet(folder/"annotation.xlsx", 1, "sites"))[1:]
    require(len(repeated) == len(old) == 1308, "old reference count")
    require({(r["A"], r["C"], int(r["B"])) for r in repeated} == old, "2023 reference")
    require(all(r["K"] in intervals.at(r["A"], r["C"], int(r["B"])) for r in repeated), "S6 check")
    stats["old_in_2023_and_s6"] = len(old)
    nearby = Intervals()
    for ref, strand, p in old:
        nearby.add(ref, strand, p-101, p+100, 1)
    peaks = list(sheet(folder/"mi.xlsx", 1, "m6A (miCLIP)"))[1:]
    pos = [r for r in peaks if r["J"] == "Ime4p-dependent"]
    require(len(peaks) == 9519 and len(pos) == 1286, "Varier categories")
    stats["mi_peaks"], stats["mi_dependent"] = len(peaks), len(pos)
    return genes, intervals, nearby, {r.get("H") for r in pos}, {r.get("H") for r in peaks}


def reference(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="ascii") as f:
        entries = [t.split() for t in f.read().split(">") if t]
    refs = {t[0]: "".join(t[1:]).upper() for t in entries}
    require(len(refs) == len(entries), path.name)
    return refs


FLIP = str.maketrans("ATGC","TACG")


def reverse(text):
    return text.translate(FLIP)[::-1]


def find_once(refs, keys):
    """Flag ambiguous matches, including matches on the opposite strand."""
    found = {}
    for ref, text in refs.items():
        for j in range(len(text)-50):
            word = text[j:j+51]
            if word in keys:
                i, flip = keys[word]
                found[i] = None if i in found else (ref, j+26, flip)
    return {i:loc for i,loc in found.items() if loc is not None}


def anchors(refs, index):
    keys = {}
    for (ref,p),(i,strand,context) in index.items():
        require(refs[ref][p-3:p+2] == context, "old reference context")
        text = refs[ref][p-26:p+25]
        if len(text) == 51 and not set(text) - set("ACGT"):
            keys[text], keys[reverse(text)] = (i,False), (i,True)
    unique = find_once(refs, keys)
    return {k:v for k,v in keys.items() if v[0] in unique}


def regions(folder, keys, stats):
    with ZipFile(folder/"pho.zip") as z:
        f = BytesIO(z.read("Table S4.xlsx"))
    rows = list(sheet(f, 1, "Confident peaks (794) CRAC"))[1:]
    require(Counter(r["A"] for r in rows) == {"High-score":295, "Lower-score":332,
            "Ime4-independent":142, "Unspecific":25}, "S4 labels")
    refs = reference(folder/"ncsl.fa.gz")
    pho = Intervals()
    for r in rows:
        start, end = int(r["C"]), int(r["D"])
        require(0 <= start < end <= len(refs[r["B"]]), "S4 interval bounds")
        label = r["A"]
        pho.add(r["B"], r["F"], start, end, label)
        if label in ("High-score","Lower-score"):
            pho.add(r["B"], r["F"], start-1, end, "inclusive")
    stats["pho_intervals"] = len(rows)
    stats["pho_dependent"] = 627
    pmap = find_once(refs, keys)
    refs = {ref.split(".")[0]:text for ref,text in reference(folder/"r64.fa.gz").items()}
    require(len(refs) == 17, "R64 reference")
    timing = Intervals()
    labels = ["SPO_T1","SPO_T3","SPO_T5","SPO_T7","SPO_T9","SPO_841(PC)"]
    for j,name in enumerate(labels, 1):
        rows = list(sheet(folder/"comparative1.xlsx", j, name))
        require(rows[0]["B"] == "chromStart" and rows[0]["C"] == "chromEnd", name)
        stats["intervals_"+name] = len(rows)-1
        for r in rows[1:]:
            start, end = int(r["B"]), int(r["C"])
            require(0 <= start < end <= len(refs[r["A"]]) and r["J"] == "1", "BED bounds")
            timing.add(r["A"], r["F"], start, end, j)
    tmap = find_once(refs, keys)
    stats["unique_old"],stats["unique_ncsl"],stats["unique_r64"] = len(keys)//2,len(pmap),len(tmap)
    return pho, pmap, timing, tmap


def labels(i, strand, table, mapping):
    if i not in mapping:
        return set()
    ref, pos, flipped = mapping[i]
    if flipped:
        strand = "-" if strand == "+" else "+"
    return table.at(ref, strand, pos)


def parent(w, k):
    a, b = fsum(w)/3, fsum(k)/3
    return int(a > 3 and a > 3*b), int(min(w) > max(k)), int(a < b)


def exact(folder, refs, index, intervals, names, stats):
    s3 = list(sheet(folder/"hybrid3.xlsx", 2, "tableS3_m6Apeaks_Yeasts"))
    header = s3.pop(0)
    require([header[c] for c in "BCD"] == ["strand","SK1_chr","SK1_m6A"], "S3 coordinate")
    require([header[c] for c in "GHIJKL"] == [f"m6Ascore_RS{g}_rep{i}"
            for g in (87,122) for i in (1,2,3)], "S3 replicate columns")
    seen, matches = set(), {}
    for r in s3:
        ref, strand, p = chrom(r["C"]), r["B"], int(r["D"])
        require((ref,strand,p) not in seen and strand in ("+","-"), "S3 duplicate")
        seen.add((ref,strand,p))
        s = refs[ref][p-3:p+2]
        local = s if strand == "+" else reverse(s)
        stats["s3_center_a"] += int(local[2] == "A")
        stats["s3_drac"] += int(local[0] in "AGT" and local[1] in "AG" and local[2:4] == "AC")
        valid = int(r["A"] in intervals.at(ref,strand,p))
        stats["s3_s6_gene"] += valid
        v = [float(r[c]) for c in "GHIJKL"]
        require(all(isfinite(x) and x >= 0 for x in v), "S3 scores")
        for group,c in [(v[:3],"AE"),(v[3:],"AF")]:
            stats["s3_mean_mismatch_"+c] += int(abs(fsum(group)/3 - float(r[c])) > 1e-6)
        if (ref,p) in index:
            i,d,_ = index[ref,p]
            if d != strand:
                stats["opposite"] += 1
                continue
            candidate, _, _ = parent(v[:3], v[3:])
            alt = int(float(r["AE"]) > 3 and float(r["AE"]) > 3*float(r["AF"]))
            matches[i] = dict(id=i, s3_gene=names[r["A"]], within_gene=valid,
                              **dict(zip(("w1","w2","w3","k1","k2","k3"), v)), by_mean=alt)
            stats["s3_call_change"] += int(candidate != alt)
    require(len(seen) == 2349, "S3 rows")
    stats["s3_rows"], stats["s3_matches"] = len(seen),len(matches)
    return [matches[i] for i in sorted(matches)]


def old_calls(root, index):
    """Post-hoc, recover both H023 classifications without altering frozen decisions."""
    h22 = runpy.run_path(str(OLD.parent/"H022-error-information/extract.py"))
    with ZipFile(root/"H021"/h22["ARCHIVE"]) as z:
        scores = [h22["sample"](z, tag) for tag in METRICS["ORDER"]]
    result = []
    for key in sorted(set.intersection(*(set(a) for a in scores))):
        chrom_id, window, _ = key
        i = index[chrom_id, int(window.split(":")[2])][0]
        v = [a[key][0] for a in scores]
        ge, gt = (int(METRICS["call"](v, flag)) for flag in (True,False))
        if ge or gt:
            result.append(dict(id=i, ge=ge, gt=gt))
    return result


def extract(root, index):
    verify(root)
    folder = root / "H024"
    stats = Counter()
    genes, intervals, nearby, positive, any_peak = gene_info(folder,stats)
    names = {g:i for i,g in enumerate(sorted(genes),1)}
    refs = reference(folder/"epiref.fa")
    keys = anchors(refs,index)
    matches = exact(folder,refs,index,intervals,names,stats)
    pho, pmap, timing, tmap = regions(folder,keys,stats)
    context = []
    for (ref,p),(i,d,_) in index.items():
        groups = intervals.at(ref,d,p)
        gene = next(iter(groups)) if len(groups) == 1 else None
        end = 0
        if gene:
            _,_,lo,hi = genes[gene]
            distance = hi-p if d == "+" else p-lo-1
            end = 1+bisect_left([100,250,500,1000], distance)
        hits = labels(i,d,pho,pmap)
        times = labels(i,d,timing,tmap)
        context.append(dict(id=i, near=int(bool(nearby.at(ref,d,p))), gene=names.get(gene,0), end=end,
                            mi_gene=int(gene is not None and gene in positive),
                            mi_any=int(gene is not None and gene in any_peak),
                            ncsl=int(i in pmap), pho=int(bool(hits & {"High-score","Lower-score"})),
                            high=int("High-score" in hits), independent=int("Ime4-independent" in hits),
                            inclusive=int("inclusive" in hits), r64=int(i in tmap),
                            times=sum(1<<(j-1) for j in times)))
    return {"matches":matches, "context":context, "calls":old_calls(root,index),
            "checks":[dict(item=k, n=v) for k,v in sorted(stats.items())]}
