"""Verify H012 selection, H021 source anchors, and descriptive contrasts."""
import argparse
import csv
from decimal import Decimal as D
import hashlib
from html.parser import HTMLParser
import io
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parent
CASES = ["5", "10", "11", "28", "119"]
MARKS = {
    "c5": ["157 versus 6.6", "138 and 52", "109 and 82", "22 (8–35)"],
    "c10": ["73 of 170", "2 of 436", "ten molecules", "43–49%"],
    "c11": ["2.55%", "0.10–0.23%", "exceeded every carrier"],
    "c28": ["37%", "13%", "indistinguishable"],
    "c119": ["0.40–0.58", "0.01–0.08", "68–91%", "0.83 to 0.06", "27 of them"],
    "PMC12344493": ["0.28%", "no preference for CpG dinucleotides"],
    "PMC13334186": ["CHH sites showed negligible", "not analyzed further"],
    "PMC5722686": ["MT-ND5", "Figure 4D"],
    "PMC6851129": ["13.5%", "MT-ND5", "cross-reactivity", "Ab208196"],
    "PMC6734003": ["117 out of 363", "61,163"],
    "PMC10076423": ["52.79%", "28.68%", "9.21%", "4.52%"],
}


def require(expr, text):
    if not expr:
        raise ValueError(text)


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.parts = []
        self.meta = {}

    def handle_data(self, data):
        self.parts.append(data)

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "meta":
            self.meta[a.get("name", a.get("property"))] = a.get("content")
        if tag == "link" and a.get("rel") == "canonical":
            self.meta["canonical"] = a["href"]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sources(base):
    manifest = read(ROOT/"data/sources.csv")
    require(len(manifest) == len(MARKS), "manifest")
    found = set()
    for r in manifest:
        f = base/r["path"]
        code = f.name.split(".")[0]
        raw = f.read_bytes()
        require(hashlib.sha256(raw).hexdigest() == r["sha256"], f.name+" version")
        if f.suffix == ".xml":
            doc = ET.fromstring(raw)
            require(doc.findtext('.//article-id[@pub-id-type="doi"]') == r["doi_or_case"], code)
            contents = "".join(doc.itertext())
        else:
            doc = Page()
            doc.feed(raw.decode())
            require(doc.meta["citation_publication_date"] == "2026/12/17", code)
            require(doc.meta["canonical"] == r["url"] and code == "c"+r["doi_or_case"], code)
            contents = " ".join(doc.parts)
        text = " ".join(contents.split())
        for mark in MARKS[code]:
            require(mark in text, f"{code}: {mark}")
        found.add(code)
    require(found == set(MARKS), "missing source")


def contrasts(obs):
    out = [["case","measurement","a_percent","b_percent","gap_pp","ratio"]]
    for r in obs:
        a,b = (D(r["n_"+k])/D(r["d_"+k]) for k in ("a","b"))
        require(0 < b <= 1 and 0 <= a <= 1, "rates")
        out.append([r["case"],r["label"],*[format(v, ".10g") for v in
                                          (100*a,100*b,100*(a-b),a/b)]])
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--source",type=Path)
    args = parser.parse_args()
    if args.source:
        sources(args.source)
    old = read(ROOT.parent/"H012-anomaly-followup/data/screening.csv")
    selected = [k for r in old if r["decision"]=="exclude"
                and ("测量误差中的结构" in r["reason"] or "粗粒度统计" in r["reason"])
                for k in r["ids"].split(",")]
    require(selected == CASES, "H012 exclusion groups")
    for table in ("cases","searches"):
        require([r["case"] for r in read(ROOT/f"data/{table}.csv")] == CASES, table)
    data = read(ROOT/"data/observations.csv")
    require([r["case"] for r in data] == ["5"]*3+CASES[1:]+["119","history","history"], "observations")
    rows = contrasts(data)
    require(D(rows[2][4])-D(rows[3][4]) == D("5.9"), "double difference")
    require(D(rows[7][4]) == 32, "nearest endpoints")
    buf = io.StringIO()
    csv.writer(buf,lineterminator="\n").writerows(rows)
    out = ROOT/"results/contrasts.csv"
    if args.check:
        require(out.read_text(encoding="utf-8")==buf.getvalue(), "contrast file")
    else:
        out.parent.mkdir(exist_ok=True)
        out.write_text(buf.getvalue(),encoding="utf-8",newline="\n")
    print("H021 OK: 5 cases, 10 descriptive comparisons")


if __name__ == "__main__":
    main()
