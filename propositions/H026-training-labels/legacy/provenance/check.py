"""Check version history and published definitions. Read cached documents only."""
import argparse
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[3] / "data/raw/tier1_fulltext"
H024 = HERE.parents[2] / "H024-later-evidence"
STRAINS = "elife-87860-supp3-v1.xlsx"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def manifest(path):
    with path.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f))
    by_name = {Path(r["file"]).name: r for r in rows}
    require(len(rows) == len(by_name), path)
    return by_name


def verify_papers(files):
    import pymupdf

    with pymupdf.open(files["thesis.pdf"]) as doc:
        def page(n):
            return " ".join(doc[n-1].get_text().split())

        require("10.1101/2023.02.10.528004" in page(9) and "Chapter 4." in page(10),
                "thesis declaration")
        require(all(x in page(80) for x in ("Alexander Maman", "Dierks et al. 2021",
                    "1308", "at least 5 reads per base in the input fraction")), "thesis §2.11")
        require("Figure 28:" in page(116) and "FW5737" in page(188), "thesis figure and appendix")
        rows = re.split(r"(FW\d+)", page(191))
        by_id = dict(zip(rows[1::2], rows[2::2]))
        for code, label in [("FW10386", "Slz1"), ("FW10388", "Npl3"), ("FW10389", "Pab1")]:
            require(re.findall(r"(\w+)-v5-MiniAID", by_id[code]) == [label, label], code)
    with pymupdf.open(files["dierks.pdf"]) as doc:
        text = " ".join(doc[28].get_text().split())
        site, sample = text.split("m6A sample index - m6A-SI")
        require("> 250 for both" in site and "ratio of the sum of coverage" in sample
                and "no normalization for library size" in sample and "whole batch" in sample,
                "Dierks definitions")
    hybrid = "".join(ET.parse(files["hybrid.xml"]).getroot().itertext())
    require("ratio of the sum of normalized coverage reads" in hybrid, "Shachar definition")
    paper = ET.parse(files["annotation.xml"])
    text = "".join(paper.getroot().itertext())
    require("51 bases window" in text and "1308 previously well-defined" in text
            and "Dierks et al., 2021" in text, "Ensinck methods")
    ids = [e.get("id") for e in paper.findall(".//supplementary-material")]
    require(sum(i.startswith("fig") for i in ids) == 17
            and [i for i in ids if i.startswith("fig2")] == [f"fig2s1sdata{i}" for i in (1, 2, 3)],
            "figure data")
    crick = json.loads(files["crick.json"].read_text(encoding="utf8"))
    require([a["name"] for a in crick["files"]] == ["elife-87860-v1.pdf"], "Crick deposit")


def verify_tables(files):
    sys.path.insert(0, str(H024))
    from evidence import sheet
    sys.path.pop(0)
    require(len(list(sheet(files["annotation.xlsx"], 1, "sites"))) == 1309, "S6 rows")
    table = list(sheet(files[STRAINS], 1, "Strains"))
    require(len(table) == 104 and [table[i]["A"] for i in (38, 40)] == ["FW10388", "FW10389"]
            and ["Pab1" in table[i]["B"] for i in range(38, 42)] == [True, True, False, True]
            and "Npl3" in table[40]["B"], "S3 strain labels")
    for version in (1, 2):
        old = list(sheet(files[f"bioV{version}_S3.xlsx"], 1, "Strains"))
        require(old[1:] == table[1:] and old[0] != table[0], "S3 version comparison")
    def blocks(name):
        with gzip.open(files[name], "rt", encoding="utf8") as f:
            return f.read().split("^SAMPLE = ")[1:]

    sub, all_samples = blocks("224835.soft.gz"), blocks("224836.soft.gz")
    require(len(sub) == 76 and len(all_samples) == 215 and sub == all_samples[-76:], "GEO metadata")
    sub = files["224835_filelist.txt"].read_text(encoding="utf8").splitlines()[2:]
    require(len(sub) == 76 and all(s.endswith("\tRDS") for s in sub)
            and sub == files["filelist.txt"].read_text(encoding="utf8").splitlines()[2:], "GEO index")


def verify_citing(files, articles):
    hits = json.loads(files["ebi_citing.json"].read_text(encoding="utf8"))["resultList"]["result"]
    ids = {e["pmcid"] for e in hits if e.get("pmcid")}
    scanned = {name.split("-")[0] for name in articles}
    require(len(hits) == 24 and len(ids) == 15 and scanned == ids - {"PMC10393049", "PMC10474941"},
            "citation snapshot")
    markers = re.compile(r"GSE22483[356]|PRJNA932762|PRJNA934509|FW1038[689]|FW5737", re.I)
    for name in articles:
        text = "".join(ET.parse(files[name]).getroot().itertext())
        require(not markers.search(text), name)
    with ZipFile(files["tx0074.zip"]) as archive:
        selected = [n for n in archive.namelist() if n.lower().endswith((".r", ".rmd", ".md"))
                    or Path(n).name in ("DESCRIPTION", "NAMESPACE")]
        require(len(selected) == 19, "txtools source and documentation")
        text = "\n".join(archive.read(n).decode("utf8") for n in selected)
        require("Version: 0.0.7.4" in text and not markers.search(text)
                and not re.search(r"sample[_ .-]?index|Ensinck", text, re.I), "txtools search")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="read-only, also the default")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    articles = manifest(HERE / "citing.csv")
    rows = manifest(HERE / "sources.csv") | articles
    inherited = manifest(HERE.parent / "sources.csv")
    for name in ("annotation.xml", "annotation.xlsx", "224836.soft.gz", "filelist.txt"):
        rows[name] = inherited[name]
    rows[STRAINS] = manifest(HERE.parent / "samples/sources.csv")[STRAINS]
    rows["hybrid.xml"] = manifest(H024 / "data/sources.csv")["hybrid.xml"]
    require(len(articles) == 13 and len(rows) == 30, "source counts")
    require(all(re.fullmatch("[a-f0-9]{64}", r["sha256"]) and r["url"].startswith("https://")
                for r in rows.values()), "source references")
    require(len({rows[n]["sha256"] for n in ("bioV1.xlsx", "bioV2.xlsx", "annotation.xlsx")}) == 1,
            "S6 version fingerprints")
    require(rows["bioV1_S3.xlsx"]["sha256"] == rows["bioV2_S3.xlsx"]["sha256"], "S3 fingerprints")
    print("30 sources, identical S6 fingerprints across two preprints and eLife")
    if args.verify_local:
        files = {k: RAW / v["file"] for k, v in rows.items()}
        for key, path in files.items():
            require(sha256(path.read_bytes()).hexdigest() == rows[key]["sha256"], path)
        verify_papers(files)
        verify_tables(files)
        verify_citing(files, articles)
        print("Verified definitions, S3/S6, GEO records, 13 citing article XML files and txtools")


if __name__ == "__main__":
    main()
