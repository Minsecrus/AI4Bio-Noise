"""Verify publication records and archived identifiers. No code from deposits is executed."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
H026 = HERE.parents[1]
RAW = HERE.parents[3] / "data/raw/tier1_fulltext"
PAST = "H026/backtest/past/"
EL = "e28ab43983a57df921a039961fe7ebe43f58064b"
EPI = "b0bd00d8a4880f8e339c6ef23167835cc97aedbb"
PSNP = {"PSNP.csv": "H026/neg/EL_PSNP.csv", "PSNP.ipynb": "H026/neg/EL_PSNP.ipynb",
        "m6a_data.txt": "H026/neg/EL_m6a_data.txt"}
REF = {"known.modifications.txt": "H023/known.txt", "Yeast_sk1.fa": "H024/epiref.fa"}


def require(ok, key):
    if not ok:
        raise ValueError(key)


def rows(path, sep=","):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def sources():
    extra = rows(HERE / "sources.csv")
    require(len(extra) == len({r["file"] for r in extra}) == 12, "archival sources")
    combined = extra[:]
    for file in ("data/sources.csv", "../H023-known-sites/data/sources.csv",
                 "../H024-later-evidence/data/sources.csv", "../H025-old-labels/data/sources.csv",
                 "legacy/provenance/sources.csv"):
        combined += rows(H026 / file)
    manifest = {r["file"]: r["sha256"] for r in combined}
    wanted = set(PSNP.values()) | set(REF.values()) | {r["file"] for r in extra} | {
        "H023/Schwartz.xml", "H026/historical/geo.soft.gz", "H026/neg/PMC4773366.1.xml",
        "H026/neg/EL_PMC6082921.1.xml", "H026/neg/EL_psnp_early.csv", "H026/neg/EL_psnp_history.json",
        "H025/maz.pdf", "H024/annotation.xml", "H026/legacy/sourcing/224835.soft.gz",
        "H026/legacy/sourcing/224835_filelist.txt"}
    require(all(re.fullmatch("[a-f0-9]{64}", manifest[k]) for k in wanted), "SHA-256")
    require(all(r["url"].startswith("https://") for r in extra), "URLs")
    require(manifest[PSNP["PSNP.csv"]] == manifest["H026/neg/EL_psnp_early.csv"], "PSNP versions")
    return {k: manifest[k] for k in wanted}


def check_archive(manifest, repo, day, labels, expected, directory, targets):
    def read(label):
        return json.loads((RAW / (PAST + label + ".json")).read_bytes())

    visit, snap, rev, tree, files = map(read, labels)
    require(visit["origin"] == "https://github.com/" + repo and visit["status"] == "full"
            and visit["date"][:10] == day and visit["snapshot"] == snap["id"], "archive visit")
    branch = snap["branches"]["HEAD"]["target"]
    require(snap["branches"][branch]["target"] == rev["id"] == expected, "revision")
    entry, = [r for r in tree if r["name"] == directory and r["type"] == "dir"]
    require(rev["directory"] == entry["dir_id"], "tree")
    for name, relative in targets.items():
        f, = [r for r in files if r["name"] == name and r["type"] == "file"]
        require(entry["target"] == f["dir_id"] and f["checksums"]["sha256"] == manifest[relative]
                and f["length"] == (RAW / relative).stat().st_size, name)


def check_dates():
    import pymupdf

    for path, date in (("H023/Schwartz.xml", (2013, 11, 21)),
                       ("H026/neg/PMC4773366.1.xml", (2015, 9, 30)),
                       ("H026/neg/EL_PMC6082921.1.xml", (2018, 7, 9)),
                       ("H024/annotation.xml", (2023, 7, 25))):
        doc = ET.parse(RAW / path)
        online, = [e for e in doc.findall("front/article-meta/pub-date")
                   if e.get("pub-type") == "epub" or e.get("date-type") == "publication"]
        require(tuple(int(online.findtext(k)) for k in ("year", "month", "day")) == date, path)
    text = " ".join("".join(doc.getroot().itertext()).split())
    require("51 bases window" in text and "average of 5 reads per base" in text, "eLife method")
    with gzip.open(RAW / "H026/historical/geo.soft.gz", "rt", encoding="utf8") as stream:
        require("!Series_status = Public on Nov 22 2013" in stream.read(), "GSE51583")
    history = json.loads((RAW / "H026/neg/EL_psnp_history.json").read_bytes())
    require(history[-1]["commit"]["committer"]["date"][:10] == "2017-11-28", "PSNP history")
    late = json.loads((RAW / (PAST + "epirev.json")).read_bytes())
    require(late["id"] == "2ca4b058409f8452d314e6760a04e61d66086ac4"
            and late["date"][:10] == "2026-03-02", "modern reference link")
    with pymupdf.open(RAW / "H025/maz.pdf") as paper:
        for page, phrase in ((19, "Published: June 27, 2019"), (27, "41 nt"),
                             (31, "SCARLET analysis of four sites")):
            require(phrase in " ".join(paper[page-1].get_text().split()), page)
    ucl = (RAW / "H026/legacy/sourcing/ucl.html").read_text("utf8")
    require('name="eprints.date" content="2023-12-28"' in ucl
            and 'name="eprints.datestamp" content="2024-01-12 09:14:43"' in ucl, "UCL")


def check_panel(names):
    folder = RAW / "H026/legacy/sourcing"
    with gzip.open(folder / "224835.soft.gz", "rt", encoding="utf8") as stream:
        series, *blocks = stream.read().split("^SAMPLE = ")
    require("!Series_status = Public on Jun 15 2023" in series and
            "!Series_last_update_date = Oct 09 2023" in series and len(blocks) == 76, "GSE224835")
    batches = Counter()
    panel = set()
    for block in blocks:
        name, *lines = block.splitlines()
        title, = [s.split(" = ")[1] for s in lines if s.startswith("!Sample_title = ")]
        batch = "_".join(title.split("_")[:2])
        batches[batch] += 1
        if name in names:
            require(batch == "600_AMlib6" and "!Sample_status = Public on Jun 15 2023" in lines
                    and "!Sample_last_update_date = Jun 15 2023" in lines, name)
            panel.add(name)
    require(panel == names and batches == {"600_AMlib6": 48, "515_AMlib3": 28}, "batches")
    index = rows(folder / "224835_filelist.txt", "\t")
    selected = {r["Name"].split("_")[0] for r in index if r["Type"] == "RDS" and
                r["Time"].startswith("02/07/2023 ") and "_600_AMlib6_" in r["Name"]}
    require(names <= selected and index[0]["Time"].startswith("06/16/2023 "), "GEO files")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="read-only, also the default")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    manifest = sources()
    names = {r[k] for r in rows(H026 / "legacy/samples/pairs.csv") for k in ("input", "ip")}
    require(len(names) == 32, "panel")
    print(f"{len(manifest)} source references, {len(names)} samples, identical PSNP checksums")
    if args.verify_local:
        for path, checksum in manifest.items():
            require(sha256((RAW / path).read_bytes()).hexdigest() == checksum, path)
        check_archive(manifest, "chr2117216003/M6APred-EL", "2021-09-10",
                      ("elstart", "snapshot", "rev", "tree", "experiments"),
                      EL, "code_used_for_experiments", PSNP)
        check_archive(manifest, "novoalab/EpiNano", "2022-08-12",
                      ("epiold", "epioldsnapshot", "epioldrev", "epioldtree", "epirefs"),
                      EPI, "Reference_sequences", REF)
        check_dates()
        check_panel(names)
        print("Two Software Heritage snapshots, five exact file matches, publication and GEO dates checked")


if __name__ == "__main__":
    main()
