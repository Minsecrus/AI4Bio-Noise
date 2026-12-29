"""Cross-check Fig. 2D sample records, independent of any plotted values."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[3] / "data/raw/tier1_fulltext"
GROUPS = {"FW10388": "Npl3", "FW10389": "Pab1", "FW10386": "Slz1", "FW5737": "untagged"}
SOFT = "H026/legacy/224836.soft.gz"
FILES = "H026/legacy/filelist.txt"
PAPER = "H024/annotation.xml"
STRAINS = "H026/legacy/figure/elife-87860-supp3-v1.xlsx"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, delimiter=","):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def check_paper():
    xml = ET.parse(ROOT / PAPER)
    for fig, order in [("fig2", "PAB1-AID, NPL3-AID, SLZ1-AID"),
                       ("fig2s1", "NPL3-AID, PAB1-AID, SLZ1-AID, alleles")]:
        caption = xml.find(f'.//fig[@id="{fig}"]/caption')
        text = " ".join("".join(caption.itertext()).split())
        require(order + " (FW10388, FW10389, FW10386)" in text, fig)
        if fig == "fig2":
            require("(FW5737)" in text and "n = 2 biological repeats" in text, fig)

    sys.path.insert(0, str(BASE.parents[2] / "H024-later-evidence"))
    from evidence import sheet
    sys.path.pop(0)
    rows = list(sheet(ROOT / STRAINS, 1, "Strains"))
    for i, line, tags in [(37, "FW10386", ["Slz1", "Slz1"]), (39, "FW10388", ["Pab1", "Pab1"]),
                          (41, "FW10389", ["Npl3", "Pab1"]), (43, "FW5737", [])]:
        a, b = rows[i - 1:i + 1]
        require(a["A"] == line and "A" not in b, line)
        require(a["B"].startswith("MATa,") and b["B"].startswith("MATalpha,"), line)
        require(re.findall(r"(\w+)-MiniAID", a["B"] + " " + b["B"]) == tags, line)


def check_geo(pairs):
    index = [r["Name"] for r in read(ROOT / FILES, "\t") if r["Type"] == "RDS"]
    with gzip.open(ROOT / SOFT, "rt", encoding="utf8") as f:
        samples = f.read().split("^SAMPLE = ")[1:]
    require(len(samples) == 215, "series size")
    linked, selected = [], {}
    for sample in samples:
        gsm, *lines = sample.splitlines()
        files = [s.rsplit("/", 1)[1] for s in lines if s.startswith("!Sample_supplementary_file")
                 and s.endswith(".rds.gz")]
        linked.extend(files)
        chars = dict(s.split(" = ", 1)[1].split(": ", 1) for s in lines
                     if s.startswith("!Sample_characteristics_ch1 = ") and ": " in s)
        line = chars.get("cell line")
        if line not in GROUPS:
            continue
        title, = [s.split(" = ", 1)[1] for s in lines if s.startswith("!Sample_title = ")]
        require(len(files) == 1 and files[0].startswith(f"{gsm}_{title}_"), gsm)
        require(title not in selected and chars["treatment"] == "SPO" and chars["time"] == "4h", gsm)
        group = GROUPS[line]
        tags = [] if group == "untagged" else [group, group]
        require(re.findall(r"(\w+)-MiniAID", chars["genotype"]) == tags, gsm)
        selected[title] = gsm, chars
    require(len(set(index)) == len(index) == 76 and Counter(linked) == Counter(index), FILES)
    require(len(selected) == 32, "panel size")
    for row in pairs:
        name = row["group"] + ("" if row["group"] == "untagged" else "_v5_miniAID")
        condition = {"Auxin": "+CuSO4+Auxinrep", "DMSO": "+DMSO_ctrl_rep"}[row["condition"]]
        suffix = f'{name}_pCUP_OsTIR_{condition}{row["replicate"]}'
        inp, a = selected[f"600_AMlib6_Input_{suffix}"]
        ip, b = selected[f"600_AMlib6_IP_{suffix}"]
        require(a == b and (inp, ip, a["cell line"]) == (row["input"], row["ip"], row["cell_line"]), inp)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="read-only, also the default")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    pairs = read(BASE / "pairs.csv")
    expected = [(line, group, cond, rep) for line, group in GROUPS.items()
                for cond in ("Auxin", "DMSO") for rep in ("1", "2")]
    require([(r["cell_line"], r["group"], r["condition"], r["replicate"]) for r in pairs]
            == expected, "grouping")
    for role, start in [("input", 7033932), ("ip", 7033956)]:
        require([r[role] for r in pairs] == [f"GSM{i}" for i in range(start, start + 16)], role)
    counts = Counter(r["input"] for r in read(BASE.parent / "coverage.csv"))
    require(all(counts[r["input"]] == 1 for r in pairs), "coverage inputs")
    sources = read(BASE.parent / "sources.csv") + read(BASE / "sources.csv")
    hashes = {r["file"]: r["sha256"] for r in sources}
    for name in (SOFT, FILES, PAPER, STRAINS):
        require(re.fullmatch("[0-9a-f]{64}", hashes[name]), name)
        if args.verify_local:
            require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == hashes[name], name)
    print("16 distinct inputs and 16 IPs, 4 groups x 2 conditions x 2 replicates")
    if args.verify_local:
        check_geo(pairs)
        check_paper()
        print("Matched GEO titles, file index, characteristics. Confirmed conflicting strain labels.")


if __name__ == "__main__":
    main()
