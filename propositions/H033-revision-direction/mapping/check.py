"""Rebuild H033's S1 numbering ledger from public archives. No network except --fetch."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import html
import io
from pathlib import Path
import re
import runpy
import urllib.request
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RAW = ROOT / "data/raw/tier1_fulltext"
H27 = runpy.run_path(str(ROOT / "propositions/H027-rare-states/sources.py"))
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11533997.1/"
CODE = "https://www.conkit.org/en/latest/_modules/conkit/"
SOURCES = {
    "m-11-00938-sup1.pdf": (PMC + "m-11-00938-sup1.pdf", "5e180908a2863e1633c72bbf2391cb3104bb2e2f987a5892910e25feba54c747"),
    "m-11-00938-fig9.jpg": (PMC + "m-11-00938-fig9.jpg", "86fbad27343e4473b35381e55fcea014ef93f52ac3f84cf86b776dc93a8f5459"),
    "m-11-00938-efd1.jpg": (PMC + "m-11-00938-efd1.jpg", "5bd89c83ebc6215305d85a1815372c0c0800bec82f05ac2f8e47f0a949e6a145"),
    "modelvalidation.html": (CODE + "plot/modelvalidation.html", "4ef6ea79d572d6aef228c4b1c48d2a7779f43a12e06b32dc086424eca4d49190"),
    "tools.html": (CODE + "plot/tools.html", "0ca18f61028e3567f15162f5f880cf3afa0ca8297f07991efffd951ef212ccfc"),
    "conkit_validate.html": (CODE + "command_line/conkit_validate.html", "05befcc3fef0d31f9bbe235793c797e5b0c60733cf741c4f0e02e860f9248680"),
    "renumbering_tools.html": (CODE + "misc/renumbering_tools.html", "63dcbe253497380fcf2bbdf489c418f1f07b1993871208026d6558f9659d55ac"),
}


def verify(path, expected, url=None, fetch=False):
    if not path.exists():
        path = RAW / "H033/mapping" / path.name
    if not path.exists() and fetch and url:
        with urllib.request.urlopen(url, timeout=60) as f:
            content = f.read()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"Changed source {url}")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(path)
    return path


def check_key(fetch):
    pages = {}
    for name, (url, digest) in SOURCES.items():
        file = verify(RAW / "H033/mapping" / name, digest, url, fetch)
        if name.endswith(".html"):
            pages[name] = html.unescape(re.sub("<[^>]*>", "", file.read_text(encoding="utf8")))
    if not all("ConKit v0.14.1" in text for text in pages.values()):
        raise ValueError("Different documentation version")
    for name, anchor in [
        ("tools", "i-correspondence[i]"), ("tools", "alignment_dict[int(residue_pair[1])] = int(residue_pair[0])"),
        ("modelvalidation", "contact_map_a, 'mapalign', prediction_cmap"),
        ("modelvalidation", "contact_map_b, 'mapalign', model_cmap"),
        ("conkit_validate", "validation.alignment[resnum] - 1"),
        ("renumbering_tools", "new_seq_id = fasta_pos + 1"),
    ]:
        if anchor not in pages[name+".html"]:
            raise ValueError(anchor)
    with (ROOT / "propositions/H027-rare-states/data/sources.csv").open(encoding="utf8") as src:
        registered = list(csv.DictReader(src))
    for row in registered:
        if row["file"] in (H27["S1"], "PMC11533997.1.xml"):
            file = verify(RAW / "H027" / row["file"], row["sha256"], row["url"], fetch)
            if file.suffix == ".xlsx":
                sheet = file
            if file.suffix == ".xml":
                doc = ET.parse(file)
                for key, text in [("sec2.1","BLOSUM62"), ("sec2.3","three residues or fewer"),
                                  ("sec2.5","buffer"), ("fig9","153–180"), ("fig2","average shift")]:
                    if text not in "".join(doc.find(f".//*[@id='{key}']").itertext()):
                        raise ValueError(key)
    return sheet


def numbering(path, chain):
    """Read the one-line rows of this archive's polymer numbering table and cross-check ATOM CA."""
    columns, atom, scheme, ca = [], [], {}, {}
    with gzip.open(path, "rt", encoding="utf8") as rows:
        for line in rows:
            if line.startswith("_pdbx_poly_seq_scheme."):
                columns.append(line.split(".")[1].strip())
            elif line.startswith("_atom_site."):
                atom.append(line.split(".")[1].strip())
            elif columns and line.startswith("#"):
                columns.clear()
            elif columns:
                values = line.split()
                if len(values) != len(columns):
                    raise ValueError(f"Unexpected scheme row in {path}")
                r = dict(zip(columns, values))
                if r["pdb_strand_id"] != chain:
                    continue
                pos = int(r["seq_id"])
                if pos in scheme or r["pdb_ins_code"] != ".":
                    raise ValueError("Ambiguous mapping")
                scheme[pos] = (r["asym_id"], int(r["pdb_seq_num"]), r["mon_id"])
            elif atom and line.startswith("ATOM "):
                values = line.split()
                if chain not in values or "CA" not in values:
                    continue
                r = dict(zip(atom, values))
                if r["auth_asym_id"] == chain and r["label_atom_id"] == "CA":
                    ca[int(r["label_seq_id"])] = (r["label_asym_id"], int(r["auth_seq_id"]), r["auth_comp_id"])
    if not ca or any(scheme[k] != v for k,v in ca.items()) or sorted(scheme) != list(range(1,len(scheme)+1)):
        raise ValueError(f"Scheme/atom discrepancy {path}")
    return scheme, ca


def span(begin, end):
    return f"{begin}-{end}"


def rebuild(fetch):
    sheet = check_key(fetch)
    ledger = []
    with (ROOT / "docs/audit/pdb_regions.csv").open(encoding="utf8") as f:
        regions = {r["pdb"]+":"+r["auth_chain"]: r for r in csv.DictReader(f) if r["source"] == "S1"}
    starts = Counter()
    for n, row in H27["first_sheet"](sheet, "BFHIJ"):
        key = row["B"][:4].upper()+row["B"][4:]
        start, end = (int(x) for x in row["H"].split("-"))
        if start == 1:
            starts["positive" if float(row["J"]) > 0 else "negative" if float(row["J"]) < 0 else "zero"] += 1
        if key not in regions:
            continue
        r = regions[key]
        pairs = []
        for side in ("before","after"):
            name = r["archive_"+side]
            code = r["pdb"].lower()
            url = f"https://files-versioned.wwpdb.org/pdb_versioned/data/entries/{code[1:3]}/pdb_0000{code}/{name}"
            path = verify(RAW/"pdb_revision_pilot"/name, r["sha256_"+side], url, fetch)
            pairs.append(numbering(path,r["auth_chain"]))
        if pairs[0] != pairs[1]:
            raise ValueError(f"Numbering changed for {key}")
        scheme, ca = pairs[0]
        offset, = {v[1]-k for k,v in scheme.items()}
        label, = {v[0] for v in scheme.values()}
        shift = int(row["J"])
        if end-start+1 != int(row["I"]) or abs(shift) != 1:
            raise ValueError("Review S1")
        if any(x not in ca for x in range(start,end+1)):
            raise ValueError("Incomplete core")
        if key == "6GZ3:BJ":
            markers = {156:"HIS",159:"PHE",165:"TYR"}
            if any(ca[n-offset][2]!=aa or ca[n][2]==aa for n,aa in markers.items()):
                raise ValueError("Figure 9b marker")
        pad = 2*abs(shift)+3
        def buffered(off):
            return span(max(1+offset,start+off-pad), min(len(scheme)+offset,end+off+pad))
        ledger.append(dict(pdb=r["pdb"],auth_chain=r["auth_chain"],label_chain=label,s1_row=n,cluster=row["F"],
                           shift=shift,old_to_new_if_x_minus_y=-shift,entity_length=len(scheme),paired_ca=len(ca),
                           auth_minus_label=offset,s1=span(start,end),auth_if_label=span(start+offset,end+offset),
                           auth_if_author=span(start,end),pad=pad,buffer_if_label=buffered(offset),
                           buffer_if_author=buffered(0)))
    if starts != Counter(positive=9,negative=109) or len(ledger) != len(regions):
        raise ValueError("Unexpected S1 rows")
    return sorted(ledger,key=lambda r:r["pdb"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--fetch",action="store_true")
    args = parser.parse_args()
    rows = rebuild(args.fetch)
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path = HERE/"mapping.csv"
    if args.check:
        if path.read_text(encoding="utf8") != buf.getvalue():
            raise ValueError(path)
    else:
        path.write_text(buf.getvalue(),encoding="utf8",newline="")
    print("Verified five S1 alerts, numbering in ten versions, figure labels and code anchors.")


if __name__ == "__main__":
    main()
