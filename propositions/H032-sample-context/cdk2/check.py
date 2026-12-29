"""Audit CDK2 publication, sample and diffraction metadata. No network by default."""
import argparse
import csv
from collections import Counter
import datetime
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H032/cdk2"
PARTNERS = {"P30274": "A2", "P20248": "A2", "P24864": "E1", "7UXI": "FP19711"}
CUTOFF = "2021-12-31"


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows, check):
    s = io.StringIO(newline="")
    w = csv.DictWriter(s, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    file = HERE / name
    if check:
        if file.read_text(encoding="utf8") != s.getvalue():
            raise ValueError(f"Unexpected table {name}")
    else:
        file.write_text(s.getvalue(), encoding="utf8", newline="")


def sources(manifest, fetch):
    for item in manifest:
        f = RAW / item["file"]
        if fetch and not f.exists():
            f.parent.mkdir(parents=True, exist_ok=True)
            with urlopen(Request(item["url"], headers={"User-Agent": "AI4Bio-Noise/1.0"}), timeout=90) as r:
                buf = r.read()
            if hashlib.sha256(buf).hexdigest() != item["sha256"]:
                raise ValueError(f"Remote version changed for {f.name}")
            f.write_bytes(buf)
        data = f.read_bytes()
        if len(data) != int(item["bytes"]) or hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise ValueError(f"Changed source {f.name}")
    pmids = {r["id"]: r["doi"].lower() for r in
             json.loads((RAW / "pmc.json").read_bytes())["resultList"]["result"]}
    assert "p97/VCP" in json.loads((RAW / "8UVO.json").read_bytes())["struct"]["title"]
    return pmids


def solution(verify, check):
    """Normalize the authors' reported two-state A-loop ratios. No KLIFS mapping."""
    groups = ["Cdk2", "pCdk2", "Cdk2:cyclinA", "pCdk2:cyclinA"]
    if verify:
        root = ElementTree.parse(RAW / "7990704.xml").getroot()
        text = " ".join("".join(root.itertext()).split())
        assert "10.1038/s41589-020-00725-y" in text
        section = text.split("values measured in the DEER experiments (", 1)[1].split("see Figure 1d", 1)[0]
        ratios = {group: float(k) for k, group in re.findall(r"Keq=([.\d]+) for (p?Cdk2(?::cyclinA)?)", section)}
    else:
        ratios = {r["sample"]: float(r["out_over_in"]) for r in read(HERE / "solution.csv")}
    assert set(groups) == set(ratios)
    save("solution.csv", [dict(sample=k, out_over_in=ratios[k],
                               out_fraction=f"{ratios[k] / (1 + ratios[k]):.6f}") for k in groups], check)


def table(text, key):
    """Read only plain-token, aligned mmCIF categories in these pinned sources."""
    prefix = "_" + key + "."
    lines = text[text.index(prefix):].split("#", 1)[0].strip().splitlines()
    fields = [line.strip().split() for line in lines if line.startswith(prefix)]
    if len(fields[0]) == 2:
        assert all(len(f) == 2 for f in fields)
        return [{k[len(prefix):]: val for k, val in fields}]
    names = [k[len(prefix):] for k, in fields]
    return [dict(zip(names, line.split(), strict=True)) for line in lines[len(fields):] if line.strip()]


def coordinate(pdb, doi):
    with gzip.open(RAW / (pdb + ".cif.gz"), "rt", encoding="utf8") as f:
        txt = f.read()
    assert txt.startswith("data_" + pdb)
    assert doi in txt.lower()
    if pdb == "8UV0":
        edges = [float(re.search(r"(?m)^_cell.length_" + c + r" +(\S+)", txt)[1]) for c in "abc"]
        assert [round(x, 2) for x in edges] == [53.66, 72.01, 71.91]
    if pdb == "7S7A":
        assert "EF3019" in txt and "EF3109" in txt
    ds = re.findall(r"(?m)^_diffrn_detector.pdbx_collection_date +(\S+)", txt)
    date = ds[0] if len(ds) == 1 and ds[0] not in {"?", "."} else ""
    if date:
        datetime.date.fromisoformat(date)
    refs = table(txt, "struct_ref_seq")
    ref, = [r for r in refs if r["pdbx_db_accession"] == "P24941" and r["pdbx_strand_id"] == "A"]
    assert int(ref["db_align_beg"]) <= 160 <= int(ref["db_align_end"])
    assert int(ref["db_align_end"]) - int(ref["db_align_beg"]) == int(ref["seq_align_end"]) - int(ref["seq_align_beg"])
    pos = 160 - int(ref["db_align_beg"]) + int(ref["seq_align_beg"])
    scheme = table(txt, "pdbx_poly_seq_scheme")
    residue, = [r for r in scheme if r["pdb_strand_id"] == "A" and int(r["seq_id"]) == pos]
    assert residue["mon_id"] in {"THR", "TPO"}
    assert residue["auth_mon_id"] in {"?", residue["mon_id"]}
    partners = {r["pdbx_db_accession"] for r in refs} - {"P24941"}
    assert len(partners) <= 1
    other = next(iter(partners), "")
    return dict(collected=date, partner_reference=other, archive_partner=PARTNERS[other] if other else "none",
                pdb_number=residue["pdb_seq_num"], declared_160=residue["mon_id"],
                modeled_160=residue["auth_mon_id"])


def diffraction(pdb):
    with gzip.open(RAW / (pdb + "-sf.cif.gz"), "rb") as f:
        txt = f.read()
    assert pdb.lower().encode() in txt[:100].lower()
    counts = {"refln": 0, "diffrn_refln": 0}
    images = set()
    for block in txt.split(b"loop_"):
        fields, _, data = block.strip().partition(b"\n")
        for name in counts:
            if not fields.startswith(b"_" + name.encode() + b"."):
                continue
            h = [fields.strip()]
            while data.startswith(b"_"):
                key, _, data = data.partition(b"\n")
                h.append(key.strip())
            values = data.split(b"#", 1)[0].strip()
            assert values and all(b"index_" + x in b" ".join(h) for x in (b"h", b"k", b"l"))
            counts[name] += values.count(b"\n") + 1
            if b"_diffrn_refln.pdbx_image_id" in h:
                assert h[-1] == b"_diffrn_refln.pdbx_image_id"
                images.update(line.rsplit(None, 1)[-1] for line in values.splitlines())
    assert counts["refln"] > 0
    return dict(merged_rows=counts["refln"], unmerged_rows=counts["diffrn_refln"],
                image_ids=len(images - {b".", b"?"}))


def run(args):
    manifest = read(HERE / "sources.csv")
    verify = args.verify_local or args.fetch
    if verify:
        pmids = sources(manifest, args.fetch)
    names = {item["file"] for item in manifest}
    assert len(names) == len(manifest)
    by_id = {}
    for e in read(HERE / "evidence.csv"):
        assert set(e["sources"].split()) <= names
        for p in e["pdb_ids"].split():
            assert p not in by_id
            by_id[p] = e
    base = [r for r in read(HERE.parents[1] / "H028-conditions/results/predictions.csv") if r["protein"] == "P24941"]
    chains = {r["pdb"]: r["chain"] for r in read(HERE.parents[1] / "H027-rare-states/data/records.csv")
              if r["protein"] == "P24941"}
    context = {r["pdb"]: r for r in read(HERE.parent / "data/context.csv") if r["protein"] == "P24941"}
    assert set(by_id) == {r["pdb"] for r in base} and len(by_id) == len(base)
    if not verify:
        raw = {r["pdb"]: r for r in read(HERE / "records.csv")}
    records = []
    for r in base:
        p = r["pdb"]
        assert chains[p] == "A" and {p + ext for ext in (".cif.gz", "-sf.cif.gz")} <= names
        e = by_id[p]
        if verify:
            assert pmids[e["pmid"]] == r["paper"]
            archive = {**coordinate(p, r["paper"]), **diffraction(p)}
        else:
            archive = {k: raw[p][k] for k in ("collected", "partner_reference", "archive_partner",
                       "pdb_number", "declared_160", "modeled_160", "merged_rows", "unmerged_rows", "image_ids")}
        method = e["method_partner"]
        ref = archive["partner_reference"]
        assert context[p]["partners"] == ("unmapped-polypeptide(L)" if p == "7UXI" else (ref or "none"))
        assert context[p]["phosphorylation"] == ("TPO" if archive["declared_160"] == "TPO" else "none")
        assert bool(method) == (e["evidence"] == "methods")
        match = ""
        if method:
            expected = "none" if method in {"monomer", "not_listed"} else method
            match = int(expected == archive["archive_partner"])
        records.append(dict(pdb=p, doi=r["paper"], pmid=e["pmid"], released=r["released"], state=r["state"],
                            evidence=e["evidence"], method_partner=method, method_phosphorylation=e["method_phosphorylation"],
                            agreement=match, **archive))
    save("records.csv", records, args.check)
    groups = {"all": records,
              "methods": [r for r in records if r["method_partner"]],
              "methods_explicit": [r for r in records if r["method_partner"] not in {"", "not_listed"}],
              "other": [r for r in records if not r["method_partner"]],
              "later_collection": [r for r in records if r["collected"] > CUTOFF]}
    summary = []
    for name, rows in groups.items():
        n = Counter(r["archive_partner"] for r in rows)
        m = Counter(r["modeled_160"] for r in rows)
        summary.append(dict(group=name, entries=len(rows), papers=len({r["doi"] for r in rows}),
                            cidi=sum(r["state"] == "cidi" for r in rows), codi=sum(r["state"] == "codi" for r in rows),
                            no_partner=n["none"], A2=n["A2"], E1=n["E1"], FP19711=n["FP19711"],
                            agreement=sum(r["agreement"] == 1 for r in rows),
                            disagreement=sum(r["agreement"] == 0 for r in rows),
                            TPO=m["TPO"], THR=m["THR"], unmodeled=m["?"],
                            early=sum("" < r["collected"] <= CUTOFF for r in rows),
                            late=sum(r["collected"] > CUTOFF for r in rows),
                            undated=sum(not r["collected"] for r in rows),
                            unmerged=sum(int(r["unmerged_rows"]) > 0 for r in rows)))
    save("summary.csv", summary, args.check)
    solution(verify, args.check)
    print(f"CDK2 {len(records)} entries, {len(by_id)} matched. Source verification: {verify}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    parser.add_argument("--fetch", action="store_true")
    options = parser.parse_args()
    if not (options.check or options.verify_local or options.fetch):
        parser.error("Specify --check or --verify-local")
    run(options)
