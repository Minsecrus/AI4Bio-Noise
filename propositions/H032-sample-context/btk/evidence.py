"""BTK source extraction. The default run of analyze.py only reads compact tables."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RAW = ROOT / "data/raw/tier1_fulltext/H032/btk"
GRAPH = "https://data.rcsb.org/graphql"
QUERIES = {
    "sg18.json": "query ($ids: [String!]!) {entries(entry_ids:$ids) {rcsb_id symmetry{Int_Tables_number space_group_name_H_M} cell{length_a length_b length_c angle_alpha angle_beta angle_gamma}}}",
    "authors.json": "query ($ids: [String!]!) {entries(entry_ids:$ids) {rcsb_id audit_author {name} rcsb_primary_citation {pdbx_database_id_DOI rcsb_authors}}}",
}
PAPERS = {"PMC11103405.1": ("Fig. 4.", "8GC7", "8GC8", "L528W"),
          "PMC13821163.1": ("Figure 5.", "9ZQV", "9YT9", "A428D")}
DOWNLOAD = "https://files.rcsb.org/download/"
FOUR = {"8GC7", "8GC8", "9YT9", "9ZQV"}
EXTRA = {"3K54", "6J6M", "6W06"}
ALT = "P 2 21 21"
STD = "P 21 21 2"


def read_source(name, url, manifest, fetch, ids=()):
    path = RAW / name
    if fetch and not path.exists():
        data = json.dumps({"query": QUERIES[name], "variables": {"ids": ids}}).encode() if ids else None
        req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"} if ids else {})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(req, timeout=55) as stream:
                    body = stream.read()
                if name.endswith(".gz"):
                    gzip.decompress(body)
                elif name.endswith(".json"):
                    payload = json.loads(body)
                    if payload.get("errors"):
                        raise ValueError(name)
                else:
                    ET.fromstring(body)
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(body)
                break
            except (ValueError, OSError):
                if attempt == 2:
                    raise
                time.sleep(2**attempt)
    body = path.read_bytes()
    if manifest is not None:
        manifest.append(dict(file=name, sha256=hashlib.sha256(body).hexdigest(), bytes=len(body),
                             url=url, entry_ids=" ".join(ids)))
    return gzip.decompress(body) if name.endswith(".gz") else body


def cyclic(x):
    return x[1:] + x[:1]


def axis_row(row, setting):
    if setting.get(row["pdb"]) != ALT:
        return row
    lat = row["lattice"]
    if lat[0] != "18":
        raise ValueError(row["pdb"])
    return row | dict(lattice=lat[:1] + cyclic(lat[1:4]) + cyclic(lat[4:7]))


def geometry(text, is_cif):
    atoms = {}
    for line in text.splitlines():
        if not line.startswith("ATOM "):
            continue
        if is_cif:
            # Current three mmCIF files have identical, unquoted atom_site columns.
            t = line.split()
            chain, atom, res, name = t[18], t[19], t[16], t[17]
            xyz = t[10:13]
        else:
            chain, atom, res, name = line[21], line[12:16].strip(), line[22:26].strip(), line[17:20]
            xyz = [line[i:i+8] for i in (30, 38, 46)]
        if chain == "A" and atom == "CB" and res in ("430", "445"):
            if res in atoms or name != {"430": "LYS", "445": "GLU"}[res]:
                raise ValueError(line)
            atoms[res] = tuple(float(v) for v in xyz)
    return f"{math.dist(atoms['430'], atoms['445']):.6f}"


def operations(text, rotate):
    """Read the signed axes and half-cell translations in PDB REMARK 290."""
    ops = set()
    for line in text.splitlines():
        if not line.startswith("REMARK 290") or not re.search(r"\s[1-4]555\s", line):
            continue
        xyz = line.split()[-1].split(",")
        if any(not re.fullmatch(rf"-?{axis}(\+1/2)?", s) for axis, s in zip("XYZ", xyz, strict=True)):
            raise ValueError(line)
        # Relabel input and output together. All rotations in this setting are diagonal.
        op = tuple(re.sub("[XYZ]", "u", s) for s in xyz)
        ops.add(cyclic(op) if rotate else op)
    if len(ops) != 4:
        raise ValueError("Expected four symmetry operations")
    return "|".join(",".join(op) for op in sorted(ops))


def norm_ranks(values):
    count = Counter(values.values())
    i = 0
    ranks = {}
    for x in sorted(count):
        ranks[x] = i + (count[x] - len(values)) / 2
        i += count[x]
    norm = math.sqrt(math.fsum(ranks[x] ** 2 for x in values.values()))
    if norm == 0 or len(values) < 100:
        return None
    return {k: ranks[x] / norm for k, x in values.items()}


def reflections(text, row, setting):
    def field(key):
        return next(s.split(None, 1)[1].strip().strip("'\"") for s in lines if s.startswith(key+" "))
    lines = text.splitlines()
    symbol = field("_symmetry.space_group_name_H-M")
    if symbol != setting or max(abs(float(field("_cell.length_"+k))-v)
                               for k, v in zip("abc", row["lattice"][1:4])) > .01:
        raise ValueError(row["pdb"])
    indexes = [i for i, s in enumerate(lines) if s.startswith("_refln.")]
    cols = [lines[i].split(".")[1].strip() for i in indexes]
    if cols.count("index_h") != 1:
        raise ValueError("Expected one reflection loop")
    col = "intensity_meas" if "intensity_meas" in cols else "F_meas_au"
    x, y, z, val = [cols.index(k) for k in ("index_h", "index_k", "index_l", col)]
    data = {i: {} for i in range(3, 8)}
    duplicates = set()
    n = unique = 0
    for line in lines[max(indexes)+1:]:
        if line.startswith(("#", "data_", "loop_", "_")):
            break
        t = line.split()
        if not t:
            continue
        if len(t) != len(cols):
            raise ValueError(row["pdb"])
        n += 1
        if t[val] in ("?", "."):
            continue
        hkl = int(t[x]), int(t[y]), int(t[z])
        if min(hkl) < 0 or max(hkl) == 0:
            continue
        unique += 1
        if setting == ALT:
            hkl = cyclic(hkl)
        h, k, l = hkl
        # Exact integer comparison at shell boundaries for the 72, 105, 38 reference.
        denom = (h*105*38)**2 + (k*72*38)**2 + (l*72*105)**2
        shell = math.isqrt((72*105*38)**2 // denom)
        if shell not in data:
            continue
        if hkl in data[shell]:
            duplicates.add(hkl)
        data[shell][hkl] = float(t[val])
    shells = [{k: v for k, v in d.items() if k not in duplicates} for d in data.values()]
    vectors = [norm_ranks(s) for s in shells]
    info = dict(pdb=row["pdb"], symbol=symbol, column=col, rows=n, nonnegative_available=unique,
                duplicates_in_range=len(duplicates), **{f"n{i}": len(v) for i, v in enumerate(shells, 3)},
                eligible=int(None not in vectors))
    return info, vectors


def similarity(x, y):
    return math.fsum(math.fsum(v * b.get(k, 0) for k, v in a.items()) for a, b in zip(x, y)) / len(x)


def extract(h, old, test, fetch):
    manifest = []
    def get(name, url=None, ids=()):
        return read_source(name, url or DOWNLOAD + name, manifest, fetch, ids)
    obs = {r["pdb"]: r for r in old + test}
    subset = sorted(r["pdb"] for r in obs.values() if r["lattice"][0] == "18")
    settings = {}
    for e in json.loads(get("sg18.json", GRAPH, subset))["data"]["entries"]:
        p = e["rcsb_id"]
        symbol = e["symmetry"]["space_group_name_H_M"]
        if symbol not in (STD, ALT) or e["symmetry"]["Int_Tables_number"] != 18:
            raise ValueError(p)
        if tuple(e["cell"][k] for k in h["CELL"]) != obs[p]["lattice"][1:]:
            raise ValueError(p)
        settings[p] = symbol
    if sorted(settings) != subset:
        raise ValueError("Missing space group")
    aut = {}
    for e in json.loads(get("authors.json", GRAPH, sorted(obs)))["data"]["entries"]:
        p = e["rcsb_id"]
        primary = e["rcsb_primary_citation"]
        if primary["pdbx_database_id_DOI"].lower() != obs[p]["paper"]:
            raise ValueError(p)
        aut[p] = ({i["name"] for i in e["audit_author"]}, set(primary["rcsb_authors"]))
    authors = []
    shared = []
    for p in sorted(obs):
        for q in sorted(obs):
            if p >= q:
                continue
            counts = [len(a & b) for a, b in zip(aut[p], aut[q])]
            if any(counts):
                shared.append(dict(pdb1=p, pdb2=q, deposit=counts[0], paper=counts[1]))
        link = {}
        for rare in ("8GC8", "9YT9"):
            for i, typ in enumerate(("deposit", "paper")):
                link[f"{typ}_shared_{rare}"] = len(aut[p][i] & aut[rare][i])
        authors.append(dict(pdb=p, paper=obs[p]["paper"], depositors=len(aut[p][0]),
                            authors=len(aut[p][1]), **link))
    for article, (label, wt, mut, change) in PAPERS.items():
        name = article+".xml"
        doc = ET.fromstring(get(name, f"https://pmc-oa-opendata.s3.amazonaws.com/{article}/{name}"))
        doi = doc.findtext(".//article-id[@pub-id-type='doi']").lower()
        fig = next("".join(t.itertext()) for t in doc.iter("fig") if t.findtext("label") == label)
        if not (obs[wt]["paper"] == obs[mut]["paper"] == doi and all(k in fig for k in (wt, mut, change))):
            raise ValueError(name)
        who = next(t for t in doc.iter("contrib") if t.findtext("name/surname") == "Gajewski"
                   and t.findtext("name/given-names") == "Stefan")
        aff = who.find("xref[@ref-type='aff']").get("rid")
        if "Nurix Therapeutics" not in "".join(doc.find(f".//aff[@id='{aff}']").itertext()):
            raise ValueError(name)
    refs = {r["pdb"] for r in test} | EXTRA
    kfile = "klifs_13.json"
    meta = next(r for r in h["read"](h["src"]["RECORDS"].parent/"sources.csv") if r["file"] == kfile)
    body = (RAW.parents[1]/"H027"/kfile).read_bytes()
    if hashlib.sha256(body).hexdigest() != meta["sha256"]:
        raise ValueError(kfile)
    records = {r["pdb"]: r for r in h["read"](h["src"]["RECORDS"]) if r["protein"] == "Q06187"}
    ks = {r["structure_ID"]: r for r in json.loads(body)}
    coordinates = []
    symmetry_ops = set()
    for p in sorted(refs):
        primary = json.loads(get(p+".json", "https://data.rcsb.org/rest/v1/core/entry/"+p))
        if {i["name"] for i in primary["audit_author"]} != aut[p][0]:
            raise ValueError(p)
        if p in FOUR and aut[p][0] != {"Gajewski, S."}:
            raise ValueError(p)
        rs = [ks[int(k)] for k in records[p]["klifs"].split()]
        for r in rs:
            state = "c"+r["aC_helix"][0]+"d"+r["DFG"][0]
            if (r["pdb"].upper(), r["chain"], state) != (p, "A", obs[p]["state"]):
                raise ValueError(p)
        cif = p in {"9Y56", "9Y57", "9Y5B"}
        name = p+(".cif.gz" if cif else ".pdb.gz")
        text = get(name).decode()
        ops = ""
        if p in settings and not cif:
            ops = operations(text, settings[p] == ALT)
            symmetry_ops.add(ops)
        detail = {}
        for site in ("430", "445"):
            for field in ("rsrz", "rscc"):
                detail[field+"_"+site] = ""
        if p in FOUR:
            url = f"https://files.wwpdb.org/pub/pdb/validation_reports/{p[1:3]}/{p}/{p}_validation.xml.gz".lower()
            doc = ET.fromstring(get(p+"_validation.xml.gz", url))
            for site in ("430", "445"):
                tags = [s for s in doc.iter("ModelledSubgroup") if s.get("chain") == "A" and s.get("resnum") == site]
                if len(tags) != 1:
                    raise ValueError(p)
                for field in ("rsrz", "rscc"):
                    detail[field+"_"+site] = tags[0].attrib[field]
        coordinates.append(dict(pdb=p, klifs=records[p]["klifs"], state=obs[p]["state"],
                                ligands=" ".join(sorted({str(r["ligand"]) for r in rs})),
                                depositors=" | ".join(sorted(aut[p][0])), coord=name,
                                cb_distance=geometry(text, cif), **detail, aligned_ops=ops))
    if len(symmetry_ops) != 1:
        raise ValueError("Space-group operation mismatch")
    measures, vectors = [], {}
    for p in sorted(set(subset) | FOUR):
        text = get(p+"-sf.cif.gz").decode()
        info, vecs = reflections(text, obs[p], settings.get(p, "P 21 21 21"))
        measures.append(info)
        if info["eligible"] and p in settings:
            vectors[p] = vecs
    sim = [dict(test=t["pdb"], history=r["pdb"], similarity=f"{similarity(vectors[t['pdb']], vectors[r['pdb']]):.12f}")
           for t in test+old if t["pdb"] in vectors for r in old
           if r["pdb"] in vectors and t["paper"] != r["paper"]]
    return dict(sources=manifest, authors=authors, shared=shared, coordinates=coordinates,
                reflections=measures, similarities=sim)
