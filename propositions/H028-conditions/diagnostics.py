"""Post hoc diagnostics. Never used for training or selecting the main proteins."""
import hashlib
import json
from collections import Counter, defaultdict
from itertools import combinations
from statistics import mean


def win(a, b, model):
    # For a swap, prediction norms and observed one-hot norms cancel.
    x, y = model+"_"+a["state"], model+"_"+b["state"]
    diff = (a[x] - a[y]) - (b[x] - b[y])
    return .5 if abs(diff) <= 1e-12 else int(diff > 0)


def cross_paper(predictions, grouped):
    for acc, entries in grouped(predictions, "protein").items():
        pairs = defaultdict(list)
        for a, b in combinations(entries, 2):
            if a["paper"] == b["paper"] or a["state"] == b["state"]:
                continue
            pairs[tuple(sorted([a["paper"], b["paper"]]))].append((a, b))
        if not pairs:
            continue
        row = dict(protein=acc, gene=entries[0]["gene"], papers=len({t for pair in pairs for t in pair}),
                   paper_pairs=len(pairs), entry_pairs=sum(map(len, pairs.values())))
        for model in ("A", "B", "L", "C"):
            by_pair = [[win(a, b, model) for a, b in items] for items in pairs.values()]
            row[model] = mean(mean(block) for block in by_pair)
            row[model+"_tie"] = mean(block.count(.5)/len(block) for block in by_pair)
        yield row


def changes(rows):
    for a, b in (("A", "B"), ("B", "C"), ("A", "C")):
        count = Counter((r[a+"_top"] == r["state"], r[b+"_top"] == r["state"]) for r in rows)
        yield dict(step=a+b, entries=len(rows), correct_both=count[True, True],
                   improved=count[False, True], worsened=count[True, False], wrong_both=count[False, False])


def diagnostic(tables, grouped):
    predictions, proteins = tables["predictions"], tables["proteins"]
    by_protein = grouped(predictions, "protein")
    largest = max(grouped(proteins, "cluster").values(), key=lambda g: sum(r["entries"] for r in g))
    omit = {r["protein"] for r in largest}
    weights = []
    for remove in (False, True):
        for outer in ("protein", "size"):
            for inner in ("paper", "entry"):
                scores = []
                for item in proteins:
                    if remove and item["protein"] in omit:
                        continue
                    rs = by_protein[item["protein"]]
                    n = 1 if outer == "protein" else item["entries"]
                    papers = grouped(rs, "paper").values()
                    def loss(m):
                        if inner == "entry":
                            return mean(r[m+"_loss"] for r in rs)
                        return mean(mean(r[m+"_loss"] for r in p) for p in papers)
                    scores.extend([(loss("A")-loss("B"), loss("B")-loss("C"))] * n)
                weights.append(dict(exclude_cluster=largest[0]["cluster"] if remove else "", outer=outer,
                                    inner=inner, proteins=len(proteins)-(len(omit) if remove else 0),
                                    AB=mean(t[0] for t in scores), BC=mean(t[1] for t in scores)))
    pairs = list(cross_paper(predictions, grouped))
    checks = []
    for remove in (False, True):
        subset = [r for r in proteins if not remove or r["protein"] not in omit]
        chosen = [r for r in pairs if not remove or r["protein"] not in omit]
        for m in ("A", "B", "L", "C"):
            checks.append(dict(exclude_cluster=largest[0]["cluster"] if remove else "", model=m,
                               proteins=len(subset), within=mean(r[m+"_within"] for r in subset),
                               paired_proteins=len(chosen), paper_pairs=sum(r["paper_pairs"] for r in chosen),
                               entry_pairs=sum(r["entry_pairs"] for r in chosen),
                               pairing=mean(r[m] for r in chosen), tie=mean(r[m+"_tie"] for r in chosen)))
    return dict(cross_paper=pairs, transitions=list(changes(predictions)), weights=weights, subgroup=checks)


def check_ligands(src):
    """Audit the two MET annotations without mixing them into features."""
    parent = src["RECORDS"].parent
    wanted = {int(r["klifs"]): r["pdb"] for r in src["read"](src["RECORDS"]) if r["pdb"] in {"7Y4U", "9IVB"}}
    rows = []
    for m in src["read"](parent / "sources.csv"):
        if not (m["file"].startswith("klifs_") and m["file"].endswith(".json")):
            continue
        body = (src["RAW"].parent / "H027" / m["file"]).read_bytes()
        if hashlib.sha256(body).hexdigest() != m["sha256"]:
            raise ValueError(m["file"])
        for r in json.loads(body):
            key = int(r["structure_ID"])
            if key in wanted:
                if r["pdb"].upper() != wanted[key]:
                    raise ValueError(key)
                rows.append(dict(pdb=wanted[key], klifs=str(key), ligand=r["ligand"], file=m["file"]))
    if sorted(rows, key=lambda r: r["pdb"]) != src["read"](src["DATA"] / "met_audit.csv"):
        raise ValueError("MET audit mismatch")
