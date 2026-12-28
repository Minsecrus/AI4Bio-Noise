"""Explicitly post hoc checks. No network, structures or model runs required."""
from collections import defaultdict
from fractions import Fraction


def robustness(records, states, pairs, validation, sensitivity, classify, choose_pair, group_records):
    lookup = {(r["protein"], r["pdb"]): r for r in records}
    groups = group_records(records)
    details = defaultdict(list)
    for r in states:
        details[r["protein"]].append(r)
    quality = defaultdict(list)
    for row in validation:
        quality[row["protein"], row["group"]].append(row)
    outcomes, focal = [], []
    article_sets = {}
    for p in pairs:
        acc = p["protein"]
        common = next(s for s in details[acc] if s["group"] == "common")
        alternatives = [s for s in details[acc] if s["group"] == "minor" and s["later"]]
        row = dict(protein=acc, gene=p["gene"], choices=len(alternatives))
        indicators = [s["conflict"] for s in alternatives]
        row.update(common=p["common_conflict"], least_frequent=p["minor_conflict"],
                   minimum=min(indicators), maximum=max(indicators),
                   equal=sum(indicators)/len(indicators),
                   papers=sum(s["conflict"]*s["later"] for s in alternatives)/sum(s["later"] for s in alternatives))
        minor = next(s for s in alternatives if s["state"] == p["minor"])
        common_papers, minor_papers = [{lookup[acc, pdb]["paper"] for pdb in s["later_pdb"].split()}
                                      for s in (common, minor)]
        row["shared_later"] = len(common_papers & minor_papers)
        article_sets[acc] = {r["paper"] for r in groups[acc]}
        row["local_pass"] = 1
        for side in ("common", "minor"):
            cells = quality[acc, side]
            if (len(cells) != 4 or {int(x["position"]) for x in cells} != {17, 24, 81, 82}
                    or any(r["pdb"] != p[side + "_best_pdb"] for r in cells)):
                raise ValueError("Wrong representative in local check " + acc)
            zs = [float(x["max_rsrz"]) for x in cells if x["max_rsrz"] != ""]
            cc = [float(x["min_rscc"]) for x in cells if x["min_rscc"] != ""]
            outliers = sum(z > 2 for z in zs)
            if len(zs) != 4 or outliers:
                row["local_pass"] = 0
            focal.append(dict(protein=acc, gene=p["gene"], group=side, pdb=p[side+"_best_pdb"],
                              conflict=p[side+"_conflict"], n_rsrz=len(zs), above_two=outliers,
                              max_rsrz=max(zs, default=""), min_rscc=min(cc, default="")))
        outcomes.append(row)

    # Collapse the transitive closure of shared primary papers. Keep conflicts within a group visible.
    components = []
    for acc, papers in article_sets.items():
        merge = {acc}
        for part in components.copy():
            if any(article_sets[k] & papers for k in part):
                merge.update(part)
                components.remove(part)
        components.append(merge)
    grouped = []
    for members in components:
        selected = [p for p in pairs if p["protein"] in members]
        total = sum(r["direction"] for r in selected)
        grouped.append(dict(proteins=" ".join(sorted(members)), genes=" ".join(p["gene"] for p in selected),
                            net=total, direction=(total > 0)-(total < 0)))
    extra = []
    for key, select in (("local_rsrz", lambda r: r["local_pass"]),
                        ("no_shared_later", lambda r: not r["shared_later"])):
        ids = {r["protein"] for r in outcomes if select(r)}
        extra.append(sensitivity([p for p in pairs if p["protein"] in ids], key))

    fractional = []
    for acc, group in sorted(groups.items()):
        # Recompute the eligible set as well as the minority choice.
        by_paper = defaultdict(set)
        for record in group:
            if record["released"] < "2022-01-01":
                by_paper[record["paper"]].add(record["state"])
        if len(by_paper) < 3:
            continue
        weights = defaultdict(Fraction)
        for codes in by_paper.values():
            for code in codes:
                weights[code] += Fraction(1, len(codes))
        winners = [s for s, weight in weights.items() if weight == max(weights.values())]
        if len(winners) != 1:
            continue
        # The main function may have excluded a protein for a tie on full votes.
        details_weighted = classify(group, "main", top_override=winners[0])[0]
        for item in details_weighted:
            item["old"] = weights[item["state"]]
        pair = choose_pair(details_weighted, "fractional")
        if pair:
            fractional.append(pair)
    extra.append(sensitivity(fractional, "fractional"))
    # Require a second classification in the history, keeping the original later-paper exclusion.
    agreed = []
    for _, group in sorted(groups.items()):
        old = {r["paper"] for r in group if r["released"] < "2022-01-01"}
        subset = [r for r in group if (r["paper"] not in old or (
            r["released"] < "2022-01-01" and r["other"] and
            {item.split("=")[1] for item in r["other"].split()} == {r["state"]}))]
        rows, _ = classify(subset, "main")
        pair = choose_pair(rows, "agreement")
        if pair:
            agreed.append(pair)
    extra.append(sensitivity(agreed, "agreement"))
    changes = []
    for method in ("least_frequent", "minimum", "maximum", "equal", "papers"):
        common = sum(r["common"] for r in outcomes) / len(outcomes)
        alt = sum(r[method] for r in outcomes) / len(outcomes)
        changes.append(dict(method=method, pairs=len(outcomes), common=common,
                            minor=round(alt, 8), gap=round(alt-common, 8)))
    return dict(alternatives=outcomes, choices=changes, density=focal, groups=grouped,
                additional=extra, fractional=fractional, agreement=agreed)
