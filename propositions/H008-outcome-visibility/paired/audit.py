"""Check four primary outcomes in two public registry-to-publication pairs."""
import argparse
import csv
from datetime import date
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import urlopen
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H008/paired"
ATLAS, NDI = "NCT03449446", "NCT04999839"
PAPERS = {ATLAS: ("33169409", "10.1002/hep.31622"), NDI: ("39167366", "10.1001/jamadermatol.2024.2701")}
with (HERE / "manual.csv").open(encoding="utf-8") as stream:
    WILEY = {row["variable"]: row["values"] for row in csv.DictReader(stream)}


def require(test, label):
    if not test:
        raise ValueError(label)


def read_json(name):
    return json.loads((RAW / (name + ".json")).read_bytes())


def clean(text):
    return " ".join(text.split())


def contains(text, *parts):
    for part in parts:
        require(part in clean(text), part)


def verify_files(fetch):
    with (HERE / "sources.csv").open(encoding="utf-8") as stream:
        sources = list(csv.DictReader(stream))
    require(len({s["file"] for s in sources}) == 11, "source list")
    for s in sources:
        path = RAW / s["file"]
        if fetch and not path.exists():
            RAW.mkdir(parents=True, exist_ok=True)
            with urlopen(s["url"], timeout=60) as response:
                path.write_bytes(response.read())
        data = path.read_bytes()
        # Live metadata can change. Check the substantive fields below even on a fresh snapshot.
        if hashlib.sha256(data).hexdigest() != s["sha256"] or len(data) != int(s["size"]):
            require(fetch and path.suffix == ".json", f"source changed: {path.name}")
            print(f"Different metadata snapshot, checking fields only: {path.name}")


def verify_plans():
    import pymupdf

    def pdf(file, pages):
        with pymupdf.open(RAW / file) as doc:
            for number, parts in pages.items():
                contains(doc[number - 1].get_text(), *parts)

    pdf("gilead.pdf", {1: ["July 25, 2018"], 50: [ATLAS, "48-Week", "≥1-stage fibrosis improvement with no NASH worsening"]})
    pdf("Prot_000.pdf", {1: [ATLAS, "25 April 2019"], 14: ["safety and anti-fibrotic effects", "without worsening of NASH at Week 48"]})
    pdf("SAP_001.pdf", {10: ["SEL monotherapy", "unblinded and discontinued"], 15: ["exploratory in nature", "5% significance level without multiplicity adjustment"]})
    order = "30-mg NDI-034858, 15-mg NDI-034858, 5-mg NDI-034858, and 2-mg NDI-034858, in order"
    pdf("Prot_002.pdf", {8: ["21-May-2021 Initial version", "04-Feb-2022"], 28: [order, "two-sided", "level of 0.05", "PASI-75 at Week 12", "Cochran-Mantel-Haenszel", "mITT"]})
    pdf("SAP_003.pdf", {23: [order, "subsequent comparisons will be considered to be nominal"], 29: ["PASI-75 at Week 12", "mITT", "prior treatment with biologics"]})


def published(nct):
    pmid, doi = PAPERS[nct]
    paper = read_json(pmid)["resultList"]["result"][0]
    require((paper["pmid"], paper["doi"]) == (pmid, doi), pmid)
    abstract = clean(paper["abstractText"])
    if nct == ATLAS:
        meta = read_json("atlas_CR")["message"]
        require(meta["DOI"] == doi and meta["created"]["date-time"][:10] == "2020-11-10", doi)
        require(paper["firstIndexDate"] == "2020-11-11" and meta["published-print"]["date-parts"] == [[2021, 2]], "ATLAS dates")
        contains(abstract, "392 patients", "≥1-stage improvement in fibrosis without worsening of NASH",
                 "baseline and 48 weeks", "11% of placebo-treated", "ML NASH CRN fibrosis score (P = 0.040)", "Pruritus")
        pairs = re.findall(r"([a-z/]+) \((\d+)%; P = ([\d.]+)\)", abstract)
        names = ["firsocostat", "cilofexor", "firsocostat/selonsertib", "cilofexor/selonsertib", "cilofexor/firsocostat"]
        require(len(pairs) == 5 and {name for name, _, _ in pairs} == set(names), "ATLAS comparisons")
        by_name = {name: (pct, pv) for name, pct, pv in pairs}
        require(WILEY["first_published"] == "2020-11-10" and WILEY["randomized_and_treated"] == "392", "manual Wiley fields")
        return WILEY["first_published"], ["not_listed", *[by_name[name][0] for name in names], "11"], [by_name[name][1] for name in names], [], []

    tree = ET.parse(RAW / "ndi.xml")
    require(tree.findtext(".//article-id[@pub-id-type='doi']") == doi, doi)
    day = tree.find(".//pub-date[@pub-type='epub']").attrib["iso-8601-date"][:10]
    table = tree.find(".//table-wrap[@id='doi240030t2']")
    rows = [[clean("".join(c.itertext())) for c in tr] for tr in table.findall(".//tr")]
    require(rows[2][0].startswith("PASI 75 (primary end point)") and rows[3][:2] == ["P value vs placebo", "NA"], "NDI Table 2")
    contains(" ".join(tree.find(".//body").itertext()), "doses of 5 mg and higher")
    cells = rows[2][1:]
    counts = [cell.split()[0] for cell in cells]
    pct = [cell.split()[1].strip("()") for cell in cells]
    rates = [f"{n} ({r}%)" for n, r in zip(counts, pct)]
    contains(abstract, nct, "287 patients randomized, 259", "PASI 75) at week 12", "5 mg or more",
             f"PASI 75 was achieved for {rates[1]}, {rates[2]}, {rates[3]}, and {rates[4]}",
             f"{counts[0]} patients ({pct[0]}%) receiving placebo", "2, 5, 15, and 30 mg, respectively")
    require(not re.search(r"\bP\s*[=<>≤≥]", abstract, re.I), "Check for P values in NDI abstract")
    return day, pct, [], counts, rows[3][2:]


def extract(nct):
    study = read_json(nct)
    protocol = study["protocolSection"]
    pmid, doi = PAPERS[nct]
    refs = protocol["referencesModule"]["references"]
    require(any(r.get("pmid") == pmid and doi in r["citation"] for r in refs), f"paper link {nct}")
    require(protocol["identificationModule"]["nctId"] == nct, nct)
    status = protocol["statusModule"]
    posted = date.fromisoformat(status["resultsFirstPostDateStruct"]["date"])
    deadline = posted.replace(year=posted.year + 2)
    pub, abs_pct, abs_p, counts, ndi_p = published(nct)
    require(pub <= deadline.isoformat() <= "2026-12-29", f"window {nct}")
    measures = study["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    primary = [m for m in measures if m["type"] == "PRIMARY"]
    keys = ["TEAEs", "Laboratory Abnormalities", "Without Worsening of NASH"] if nct == ATLAS else ["PASI-75"]
    require(len(primary) == len(keys), nct)
    for key, m in zip(keys, primary):
        require(key in m["title"], key)
        groups = {g["id"]: g["title"] for g in m["groups"]}
        placebo = next(i for i, name in groups.items() if name == "Placebo")
        ns = {x["groupId"]: x["value"] for x in m["denoms"][0]["counts"]}
        values = m["classes"][0]["categories"][0]["measurements"]
        pct = {x["groupId"]: x["value"] for x in values}
        compared, other = {}, []
        for a in m.get("analyses", []):
            ids = a["groupIds"]
            pv = a["pValue"].lstrip("=")
            if placebo in ids:
                arm, = [j for j in ids if j != placebo]
                compared[arm] = pv
            else:
                other.append(" vs ".join(groups[j] for j in ids) + " " + pv)
        # ATLAS full text was read manually on Wiley. Verify transcribed data against
        # the registry and the indexed abstract, without claiming machine extraction.
        body_n, body_pct, body_p = "", "", ""
        if key == "TEAEs":
            nevents = list(map(int, WILEY["ae_count"].split("|")))
            rounded = list(map(int, WILEY["ae_pct"].split("|")))
            for i, gid in enumerate(groups):
                rate = 100 * nevents[i] / int(ns[gid])
                require(round(rate, 1) == float(pct[gid]) and abs(rate - rounded[i]) <= .5, "ATLAS Table 4")
            body_n = "|".join(map(str, nevents))
            body_pct = "|".join(map(str, rounded))
        elif key == "Laboratory Abnormalities":
            body_n = body_pct = WILEY["lab_coverage"]
        elif nct == ATLAS:
            body_n = "not_listed_in_paragraph"
            body_pct = WILEY["percentage"]
            body_p = WILEY["p_vs_placebo"]
            require(body_pct.split("|") == abs_pct and body_p.split("|") == abs_p, "ATLAS Histological Parameters")
        else:
            body_n, body_pct, body_p = "|".join(counts), "|".join(abs_pct), "|".join(ndi_p)
        efficacy = m is primary[-1]
        if efficacy:
            fractions = [float(pct[k]) for k in groups]
            ps = [compared[k] for k in groups if k in compared]
            if nct == ATLAS:
                require(len(other) == 4 and all(float(a) > .05 and f"{float(a):.2f}" == b for a,b in zip(ps, abs_p)) and len(ps) == 5, "ATLAS P")
                # Use reported percentages directly. Rounding already-rounded percentages can change an integer.
                require(all(abs(a - float(b)) <= .5 for a,b in zip(fractions[1:], abs_pct[1:])), "ATLAS percentages")
            else:
                require(ps == ["0.052"] + ["<0.001"] * 3 and ndi_p == [".05"] + ["<.001"] * 3, "NDI P")
                for i, gid in enumerate(groups):
                    rate = 100 * int(counts[i]) / int(ns[gid])
                    require(round(rate, 1) == fractions[i] and str(round(rate)) == abs_pct[i], "NDI responses")
        yield dict(nct=nct, pmid=pmid, posted=posted, deadline=deadline, publication=pub,
                   endpoint=key, window=m["timeFrame"], arms="|".join(groups.values()),
                   denominators="|".join(ns[k] for k in groups), registry_pct="|".join(pct[k] for k in groups),
                   vs_placebo_arms="|".join(groups[k] for k in groups if k in compared),
                   registry_p_vs_placebo="|".join(compared[k] for k in groups if k in compared),
                   registry_other_p="|".join(other),
                   body_source="Wiley_manual" if nct == ATLAS else "PMC_XML",
                   body_n=body_n, body_pct=body_pct, body_p_vs_placebo=body_p or "na",
                   abstract_n="|".join(counts) or "not_listed", abstract_pct="|".join(abs_pct) if efficacy else "not_listed",
                   abstract_p_vs_placebo="|".join(abs_p) if efficacy and abs_p else "not_listed" if compared else "na")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing files. Allow refreshed JSON metadata.")
    parser.add_argument("--check", "--verify-local", action="store_true", help="Compare output with committed table.")
    args = parser.parse_args()
    verify_files(args.fetch)
    verify_plans()
    rows = [row for nct in PAPERS for row in extract(nct)]
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    target = HERE / "outcomes.csv"
    if args.check:
        require(target.read_text(encoding="utf-8") == output.getvalue(), "outcomes.csv differs")
    else:
        target.write_text(output.getvalue(), encoding="utf-8", newline="")
    print("2 studies, 4 registry primary outcomes, 2 abstracts, 1 PMC XML and 1 manual Wiley reading")


if __name__ == "__main__":
    main()
