"""Audit primary outcome definitions, denominators and publication dates. No network calls."""
import argparse
import csv
from datetime import date
from hashlib import sha256
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H008/omilancor"
UC, CD = "NCT03861143", "NCT03870334"


def read(name):
    with (HERE/name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows, verify):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if verify:
        if out.getvalue() != (HERE/name).read_text(encoding="utf-8"):
            raise ValueError(name)
    else:
        (HERE/name).write_text(out.getvalue(), encoding="utf-8", newline="")


def consistent(n, percent):
    # Half-open rounding bin, no floating point comparisons at boundaries.
    q = int(percent.replace(".", ""))
    return [i for i in range(n+1) if (2*q-1)*n <= 2000*i < (2*q+1)*n]


def registry():
    for key in (UC, CD):
        d = load(key+".json")
        prot = d["protocolSection"]
        study = prot["identificationModule"]
        status = prot["statusModule"]
        first = date.fromisoformat(status["resultsFirstPostDateStruct"]["date"])
        [p] = prot["outcomesModule"]["primaryOutcomes"]
        [o] = [m for m in d["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if m["type"] == "PRIMARY"]
        assert study["nctId"] == key and p["timeFrame"] == o["timeFrame"] and p["measure"] == o["title"]
        assert p["description"] == o["description"] and "12" in o["timeFrame"] and not o.get("analyses")
        assert o["unitOfMeasure"] == ("percentage of participants" if key == UC else "Participants")
        n = {r["groupId"]: r["value"] for r in o["denoms"][0]["counts"]}
        y = {r["groupId"]: r["value"] for r in o["classes"][0]["categories"][0]["measurements"]}
        assert set(n) == set(y) == {g["id"] for g in o["groups"]}
        for g in o["groups"]:
            i = g["id"]
            yield dict(nct=key, protocol=study["orgStudyIdInfo"]["id"], status=status["overallStatus"],
                       first_post=status["studyFirstPostDateStruct"]["date"], first_result=first,
                       cutoff=first.replace(year=first.year+2), endpoint=o["title"], time=o["timeFrame"],
                       population=o.get("populationDescription","unspecified"), arm=g["title"],
                       n=n[i], value=y[i], unit="percent" if key == UC else "count")


def load(name):
    return json.loads((RAW/name).read_bytes())


def eu():
    from lxml import html
    for trial, ids, nct, protocol in [("uc", "BG HR HU PL", UC, "BT-11-201"), ("cd", "AT BG HR SK", CD, "BT-11-202")]:
        for country in ids.split():
            name = trial+country+".html"
            tree = html.fromstring((RAW/name).read_bytes())
            text = [" ".join(row.text_content().split()) for row in tree.xpath("//tr")]
            [primary] = [t.lower() for t in text if t.startswith("E.5.1Primary")]
            assert any(t.startswith("A.4.1") and protocol in t for t in text)
            [auth] = [t[-10:] for t in text if t.startswith("N.Date of Competent Authority Decision")]
            assert "week 12" in primary
            if "total mayo" in primary and "all subscores" in primary:
                kind = "total_mayo"
            elif "3-component modified mayo" in primary:
                kind = "modified_mayo"
            elif "cdai < 150" in primary and "frequency and severity of aes" in primary:
                kind = "CDAI_and_AEs"
            else:
                raise ValueError(primary)
            yield dict(nct=nct, protocol=protocol, country=country, authority_decision=auth,
                       field="E.5.1", classification=kind, file=name)


def verify_sources():
    import pymupdf
    for rec in read("sources.csv"):
        raw = (RAW/rec["filename"]).read_bytes()
        assert len(raw) == int(rec["bytes"]) and sha256(raw).hexdigest() == rec["sha256"], rec["filename"]
    for name, page, fragments in [
        ("UC-Protocol.pdf", 3, ["primary endpoint definition", "changed to the 3-component"]),
        ("UC-Protocol.pdf", 4, ["intent-to-treat (ITT)", "all randomized subjects who had at least 1 dose"]),
        ("UC-Protocol.pdf", 65, ["high dose versus placebo", "Cochran-Mantel-Haenszel"]),
        ("UC-SAP.pdf", 20, ["who received at least 1 dose of study drug will be included in the mITT"]),
        (UC+".pdf", 6, ["high dose versus placebo", "Week 12"]),
        (CD+".pdf", 5, ["first coprimary", "success in this trial is not intimately linked"]),
        ("uc-poster.pdf", 1, ["RB > 0", "30.4%", "3.7%", "Pooled Omilancor (N = 42)"]),
        ("cd-poster.pdf", 1, ["CDAI < 150", "PRO-2", "25.0%", "41.7%"]),
        ("slides.pdf", 21, ["440 mg omilancor", "Population excludes patients"]) ]:
        with pymupdf.open(RAW/name) as doc:
            t = " ".join(doc[page-1].get_text().split())
            for f in fragments:
                if f not in t:
                    raise ValueError((name, page, f))
    news = (RAW/"nimml.html").read_text(encoding="utf8")
    assert all(s in news for s in ["P2215", "P2216", "15.9", "32.6", "PRO-2"])
    works = load("oxford.json")["message"]
    assert len(works["items"]) == works["total-results"] == 12
    for doi in ("10.1093/ibd/izac015.180","10.1053/j.gastro.2021.12.280"):
        assert any(x["DOI"] == doi and "WITHDRAWN" in x["title"][0] for x in works["items"])
    for fn in ["articles.json", "nct.json", "pub.json"]:
        q = load(fn)
        assert q["hitCount"] == len(q["resultList"]["result"])


def calculate():
    figures = read("figures.csv")
    entries = []
    for r in read("registry.csv")+figures:
        n = int(r["n"])
        ratio = r.get("percent") or (r["value"] if r["unit"]=="percent" else f'{100*int(r["value"])/n:.1f}')
        [k] = consistent(n, ratio)
        if r.get("printed_count"):
            assert k == int(r["printed_count"])
        entries.append(dict(nct=r["nct"], source=r.get("source","registry"), arm=r["arm"], endpoint=r["endpoint"],
                            n=n, rate=ratio, compatible_count=k, status="reported" if r.get("printed_count")
                            or r.get("unit")=="count" else "inferred_if_raw"))
    assert consistent(42,"30.4") == []
    assert consistent(23,"30.4") == [7]
    cd = [x["compatible_count"] for x in entries if x["nct"]==CD]
    assert cd == [3,1,3,1,5,1]
    return entries


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    if args.verify_local:
        verify_sources()
        save("registry.csv", list(registry()), args.check)
        save("countries.csv", list(eu()), args.check)
    save("counts.csv", calculate(), args.check)
    print("Omilancor counts checked", "with original sources" if args.verify_local else "offline")
