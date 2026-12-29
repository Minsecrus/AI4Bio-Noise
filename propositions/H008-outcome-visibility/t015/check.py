"""H008: audit the selection from T015 Table S2 and the US result windows."""
import argparse
import csv
from collections import Counter
from datetime import date
import hashlib
import io
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw"
CACHE = RAW / "tier1_fulltext/H008/t015"
AS_OF = date(2026, 12, 29)
EU = {"NCT04737304": ("2020-003143-28", "2023-11-01"), "NCT04732429": ("2023-000785-33", "2024-02-10")}


def read(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(name, rows, check):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if check:
        if (HERE / name).read_text(encoding="utf-8") != stream.getvalue():
            raise ValueError(name)
    else:
        (HERE / name).write_text(stream.getvalue(), encoding="utf-8", newline="")


def window(first):
    if not first:
        return "", "no_US_results"
    d = date.fromisoformat(first)
    try:
        end = d.replace(year=d.year+2)
    except ValueError:
        end = d.replace(year=d.year+2, day=28)
    return end.isoformat(), "complete" if end <= AS_OF else "short"


def verify(links):
    import pymupdf
    from lxml import html
    article = RAW / "elsevier_fulltext/10.1016_j.drudis.2024.104009.xml"
    for r in read("sources.csv"):
        path = article if r["file"] == "article.xml" else CACHE / r["file"]
        data = path.read_bytes()
        if len(data) != int(r["bytes"]) or hashlib.sha256(data).hexdigest() != r["sha256"]:
            raise ValueError(path)
    text = {e.get("id"): " ".join("".join(e.itertext()).split()) for e in ET.parse(article).iter() if e.get("id")}
    assert "75 molecules" in text["p0065"] and "24 AI-discovered" in text["p0070"]
    assert "ten AI-discovered" in text["p0075"] and "four were successful" in text["p0075"]
    direct = {r["nct"] for r in links if r["how"] == "direct"}
    with pymupdf.open(CACHE / "mmc1.pdf") as pdf:
        assert len(pdf) == 13
        assert set(re.findall(r"NCT\d{8}", "\n".join(p.get_text() for p in pdf))) == direct
        selected = []
        for sheet, count in [(5,26), (6,30), (7,19)]:
            words = pdf[sheet-1].get_text("words")
            names = [(w[1], w[4]) for w in words if 87 < w[0] < 89 and w[4] not in {"therapy","Asset"}]
            assert len(names) == count
            for y, key in names:
                for w in words:
                    match = re.match(r"^(Successful|Unsuccessful|Terminated)\d*$", w[4])
                    if 597 < w[0] < 600 and abs(w[1]-y) < 1 and match:
                        selected.append((sheet, key, match[1]))
        assert len(selected) == 10 and set(selected) == {
            (int(r["page"]), r["asset"].split()[0], r["s2_decision"]) for r in links if r["s2_phase"] == "II"}
        assert "H7N9" in pdf[4].get_text() and "H7N9" in pdf[6].get_text()
        assert "NEU-723" in pdf[5].get_text()
    def page(name):
        return " ".join(html.fromstring((CACHE / name).read_bytes()).text_content().split())
    assert "NCT04737304" in page("ben_eu.html") and "First version publication date 01 Nov 2023" in page("ben_eu.html")
    assert "local tolerability End point type Primary" in page("ben_eu.html")
    assert "NCT04732429" in page("hst_details.html") and "HST20-CL01" in page("hst_details.html")
    assert "First version publication date 10 Feb 2024" in page("hst_eu.html")
    for f in ("eu_NCT04823052.html", "eu_HLX002-0201.html"):
        assert "Query did not match any clinical trials" in page(f)
    assert "Phase 2b study (NCT04999839)" in page("tak.html")
    assert "December 16, 2019" in page("atlas.html") and "48-week, Phase 2 ATLAS" in page("atlas.html")
    with pymupdf.open(CACHE / "hst_report.pdf") as pdf:
        s = " ".join(pdf[0].get_text().split())
        for marker in ("HST20-CL01", "unaudited", "prior to", "26 subjects", "18 subjects", "20 subjects", "(Part B)"):
            assert marker in s, marker
    with pymupdf.open(CACHE / "bt11.pdf") as pdf:
        s = pdf[1].get_text()
        for marker in ("P2216", "30.4%", "3.7%", "P2215", "25.0%", "9.1%"):
            assert marker in s, marker
    for r in links:
        if r["query"]:
            data = json.loads((CACHE / ("query"+r["query"]+".json")).read_bytes())
            assert len(data["studies"]) == data["totalCount"] and "nextPageToken" not in data
            assert any(s["protocolSection"]["identificationModule"]["nctId"] == r["nct"] for s in data["studies"])


def extract(link):
    nct = link["nct"]
    raw = json.loads((CACHE / (nct+".json")).read_bytes())
    study = raw["protocolSection"]
    idm, status, design = (study[k] for k in ("identificationModule","statusModule","designModule"))
    assert idm["nctId"] == nct
    posted = status.get("resultsFirstPostDateStruct", {}).get("date","")
    assert bool(posted) == raw["hasResults"] == ("resultsSection" in raw)
    eu, eu_date = EU.get(nct, ("",""))
    if nct in ("NCT03861143","NCT03870334"):
        outcome, = [r for r in raw["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"] if r["type"] == "PRIMARY"]
        counts = [t["value"] for t in outcome["denoms"][0]["counts"]]
        values = [t["value"] for u in outcome["classes"] for v in u["categories"] for t in v["measurements"]]
        if nct == "NCT03861143":
            assert counts == ["66"]*3 and values == ["30.3","31.8","22.7"] and outcome["populationDescription"] == "ITT"
        else:
            assert counts == ["12","11"] and values == ["3","1"] and "CDAI" in outcome["description"]
    return dict(nct=nct, protocol=idm["orgStudyIdInfo"]["id"], acronym=idm.get("acronym",""),
                phase=" ".join(design["phases"]), conditions=" | ".join(study["conditionsModule"]["conditions"]),
                status=status["overallStatus"], enrolled=design["enrollmentInfo"]["count"],
                start=status["startDateStruct"]["date"], primary_completion=status["primaryCompletionDateStruct"]["date"],
                first_post=status["studyFirstPostDateStruct"]["date"], last_update=status["lastUpdatePostDateStruct"]["date"],
                results_first_post=posted, eu=eu, eu_results_first=eu_date)


def analyze(links, records):
    by_nct = {r["nct"]: r for r in records}
    assert len(records) == len(by_nct) == len(links) and set(by_nct) == {r["nct"] for r in links}
    assert len({r["nct"] for r in links}) == len(links)
    assets = {}
    flow = []
    for link in links:
        nct = link["nct"]
        row = by_nct[nct]
        if link["s2_phase"] == "II":
            entry = assets.setdefault(link["asset"], link["s2_decision"])
            assert entry == link["s2_decision"]
        close, flag = window(row["results_first_post"])
        flow.append(dict(asset=link["asset"], scope=link["s2_phase"], nct=nct, linkage=link["how"],
                         first_us=row["results_first_post"], end_24m=close, window=flag,
                         first_eu_if_checked=row["eu_results_first"], enrolled=row["enrolled"]))
    assert Counter(assets.values()) == {"Successful":4, "Unsuccessful":3, "Terminated":3}
    counts = Counter(r["window"] for r in flow if r["scope"] == "II")
    assert counts == {"complete":6, "short":2, "no_US_results":3}
    print("Table S2", len(assets), "Phase II projects,", sum(counts.values()), "candidate NCTs", dict(counts))
    return flow


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--verify-local", action="store_true")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    links = read("links.csv")
    if args.verify_local:
        verify(links)
        save("registry.csv", [extract(r) for r in links], args.check)
    save("windows.csv", analyze(links, read("registry.csv")), args.check)


if __name__ == "__main__":
    main()
