"""Public protocol records and bibliographic queries. Only --fetch accesses network."""
import argparse
from pathlib import Path
import csv
import hashlib
import io
import json
import urllib.parse
import urllib.request
import time
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H008/registry"
NCTS = ["NCT03194217", "NCT04823052", "NCT04732429", "NCT05633745", "NCT04251910"]
EP = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
SEARCH = {"ess":'("bavisant" OR "BEN-2001" OR "JNJ-31001074") AND Parkinson*',
          "pec":'("BXCL501" OR "BXCL-501" OR "sublingual dexmedetomidine") AND dementia',
          "pmid":'EXT_ID:36280451 AND SRC:MED'}


def urls():
    yield "meeting.xml", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11712915/fullTextXML"
    for n in NCTS:
        yield n + ".json", "https://clinicaltrials.gov/api/v2/studies/" + n
        if n in ("NCT03194217","NCT04251910"):
            for name in ["Prot_000.pdf","SAP_001.pdf"]:
                yield n+"_"+name, "https://cdn.clinicaltrials.gov/large-docs/"+n[-2:]+"/"+n+"/"+name
    for s, query in {**SEARCH, **{n:n for n in NCTS}}.items():
        yield "ep_"+s+".json", EP+urllib.parse.urlencode(dict(query=query, format="json", pageSize=250, resultType="core"))


def obtain(name, url, fetch):
    path = RAW / name
    if fetch and not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        for trial in range(3):
            try:
                with urllib.request.urlopen(url, timeout=45) as res:
                    b = res.read()
                if name.endswith(".pdf"):
                    if not b.startswith(b"%PDF"):
                        raise ValueError(name)
                elif name.endswith(".xml"):
                    ET.fromstring(b)
                else:
                    json.loads(b)
                path.write_bytes(b)
                print(name, len(b), flush=True)
                break
            except (ValueError, OSError):
                if trial == 2:
                    raise
                time.sleep(2**trial)
    return path.read_bytes()


def build(fetch=False):
    rows = []
    for name, url in urls():
        b = obtain(name,url,fetch)
        hits = ""
        if name.startswith("ep_"):
            hits = json.loads(b)["hitCount"]
        rows.append(dict(file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),hits=hits,url=url))
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


def extract():
    """Keep arms aligned by identifiers. The zero denominator has no PEC measurement."""
    rows = []
    for nct in ("NCT03194217", "NCT04251910"):
        j = json.loads((RAW / (nct + ".json")).read_bytes())
        measures = j["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        primary = [m for m in measures if m["type"] == "PRIMARY"]
        expected = ["ESS"] if nct == NCTS[0] else ["PEC", "Adverse Events"]
        for key, m in zip(expected, primary, strict=True):
            if key not in m["title"]:
                raise ValueError(m["title"])
            denom = {c["groupId"]:c["value"] for c in m["denoms"][0]["counts"]}
            obs = {c["groupId"]:c["value"] for c in m["classes"][0]["categories"][0]["measurements"]}
            tests = {a["groupIds"][0]:a for a in m.get("analyses", [])}
            for g in m["groups"]:
                i = g["id"]
                a = tests.get(i, {})
                if (int(denom[i]) > 0) != (i in obs):
                    raise ValueError((nct, i))
                rows.append(dict(nct=nct, endpoint=key, time=m["timeFrame"], group=i,
                                 arm=g["title"], n=denom[i], value=obs.get(i, ""),
                                 comparison_ids="|".join(a.get("groupIds", [])), p=a.get("pValue","")))
    xml = ET.parse(RAW / "meeting.xml")
    abstract = "".join(xml.find(".//abstract").itertext())
    if xml.getroot().get("article-type") != "abstract" or not all(
        s in abstract for s in ("100 patients", "0.0011", "56.3%", "34.8%", "60.0%")
    ):
        raise ValueError("meeting identification")
    stream = io.StringIO(newline="")
    w = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    for name, result in [("sources.csv",build(args.fetch)),("results.csv",extract())]:
        file = HERE / name
        if args.check:
            if file.read_text(encoding="utf8") != result:
                raise ValueError(file)
        else:
            file.write_text(result, encoding="utf8", newline="")
