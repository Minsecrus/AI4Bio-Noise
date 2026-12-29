"""Check the chronology of archived records, not unobserved collection dates."""
import argparse
import csv
from datetime import date
import gzip
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[3] / "data/raw/tier1_fulltext"
DOI = "10.1186/s13059-024-03182-1"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path, delimiter=","):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def manifest():
    rows = table(HERE / "sources.csv")
    require(len(rows) == 17, "dates manifest")
    old = table(HERE.parents[1] / "legacy/sources.csv")
    publication = table(HERE.parents[2] / "H024-later-evidence/data/sources.csv")
    rows += [r for r in old + publication if r["file"] in
             ("H026/legacy/224836.soft.gz", "H024/hybrid.xml", "H024/hybrid3.xlsx")]
    rows += [r for r in old if r["file"] == "H024/annotation.xml"]
    sources = {Path(r["file"]).name: r for r in rows}
    require(len(rows) == len(sources) == 21, "duplicate or missing source")
    for name, r in sources.items():
        require(re.fullmatch("[0-9a-f]{64}", r["sha256"]) and r["url"].startswith("https://"), name)
    require(len({sources[k]["sha256"] for k in ("hybrid3.xlsx", "epmc3.xlsx", "figshare3.xlsx")}) == 1,
            "supplement mismatch")
    return sources


def geo(file, start, public, pmid=None):
    with gzip.open(file, "rt", encoding="utf8") as stream:
        header, *entries = stream.read().split("^SAMPLE = ")
    series = "GSE" + file.name.split(".")[0]
    require(f"!Series_geo_accession = {series}" in header.splitlines() and
            f"!Series_submission_date = {start}" in header and
            f"!Series_status = Public on {public}" in header, file)
    if pmid:
        require(f"!Series_pubmed_id = {pmid}" in header.splitlines(), "GEO publication link")
    data = {s.splitlines()[0]: s for s in entries}
    require(len(entries) == len(data), "duplicate GSM")
    return data


def check_dates(files):
    earlier = geo(files["224836.soft.gz"], "Feb 08 2023", "Jun 15 2023")
    pairs = table(HERE.parents[1] / "legacy/samples/pairs.csv")
    ids = {r[k] for r in pairs for k in ("input", "ip")}
    require(len(ids) == 32 and len(earlier) == 215, "Fig 2D")
    for gsm in ids:
        require("!Sample_submission_date = Feb 08 2023" in earlier[gsm] and
                "!Sample_status = Public on Jun 15 2023" in earlier[gsm], gsm)
    ids_before = {re.search(r"/biosample/(SAMN\d+)", earlier[g])[1] for g in ids}
    later = geo(files["232450.soft.gz"], "May 12 2023", "Jan 24 2024", pmid="38360609")
    listing = table(files["232450.files"], "\t")
    index = {r["Name"] for r in listing if r["Type"] == "RDS" and r["Time"].startswith("05/12/2023")}
    require(len(index) == len(later) == 144 and len(listing) == 145 and listing[0]["Type"] == "TAR",
            "GEO archive")
    runs = table(files["biosamples.tsv"], "\t")
    lookup = {r["sample_accession"]: r for r in runs}
    require(len(ids_before) == 32 and ids_before.isdisjoint(lookup), "earlier BioSample overlap")
    require(len(runs) == len(lookup) == len({r["run_accession"] for r in runs}) == 144,
            "ENA sample and run counts")
    titles = set()
    for gsm, item in later.items():
        require("!Sample_submission_date = May 12 2023" in item and
                "!Sample_status = Public on Jan 24 2024" in item, gsm)
        name, = [s.rsplit("/", 1)[1] for s in item.splitlines() if s.startswith("!Sample_supplementary_file")]
        require(name.startswith(gsm + "_") and name in index, gsm)
        sample, = re.findall(r"/biosample/(SAMN\d+)", item)
        run = lookup.pop(sample)
        require(gsm + ":" in run["experiment_title"] and run["collection_date"] == "missing"
                and run["first_public"] == "2024-01-26", gsm)
        titles.add(re.search(r"^!Sample_title = (.+)$", item, re.M)[1])
    expected = {f"{role}_Yeast_{group}_REP{rep}" for role in ("Input", "IP")
                for group in ("SK1", "SK1mu", "YPS138", "YPS138mu", "HYBRID", "HYBRIDmu")
                for rep in (1, 2, 3)}
    require(not lookup and len(titles) == 144 and expected <= titles, "36 entries for 18 paired replicates")


def check_publication(files):
    pub = ET.parse(files["pubmed.xml"])
    require(pub.findtext(".//PMID") == "38360609", "PubMed identifier")
    dates = {s.get("PubStatus"): date(*(int(s.findtext(k)) for k in ("Year", "Month", "Day")))
             for s in pub.findall(".//History/PubMedPubDate")}
    require((dates["received"], dates["accepted"], dates["pmc-release"]) ==
            (date(2023, 7, 20), date(2024, 2, 4), date(2024, 2, 15)), "editorial dates")
    article = ET.parse(files["hybrid.xml"])
    require(article.findtext('.//article-id[@pub-id-type="doi"]') == DOI, "article DOI")
    href = "{http://www.w3.org/1999/xlink}href"
    availability = article.find('.//notes[@notes-type="data-availability"]/p')
    series = availability.find("ext-link")
    require(series.text == series.get(href) == "GSE232450" and
            availability.findtext('xref[@rid="CR55"]') == "55", "availability statement")
    reference = article.find('.//ref[@id="CR55"]/mixed-citation/ext-link')
    require(reference.text == reference.get(href) ==
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232450", "GEO reference 55")
    earlier = ET.parse(files["annotation.xml"])
    posted = earlier.find(".//article-meta/pub-date")
    require(date(*(int(posted.findtext(k)) for k in ("year", "month", "day"))) == date(2023, 7, 25),
            "eLife publication")
    def authors(tree):
        names = tree.findall('.//article-meta//contrib[@contrib-type="author"]/name')
        return {(n.findtext("given-names"), n.findtext("surname")) for n in names}
    require(authors(earlier) & authors(article) == {("Schraga", "Schwartz")}, "author overlap")
    online = article.find('.//pub-date[@pub-type="epub"]')
    require(date(*(int(online.findtext(k)) for k in ("year", "month", "day"))) == dates["pmc-release"],
            "published and PMC")
    media = article.find('.//supplementary-material[@id="MOESM3"]/media')
    filename = media.get("{http://www.w3.org/1999/xlink}href")
    require("Table S3" in "".join(media.itertext()), "S3 legend")
    versions = json.loads(files["m5files.json"].read_bytes())
    entry = json.loads(files["fig26681182v1.json"].read_bytes())
    attachment, = entry["files"]
    require([v["version"] for v in versions] == [1] and entry["version"] == 1 and
            entry["timeline"]["firstOnline"] == "2024-08-14" and
            entry["timeline"]["publisherPublication"].startswith("2024-02-15"), "Figshare v1")
    require(attachment["name"] == filename and attachment["size"] == files["hybrid3.xlsx"].stat().st_size
            and attachment["id"] == 48522862, "Figshare attachment")
    with ZipFile(files["hybrid3.xlsx"]) as z:
        core = ET.fromstring(z.read("docProps/core.xml"))
        require(core.findtext("{*}created").startswith("2023-05-14") and
                core.findtext("{*}modified").startswith("2024-01-26"), "file metadata")
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(sheets[1].get("name") == "tableS3_m6Apeaks_Yeasts", "yeast sheet")
        rows = ET.fromstring(z.read("xl/worksheets/sheet2.xml")).findall(".//{*}row")
        pool = ["".join(v.itertext()) for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        def key(row, i):
            cells = [row.find(f'{{*}}c[@r="{col}{i}"]') for col in "BCD"]
            return tuple(pool[int(c.findtext("{*}v"))] if c.get("t") == "s"
                         else int(c.findtext("{*}v")) for c in cells)
        require(key(rows[0], 1) == ("strand", "SK1_chr", "SK1_m6A"), "S3 headers")
        keys = [key(r, i) for i, r in enumerate(rows[1:], 2)]
        require(len(keys) == len(set(keys)) == 2349 and all(all(k) for k in keys), "S3 keys")


def check_search(files):
    import pymupdf
    with pymupdf.open(files["ecfg2023.pdf"]) as doc:
        cover, agenda, abstract = [" ".join(doc[i].get_text().split()) for i in (0, 44, 138)]
        require("March 2023" in cover and "MARCH 7" in agenda and "17:30-17:45 CS4.3.1" in agenda and
                "Ran Shachar" in agenda, "ECFG16 programme")
        require("CS4.3.1 UNCOVERING THE SEQUENCE AND STRUCTURAL" in abstract and
                "Ran Shachar" in abstract and "Schraga Schwartz" in abstract and
                not re.search("2,?349|GSE232450|Table S3", abstract, re.I), "ECFG16 abstract")
    with ZipFile(files["review.docx"]) as z:
        review = "".join(ET.fromstring(z.read("word/document.xml")).itertext())
        require("Review History" in review and not re.search("2,?349|GSE232450|Table S3|bioRxiv", review, re.I),
                "review text")
    def read(name):
        return json.loads(files[name+".json"].read_bytes())

    zen, = read("zenversions")["hits"]["hits"]
    require(zen["created"].startswith("2024-01-28") and len(zen["files"]) == 100 and
            not any(v["key"].lower().endswith(".xlsx") for v in zen["files"]), "Zenodo listing")
    require(read("bprep")["messages"][0]["status"] == f"Preprint for DOI {DOI} not found", "bioRxiv")
    for source, expected in (("ebi", {DOI}), ("ecfg_title", set()),
                             ("ebi2", {"10.1101/571679", "10.1101/2024.05.09.593376", "10.1101/2025.03.03.641144"}),
                             ("epmc_author", {"10.1101/571679", "10.1038/s41586-020-2418-2", "10.1016/j.cell.2019.06.013"})):
        query = read(source)
        require(query["hitCount"] == len(expected)
                and {r["doi"] for r in query["resultList"]["result"]} == expected, source)
    crossref = read("rs")["message"]["items"]
    require(len(crossref) == 8 and all("Shachar" not in str(r.get("author")) for r in crossref), "Crossref")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="check without changing files (default)")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    records = manifest()
    print("21 source entries. S3 fingerprints agree across PMC, Europe PMC and Figshare.")
    if args.verify_local:
        files = {k: RAW / r["file"] for k, r in records.items()}
        for name, path in files.items():
            require(hashlib.sha256(path.read_bytes()).hexdigest() == records[name]["sha256"], path)
        check_dates(files)
        check_publication(files)
        check_search(files)
        print("32 earlier GEO records. 144 later records linked to ENA. 2349 distinct S3 keys. Dates checked.")


if __name__ == "__main__":
    main()
