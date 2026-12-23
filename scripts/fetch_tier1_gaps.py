"""Fetch full texts for remaining Tier 1 gap anchors via official OA/TDM APIs only.

Sources (zero Cloudflare scraping):
  1. Local reuse check across data/raw/{tier1_pdfs,candidate_pdfs,candidate_pmc_fulltext,elsevier_fulltext,springer_fulltext}
  2. Springer Nature Open Access JATS API (SPRINGER_OA_API_KEY in .env)
  3. NCBI PMC OAI-PMH v1 API (via Europe PMC DOI -> PMCID lookup)
  4. Elsevier ScienceDirect TDM API (ELSEVIER_API_KEY in .env via curl.exe)
  5. Direct OA PDFs for ACL Anthology, arXiv, and bioRxiv (with polite host delays)

Outputs verified .txt (from JATS/Elsevier XML) or verified %PDF- into data/raw/tier1_fulltext/.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from common import DATA_DIR, PROJECT_ROOT, save_json

OUT_DIR = DATA_DIR / "raw" / "tier1_fulltext"
MANIFEST_PATH = DATA_DIR / "processed" / "tier1_gap_fetch_manifest.json"
UA = {"User-Agent": "AI4Bio-Noise-AcademicResearch/1.0 (mailto:ai4bio-noise@ustc.edu.cn)"}

TARGETS: list[dict[str, str]] = [
    # Q1-Protein & M4 Physics Constraints
    {"id": "S024", "short": "Buttenschoen2024_PoseBusters", "doi": "10.1039/d3sc04185a", "kind": "pmc_first"},
    {"id": "S025", "short": "Abramson2024_AlphaFold3", "doi": "10.1038/s41586-024-07487-w", "kind": "springer_then_pmc"},
    {"id": "S026", "short": "Passaro2025_Boltz2", "doi": "10.1101/2025.06.14.659707", "kind": "biorxiv_pdf", "url": "https://www.biorxiv.org/content/10.1101/2025.06.14.659707v1.full.pdf"},
    {"id": "S027", "short": "Masters2025_CofoldingPhysics", "doi": "10.1038/s41467-025-63947-5", "kind": "springer_then_pmc"},
    # Q1-ClinicalDrug & Q3-RawDatabases
    {"id": "S030", "short": "Xu2025_Rentosertib", "doi": "10.1038/s41591-025-03743-2", "kind": "springer_then_pmc"},
    {"id": "S032", "short": "Landrum2024_ChEMBLNoise", "doi": "10.1021/acs.jcim.4c00049", "kind": "pmc_first"},
    {"id": "S036", "short": "Heyndrickx2024_MELLODDY", "doi": "10.1021/acs.jcim.3c00799", "kind": "pmc_first"},
    # Q3-ClosedLoop / Self-Driving Labs
    {"id": "P108", "short": "Martin2023_SDLSynBio", "doi": "10.1016/j.copbio.2022.102881", "kind": "elsevier_then_arxiv", "arxiv": "2210.09085"},
    {"id": "P107", "short": "Tom2024_SDLChemRev", "doi": "10.1021/acs.chemrev.4c00055", "kind": "pmc_first"},
    {"id": "P096", "short": "Hur2026_AgenticSDL", "doi": "", "kind": "arxiv_pdf", "arxiv": "2607.04508"},
    {"id": "P062", "short": "Fehlis2025_SDLOrchestration", "doi": "10.48550/arxiv.2504.00986", "kind": "arxiv_pdf", "arxiv": "2504.00986"},
    # Q2 / Q3 Screening, PU, Verification & Policy
    {"id": "S033", "short": "Fanelli2009_MisconductMeta", "doi": "10.1371/journal.pone.0005738", "kind": "pmc_first"},
    {"id": "S035", "short": "Chaturvedi2025_ImagetwinASM", "doi": "10.1128/mbio.01990-25", "kind": "pmc_first"},
    {"id": "S037", "short": "Wang2026_ProDTI", "doi": "10.1093/bioinformatics/btag712", "kind": "pmc_first"},
    {"id": "S038", "short": "Bekker2020_PUSurvey", "doi": "10.1007/s10994-020-05877-5", "kind": "springer_then_pmc"},
    {"id": "S039", "short": "Flemyng2025_CochraneAIPosition", "doi": "10.11124/jbies-25-00480", "kind": "pmc_first"},
    {"id": "S040", "short": "Wadden2022_SciFactOpen", "doi": "10.18653/v1/2022.findings-emnlp.347", "kind": "direct_pdf", "url": "https://aclanthology.org/2022.findings-emnlp.347.pdf"},
]


def load_env() -> dict[str, str]:
    env: dict[str, str] = {}
    env_path = PROJECT_ROOT / ".env"
    if env_path.exists():
        for line in env_path.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip().strip('"').strip("'")
    return env


def clean_ws(text: str) -> str:
    return re.sub(r"\s+", " ", text or "").strip()


def extract_jats_text(xml_bytes: bytes) -> tuple[str, int]:
    root = ET.fromstring(xml_bytes)
    lines: list[str] = []
    # Title & abstract
    for tag in ("article-title", "abstract"):
        for el in root.iter():
            if el.tag.endswith(tag):
                t = clean_ws("".join(el.itertext()))
                if t:
                    lines.append(f"## {tag.upper()}\n{t}\n")
    # Body sections & paragraphs
    body_paras = 0
    for el in root.iter():
        local = el.tag.split("}")[-1]
        if local == "body":
            for child in el.iter():
                cl = child.tag.split("}")[-1]
                if cl == "title":
                    t = clean_ws("".join(child.itertext()))
                    if t:
                        lines.append(f"\n## {t}\n")
                elif cl == "p":
                    t = clean_ws("".join(child.itertext()))
                    if t:
                        lines.append(t + "\n")
                        body_paras += 1
            break
    return "\n".join(lines).strip(), body_paras


def extract_elsevier_text(xml_bytes: bytes) -> tuple[str, int]:
    root = ET.fromstring(xml_bytes)
    lines: list[str] = []
    body_paras = 0
    has_body = False
    for el in root.iter():
        local = el.tag.split("}")[-1]
        if local == "body":
            has_body = True
            for child in el.iter():
                cl = child.tag.split("}")[-1]
                if cl == "section-title":
                    t = clean_ws("".join(child.itertext()))
                    if t:
                        lines.append(f"\n## {t}\n")
                elif cl in ("para", "simple-para"):
                    t = clean_ws("".join(child.itertext()))
                    if t:
                        lines.append(t + "\n")
                        body_paras += 1
            break
    if not has_body:
        return "", 0
    return "\n".join(lines).strip(), body_paras


def lookup_pmcid(doi: str) -> str | None:
    if not doi:
        return None
    q = urllib.parse.urlencode({"query": f'DOI:"{doi}"', "format": "json", "resultType": "core"})
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{q}"
    try:
        data = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=20).read().decode())
        for r in data.get("resultList", {}).get("result", []):
            pmcid = r.get("pmcid")
            if pmcid:
                return str(pmcid)
    except Exception:
        return None
    return None


def fetch_pmc_oai(pmcid: str, out_txt: Path) -> tuple[bool, str]:
    num = re.sub(r"^PMC", "", pmcid, flags=re.IGNORECASE)
    url = f"https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:{num}&metadataPrefix=pmc"
    try:
        xml_bytes = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30).read()
        txt, paras = extract_jats_text(xml_bytes)
        if paras >= 5 and len(txt) >= 2000:
            out_txt.write_text(txt, encoding="utf-8")
            return True, f"pmc_oai({pmcid}, paras={paras}, chars={len(txt)})"
        # Fallback: Europe PMC fullTextXML
        epmc_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
        xml_bytes2 = urllib.request.urlopen(urllib.request.Request(epmc_url, headers=UA), timeout=30).read()
        txt2, paras2 = extract_jats_text(xml_bytes2)
        if paras2 >= 5 and len(txt2) >= 2000:
            out_txt.write_text(txt2, encoding="utf-8")
            return True, f"epmc_xml({pmcid}, paras={paras2}, chars={len(txt2)})"
        return False, f"pmc_no_body({pmcid}, paras={paras}/{paras2})"
    except Exception as exc:
        return False, f"pmc_err({pmcid}: {exc})"


def fetch_springer_oa(doi: str, api_key: str, out_txt: Path) -> tuple[bool, str]:
    if not api_key:
        return False, "no_springer_key"
    q = urllib.parse.urlencode({"q": f"doi:{doi}", "api_key": api_key})
    url = f"https://api.springernature.com/openaccess/jats?{q}"
    try:
        xml_bytes = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=30).read()
        txt, paras = extract_jats_text(xml_bytes)
        if paras >= 5 and len(txt) >= 2000:
            out_txt.write_text(txt, encoding="utf-8")
            return True, f"springer_oa(paras={paras}, chars={len(txt)})"
        return False, f"springer_no_body(paras={paras}, chars={len(txt)})"
    except Exception as exc:
        return False, f"springer_err({exc})"


def fetch_elsevier_curl(doi: str, api_key: str, out_txt: Path) -> tuple[bool, str]:
    if not api_key:
        return False, "no_elsevier_key"
    url = f"https://api.elsevier.com/content/article/doi/{urllib.parse.quote(doi, safe='/')}"
    proc = subprocess.run(
        ["curl.exe", "-sS", "-L", "--max-time", "30", "-H", f"X-ELS-APIKey: {api_key}", "-H", "Accept: text/xml", url],
        capture_output=True,
    )
    if proc.returncode != 0 or not proc.stdout:
        return False, f"elsevier_curl_rc={proc.returncode}"
    try:
        txt, paras = extract_elsevier_text(proc.stdout)
        if paras >= 5 and len(txt) >= 1500:
            out_txt.write_text(txt, encoding="utf-8")
            return True, f"elsevier_tdm(paras={paras}, chars={len(txt)})"
        return False, f"elsevier_no_body(paras={paras}, chars={len(txt)})"
    except Exception as exc:
        return False, f"elsevier_xml_err({exc})"


def fetch_pdf(url: str, out_pdf: Path) -> tuple[bool, str]:
    proc = subprocess.run(
        ["curl.exe", "-sS", "-L", "--max-time", "45", "-A", UA["User-Agent"], "-o", str(out_pdf), url],
        capture_output=True,
    )
    if proc.returncode == 0 and out_pdf.exists() and out_pdf.stat().st_size > 10_000:
        head = out_pdf.read_bytes()[:5]
        if head == b"%PDF-":
            return True, f"pdf({out_pdf.stat().st_size}B)"
    if out_pdf.exists():
        out_pdf.unlink(missing_ok=True)
    return False, f"pdf_failed({url})"


def find_existing_local(doi: str, arxiv: str) -> Path | None:
    safe_doi = re.sub(r"[^a-zA-Z0-9._-]", "_", doi.lower()) if doi else ""
    for dname in ("elsevier_fulltext", "candidate_pmc_fulltext", "candidate_pdfs", "springer_fulltext", "tier1_fulltext"):
        d = DATA_DIR / "raw" / dname
        if not d.exists():
            continue
        for p in d.iterdir():
            nl = p.name.lower()
            if safe_doi and safe_doi in nl and p.suffix in (".txt", ".pdf"):
                return p
            if arxiv and arxiv in nl and p.suffix in (".txt", ".pdf"):
                return p
    return None


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    env = load_env()
    sp_key = env.get("SPRINGER_OA_API_KEY", "")
    el_key = env.get("ELSEVIER_API_KEY", "")

    manifest = []
    ok_count = 0

    for item in TARGETS:
        tid = item["id"]
        short = item["short"]
        doi = item.get("doi", "")
        arxiv = item.get("arxiv", "")
        kind = item["kind"]

        existing = find_existing_local(doi, arxiv)
        if existing:
            print(f"[REUSE] {tid} {short} -> {existing.relative_to(PROJECT_ROOT)}", flush=True)
            manifest.append({**item, "status": "reused", "path": str(existing), "detail": "local_reuse"})
            ok_count += 1
            continue

        out_txt = OUT_DIR / f"{tid}_{short}.txt"
        out_pdf = OUT_DIR / f"{tid}_{short}.pdf"
        ok = False
        detail = ""
        saved = ""

        if kind == "springer_then_pmc":
            ok, detail = fetch_springer_oa(doi, sp_key, out_txt)
            if ok:
                saved = str(out_txt)
            else:
                pmcid = lookup_pmcid(doi)
                if pmcid:
                    ok, detail = fetch_pmc_oai(pmcid, out_txt)
                    if ok:
                        saved = str(out_txt)
                else:
                    detail += " | no_pmcid"
            time.sleep(0.5)

        elif kind == "pmc_first":
            pmcid = lookup_pmcid(doi)
            if pmcid:
                ok, detail = fetch_pmc_oai(pmcid, out_txt)
                if ok:
                    saved = str(out_txt)
            else:
                detail = "no_pmcid"
            time.sleep(0.5)

        elif kind == "elsevier_then_arxiv":
            ok, detail = fetch_elsevier_curl(doi, el_key, out_txt)
            if ok:
                saved = str(out_txt)
            elif arxiv:
                ok, detail = fetch_pdf(f"https://arxiv.org/pdf/{arxiv}.pdf", out_pdf)
                if ok:
                    saved = str(out_pdf)
            time.sleep(0.6)

        elif kind == "arxiv_pdf":
            ok, detail = fetch_pdf(f"https://arxiv.org/pdf/{arxiv}.pdf", out_pdf)
            if ok:
                saved = str(out_pdf)
            time.sleep(1.0)

        elif kind == "biorxiv_pdf":
            ok, detail = fetch_pdf(item["url"], out_pdf)
            if ok:
                saved = str(out_pdf)
            time.sleep(4.5)

        elif kind == "direct_pdf":
            ok, detail = fetch_pdf(item["url"], out_pdf)
            if ok:
                saved = str(out_pdf)
            time.sleep(0.8)

        status = "fetched" if ok else "failed"
        if ok:
            ok_count += 1
        print(f"[{status.upper():7s}] {tid} {short}: {detail}", flush=True)
        manifest.append({**item, "status": status, "path": saved, "detail": detail})

    save_json(MANIFEST_PATH, {"total": len(TARGETS), "ok": ok_count, "items": manifest})
    print(f"\nDone: {ok_count}/{len(TARGETS)} available locally. Manifest -> {MANIFEST_PATH}")


if __name__ == "__main__":
    main()
