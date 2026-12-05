"""Per-paper full-text scan of SAR literature (Europe PMC open access, 2016-2026).

Step 1 collects the open-access records that mention a species-area relationship
between 2016 and 2026 and writes ids.json.
Step 2 fetches each full text and records, per paper, which SAR functions are
mentioned anywhere in the document and which in the same paragraph as a SAR
term, plus whether the paper actually fits models (AIC / "fitted" / nls).

This is the script behind docs/LIT_REVIEW.md. It needs network access, takes
about 25 minutes for ~500 papers, and is resumable: re-running skips papers
already present in papers2.jsonl.

Usage:
    python3 inst/scripts/literature_scan.py          # everything, in one go
    SAR_SCAN_DIR=/tmp/scan python3 ...              # write elsewhere
"""
import json, os, re, sys, time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET

BASE = os.environ.get("SAR_SCAN_DIR", ".")
IDS = os.path.join(BASE, "ids.json")
OUT = os.path.join(BASE, "papers2.jsonl")
UA = {"User-Agent": "sar-forms-review/0.1"}

SAR_QUERY = ('("species-area relationship" OR "species–area relationship" '
             'OR "species area relationship" OR "species-area relationships" '
             'OR "species–area relationships")')


def collect_ids(max_records=2000):
    """Page through Europe PMC and cache the open-access records with a PMCID.

    The review reports two numbers: 994 records match the species-area query in
    the window (no access filter), and 496 of those are open access with a
    retrievable full text (the filter this function applies).
    """
    if os.path.exists(IDS):
        return json.load(open(IDS))
    ids, cursor = [], "*"
    while len(ids) < max_records:
        query = f"{SAR_QUERY} AND FIRST_PDATE:[2016-01-01 TO 2026-12-31] AND OPEN_ACCESS:Y AND HAS_FT:Y"
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
            {"query": query, "format": "json", "pageSize": 100,
             "cursorMark": cursor, "resultType": "lite"})
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
            data = json.loads(r.read().decode())
        results = data["resultList"]["result"]
        if not results:
            break
        for rec in results:
            if rec.get("pmcid"):
                ids.append((rec["pmcid"], rec.get("pubYear")))
        nxt = data.get("nextCursorMark")
        if not nxt or nxt == cursor:
            break
        cursor = nxt
    seen, unique = set(), []
    for pmcid, year in ids:
        if pmcid not in seen:
            seen.add(pmcid)
            unique.append((pmcid, year))
    json.dump(unique, open(IDS, "w"))
    return unique


SAR_RE = re.compile(r"species[\s\u2013\u2014-]area|species/area|\bSAR\b|species accumulation", re.I)
FIT_RE = re.compile(r"\bAICc?\b|\bfitted\b|\bfitting\b|model selection|best[\s\u2013-]fit|nls\b|nonlinear", re.I)

TERMS = {
    "power": r"power (function|model|law)|Arrhenius|log[\s\u2013-]?log",
    "logarithmic": r"logarithmic (function|model|relationship)|Gleason|semi[\s\u2013-]log",
    "monod": r"Monod|Michaelis[\s\u2013\u2014-]Menten",
    "negative_exponential": r"negative exponential",
    "kobayashi": r"Kobayashi",
    "asymptotic_regression": r"asymptotic regression|asymptotic model",
    "rational": r"rational function",
    "logistic": r"logistic (function|model|curve)",
    "chapman_richards": r"Chapman[\s\u2013\u2014-]Richards",
    "weibull": r"Weibull",
    "gompertz": r"Gompertz",
    "beta_p": r"beta[\s\u2013\u2014-]P\b",
    "lomolino": r"Lomolino (function|model)|function of Lomolino",
    "persistence": r"persistence function",
    "extended_power": r"extended power",
    "piecewise_breakpoint": r"piecewise|break[\s\u2013-]?point|segmented regression",
    "small_island_effect": r"small[\s\u2013-]island effect",
    "generalized_logarithmic": r"generalized logarithmic",
    "linear": r"linear (function|model|regression|relationship)",
    "exponential": r"exponential (function|model|curve)",
}
TERMS_RE = {k: re.compile(v, re.I) for k, v in TERMS.items()}


def para_text(el):
    return "".join(el.itertext())


def process(pmcid):
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
    for attempt in range(2):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                xml = r.read()
            root = ET.fromstring(xml)
            paras = [para_text(p) for p in root.iter("p")]
            tables = [para_text(t) for t in root.iter("table-wrap")]
            full = "\n".join(paras + tables)
            if not SAR_RE.search(full):
                return {"pmcid": pmcid, "relevant": False}
            doc, para = {}, {}
            for name, rx in TERMS_RE.items():
                if rx.search(full):
                    doc[name] = len(rx.findall(full))
                n = sum(1 for p in paras if SAR_RE.search(p) and rx.search(p))
                if n:
                    para[name] = n
            return {"pmcid": pmcid, "relevant": True, "doc": doc, "para": para,
                    "fits": bool(FIT_RE.search(full)),
                    "n_paras": len(paras), "chars": len(full)}
        except Exception as e:
            if attempt:
                return {"pmcid": pmcid, "error": str(e)[:100]}
            time.sleep(1)


def main():
    ids = collect_ids()
    done = set()
    if os.path.exists(OUT):
        for line in open(OUT):
            line = line.strip()
            if line:
                try:
                    done.add(json.loads(line)["pmcid"])
                except Exception:
                    pass
    todo = [(p, y) for p, y in ids if p not in done]
    print(f"total={len(ids)} done={len(done)} todo={len(todo)}", flush=True)

    lock = __import__("threading").Lock()
    with open(OUT, "a") as f, ThreadPoolExecutor(max_workers=12) as ex:
        for i, res in enumerate(ex.map(lambda t: (t, process(t[0])), todo), 1):
            (pmcid, yr), r = res
            r["year"] = yr
            with lock:
                f.write(json.dumps(r) + "\n")
                f.flush()
            if i % 50 == 0:
                print(f"{i}/{len(todo)}", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
