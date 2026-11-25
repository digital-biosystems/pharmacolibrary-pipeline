
from pharmacolib.llm_defaults import ollama_host
import pandas as pd
import re
from pathlib import Path as _Path
# WHO ATC/DDD CSV — pick the most recent file in data/inputs/ matching WHO_ATC-DDD_*.csv
_WHO_ATC_CSV = str(sorted((_Path(__file__).resolve().parent.parent / "data" / "inputs").glob("WHO_ATC-DDD_*.csv"))[-1])
def getATCCodes(file_path = _WHO_ATC_CSV):  # Adjust to your downloaded file name
    # Step 1: Download the CSV file manually from WHO ATC/DDD Index:
    # https://www.whocc.no/atc_ddd_index/
    # Example filename after download: atc_ddd_index_2024.csv

    # Step 2: Load the CSV file
    dfatc = pd.read_csv(file_path, delimiter=",", encoding="utf-8")

    # Step 3: Inspect columns
    print("Columns found:", dfatc.columns)

    # Step 4: Extract ATC codes and drug names
    # Assumed columns are 'ATC code' and 'Name' based on typical WHO format
    atc_codes_all = dfatc[['atc_code', 'atc_name']].dropna().drop_duplicates()

    # Filter only codes of 7 characters (Level 5 substances)
    atc_codes = atc_codes_all[atc_codes_all['atc_code'].str.len() == 7]

    # Step 5: Create a list of dictionaries
    drug_list = []
    for _, row in atc_codes.iterrows():
        drug_list.append({
            "atc": row['atc_code'],
    	    "rawname": row['atc_name'],
            "name": re.sub(r'[^a-xA-Z0-9]','_', row['atc_name']),
            "level4": dfatc.loc[dfatc['atc_code'] == row['atc_code'][:5], 'atc_name'].values[0],
            "level3": dfatc.loc[dfatc['atc_code'] == row['atc_code'][:4], 'atc_name'].values[0],
            "level2": dfatc.loc[dfatc['atc_code'] == row['atc_code'][:3], 'atc_name'].values[0],
            "level1": dfatc.loc[dfatc['atc_code'] == row['atc_code'][:1], 'atc_name'].values[0],
        })

    # Example output
    print(f"Total ATC codes found: {len(drug_list)}")
    print(drug_list[:10])  # Preview first 10 entries
    return dfatc,drug_list,atc_codes_all
# enhanced workflow
# 1. loop over all ATC code
# 2. for the ATC code find, estimate pharmacokinetic parameters, e.g. LLM prompt 
# 3. for the ATC code find relevant journal articles - use PUBMED API 
# 4. store STC json file with the info
### OR
# skip step 2. as it was created before
# 5. loop over all existing JSON holding result of 1. 2.
# 6. for the ATC code find relevant journal articles - use PUBMED API
# 7. store updated json file with the info

# -----------------------------------------------------------------------------#
# Main – adjust input/output paths as needed
# -----------------------------------------------------------------------------#
dfatc,drug_list,atc_codes_all = getATCCodes()
atc_lookup = dfatc.set_index("atc_code")["atc_name"]             # Series keyed by code
library_path = '<local-path>'
def pkjson2modelica(json_filename):
    json_file = Path(json_filename).resolve()                 
    with json_file.open(encoding="utf-8") as f:
        data = json.load(f)
        for i, entry in enumerate(data):
            atc = entry["ATC"]
            atc1 = atc[0]
            atc3 = atc[:4]
            atc_lvl1 = camel(atc_lookup.get(atc1))
            atc_lvl3 = camel(atc_lookup.get(atc3))
            model_name = camel(entry['drug'])
            suffix = ''
            if i>0:
                #last_model_name += f'_{i}'
                suffix =f'_{i}'

            target = Path(f"{library_path}/ATC/{atc1}/{atc}{suffix}.mo")
            target_dir = Path(f"{library_path}/ATC/{atc1}")
            target_package = Path(f"Pharmacolibrary.Drugs.ATC.{atc1}")
            target_alias = Path(f"{library_path}/{atc1}_{atc_lvl1}/{atc3}_{atc_lvl3}/{atc}_{model_name}/{model_name}{suffix}.mo")
            target_alias_dir = Path(f"{library_path}/{atc1}_{atc_lvl1}/{atc3}_{atc_lvl3}/{atc}_{model_name}")
            target_alias_package = Path(f"Pharmacolibrary.Drugs.{atc1}_{atc_lvl1}.{atc3}_{atc_lvl3}.{atc}_{model_name}")

            model_code,model_alias = make_model2(entry,target_package,target_alias_package,suffix)
            # Put each model in an ATC-specific folder
            target_dir.mkdir(parents=True,exist_ok=True)            
            #target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(model_code, encoding="utf-8")
            print("Wrote", target)
            #targeta = Path(f"{atc1}/{atc}.mo")
            #targeta_dir = Path(f"ATC/{atc1}")
            
            target_alias_dir.mkdir(parents=True,exist_ok=True)     
            target_alias.write_text(model_alias, encoding="utf-8")
            print("Wrote alias", target_alias)
from pathlib import Path
import os
import sys

def write_package_files(root: Path) -> None:
    """
    Walk `root` and drop/update
        • package.mo
        • package.order
    in every directory.

    Parameters
    ----------
    root      : Path  – directory that you regard as the *file-system* root
    root_pkg  : str   – Modelica package name that should *lead* every
                        `within` clause (e.g. 'Pharmacolibrary').
                        Pass an empty string for the original behaviour.
    """
    root = root.resolve()
    root_pkg = root.parent.name         # tidy up “..Pharmaco..” → “Pharmaco”

    for dirpath, dirnames, filenames in os.walk(root):
        d = Path(dirpath)

        # ---- build the dotted `within` path --------------------------------
        rel_parts = d.relative_to(root.parent).parts          # parts *inside* `root`
        within_parts = ([root_pkg] if root_pkg else []) + list(rel_parts[:-1])

        within_line = (
            f"within {'.'.join(within_parts)};"
            if within_parts
            else "within ;"
        )

        # ---- write package.mo ---------------------------------------------
        current = d.name
        (d / "package.mo").write_text(
            f"{within_line}\n"
            f"package {current}\n"
            f"  extends Icons.Package;\n"
            f"end {current};\n",
            encoding="utf-8"
        )

        # ---- write package.order ------------------------------------------
        subs = [name for name in dirnames if not name.startswith(".")]
        mos  = [
            Path(f).stem for f in filenames
            if f.endswith(".mo") and f != "package.mo"
        ]

        # start from the same alphabetical ordering:
        order = sorted(subs) + sorted(mos)

        # promote special entries ------------------------------------------
        def promote(item: str, target_pos: int) -> None:
            """Move *item* to *target_pos* if it exists in *order*."""
            try:
                order.remove(item)
                order.insert(target_pos, item)
            except ValueError:
                pass                                     # item not present → ignore

        promote("Overview", 0)                           # always first when present
        promote("Common", 1 if order and order[0] == "Overview" else 0)

        (d / "package.order").write_text(
            "\n".join(order),
            encoding="utf-8"
        )


def convertallpkjson(directory):
    models_done=0
    src_dir = Path(directory)               # directory containing *.json files
    for json_path in src_dir.rglob("*.json"):      # use .glob("*.json") for non-recursive
        pkjson2modelica(json_path)   
        models_done+=1
        print(f'{models_done}:',end='')
    # last traverse all directories and create package.mo and package.order
    write_package_files(Path(library_path))

import requests
import xml.etree.ElementTree as ET
from html import escape

def json_citation(pubmed_article: ET.Element) -> str:
    """Return an JSON + DOI + PubMed link."""
    # ---- 1. pick out the bits we need -------------------------------------
    art      = pubmed_article.find(".//Article")
    journal  = art.find(".//Journal")
    pag      = art.find(".//Pagination")
    ids      = pubmed_article.find(".//ArticleIdList")

    title      = art.findtext("ArticleTitle").rstrip(".")
    journal_t  = journal.findtext("Title")
    year       = art.findtext(".//PubDate/Year") or pubmed_article.findtext(".//PubMedPubDate/Year")
    volume     = journal.findtext(".//Volume")
    issue      = journal.findtext(".//Issue")
    start_page = pag.findtext("StartPage") if pag else ""
    end_page   = pag.findtext("EndPage") if pag else ""
    doi        = next((i.text for i in ids if i.attrib.get("IdType") == "doi"), None)
    pmid       = next(i.text for i in ids if i.attrib.get("IdType") == "pubmed")
    abstract   = art.findtext(".//Abstract/AbstractText")
    

    # ---- 2. build the author string ---------------------------------------
    authors = []
    for a in art.findall(".//Author"):
        ln = a.findtext("LastName")
        ini = a.findtext("Initials")
        if ln and ini:
            authors.append(f"{ln}, {ini}")
    # APA: up to 20 authors -> comma-separated, “&” before last
    if len(authors) > 2:
        authors = authors[:1] + ["et al."] + [authors[-1]]
    if len(authors) > 1:
        authors_str = ", ".join(authors[:-1]) + ", & " + authors[-1]
    else:
        authors_str = authors[0] if len(authors)>0 else ""

    
    # ---- 3. compose the JSON fragment -------------------------------------
    json_part = {}
    json_part["authors"]=f"{escape(authors_str)}"
    json_part["title"]=f"{escape(title)}"
    json_part["journal"]=f"{escape(journal_t)} {volume}" + (f"({issue})" if issue else "")
    json_part["doi"] = f"{escape(doi)}" if doi else ""
    json_part["pubmed"]=f'{pmid}'
    json_part["url"]=f'https://pubmed.ncbi.nlm.nih.gov/{pmid}'
    json_part["abstract"]=f'{abstract}'
    
    parts = [
        f"{escape(authors_str)} ({year}).",
        f"{escape(title)}.",
        f"<i>{escape(journal_t)}</i>",
        f"{volume}" + (f"({issue})" if issue else ""),
        f"{start_page}–{end_page}.",
        f'DOI:<a href="https://doi.org/{escape(doi)}">{escape(doi)}</a> ' if doi else "",
        f'PUBMED:<a href="https://pubmed.ncbi.nlm.nih.gov/{pmid}/">https://pubmed.ncbi.nlm.nih.gov/{pmid}</a>'
    ]
    # squeeze out empty pieces and wrap in <p>
    json_part["citation"] = "<p>" + " ".join(filter(None, parts)) + "</p>"
    return json_part

import requests
import xml.etree.ElementTree as ET

import os
import time

# -- NCBI eUtils configuration -------------------------------------------------
# Set NCBI_API_KEY to raise the rate limit from 3 to 10 requests/s, and
# NCBI_EMAIL so NCBI can contact you. TLS uses the system CA bundle
# (export REQUESTS_CA_BUNDLE); verification is on unless NCBI_INSECURE_SSL=1.
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")
NCBI_TOOL = "pharmacolibrary"
_ncbi_last_call = 0.0

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def _resolve_ncbi_verify():
    """Resolve TLS verification mode for NCBI requests.

    Priority:
    1) NCBI_INSECURE_SSL=1/true/yes -> disable verification (off by default)
    2) NCBI_CA_BUNDLE path
    3) REQUESTS_CA_BUNDLE or CURL_CA_BUNDLE path
    4) certifi bundle (if available)
    5) True (requests default/system trust store)
    """
    insecure = os.environ.get("NCBI_INSECURE_SSL", "0").strip().lower() in {
        "1", "true", "yes", "on"
    }
    if insecure:
        print("[ncbi] WARNING: TLS verification disabled for NCBI requests")
        return False

    ca_bundle = (
        os.environ.get("NCBI_CA_BUNDLE")
        or os.environ.get("REQUESTS_CA_BUNDLE")
        or os.environ.get("CURL_CA_BUNDLE")
    )
    if ca_bundle:
        if os.path.isfile(ca_bundle):
            return ca_bundle
        print(f"[ncbi] WARNING: CA bundle not found: {ca_bundle!r}; using defaults")

    try:
        import certifi
        return certifi.where()
    except Exception:
        return True


def _ncbi_runtime_config():
    """Return current NCBI settings from environment (falls back to defaults)."""
    api_key = os.environ.get("NCBI_API_KEY", NCBI_API_KEY)
    email = os.environ.get("NCBI_EMAIL", NCBI_EMAIL)
    # Without an API key, keep <= 1 request/second to stay within NCBI guidance.
    min_interval = 0.11 if api_key else 1.05
    return api_key, email, min_interval


def _ncbi_get(url, params, retries=4, timeout=30):
    """GET an NCBI eUtils endpoint with rate limiting and retry/backoff.

    SSL verification uses the CA bundle pointed to by REQUESTS_CA_BUNDLE (or
    CURL_CA_BUNDLE) so that corporate / self-signed proxy certificates are
    accepted.  Set the variable to the path of the bundle, e.g.
        export REQUESTS_CA_BUNDLE=/etc/ssl/certs/ca-certificates.crt
    """
    global _ncbi_last_call
    api_key, email, min_interval = _ncbi_runtime_config()
    _verify = _resolve_ncbi_verify()
    params = dict(params)
    params["tool"] = NCBI_TOOL
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key
    for attempt in range(retries):
        wait = min_interval - (time.time() - _ncbi_last_call)
        if wait > 0:
            time.sleep(wait)
        try:
            resp = requests.get(url, params=params, timeout=timeout, verify=_verify)
            _ncbi_last_call = time.time()
            if resp.status_code in (429, 500, 502, 503, 504):
                raise requests.HTTPError(f"HTTP {resp.status_code}")
            resp.raise_for_status()
            return resp
        except requests.RequestException as e:
            _ncbi_last_call = time.time()
            if attempt == retries - 1:
                print(f"[ncbi] giving up after {retries} attempts: {e}")
                if isinstance(e, requests.exceptions.SSLError):
                    print(
                        "[ncbi] SSL hint: set NCBI_CA_BUNDLE (or REQUESTS_CA_BUNDLE) "
                        "to a trust bundle containing your proxy CA. As a last resort, "
                        "set NCBI_INSECURE_SSL=1."
                    )
                return None
            backoff = 2 ** attempt
            print(f"[ncbi] {e} -- retrying in {backoff}s")
            time.sleep(backoff)
    return None


def get_pubmed_articles2(query, max_results=3):
    search_resp = _ncbi_get(ESEARCH_URL, {
        "db": "pubmed", "term": query, "retmax": max_results,
        "retmode": "json", "sort": "relevance",
    })
    if search_resp is None:
        return []
    id_list = search_resp.json().get("esearchresult", {}).get("idlist", [])
    if not id_list:
        return []
    fetch_resp = _ncbi_get(EFETCH_URL, {
        "db": "pubmed", "id": ",".join(id_list), "retmode": "xml",
    })
    if fetch_resp is None:
        return []
    root = ET.fromstring(fetch_resp.content)
    articles = []
    for article in root.findall(".//PubmedArticle"):
        try:
            articles.append(json_citation(article))
        except Exception as e:
            print(f"[pubmed] skipping malformed article: {e}")
    return articles

import re

def camel_to_words(s: str) -> str:
    """
    Convert 'MagnesiumCarbonate' → 'magnesium carbonate'
    """
    # insert a space **before** every capital that is
    #   – not at the very beginning  (?<!^)
    #   – and is immediately followed by a lower-case letter or digit  (?=[A-Z])
    return re.sub(r'(?<!^)(?=[A-Z])', ' ', s).lower()
# get_pubmed_articles2("paracetamol oral pharmacokinetics")
def modifyjson(json_path):
    with json_path.open() as f:
        data = json.load(f)
    for i, entry in enumerate(data):
        # remove references
        entry["references"] = None
        # skip if references are already there
        if entry.get("references") is not None:
            return
        #data["pubmed_link"] = "…"
        #doi_ref = generate_references(drug_name)
        drug_name  = entry["drug"]
        drug_name_splitted = camel_to_words(drug_name)
        administering_route = entry["administering_route"]
        articles = get_pubmed_articles2(f'population pharmacokinetics "{drug_name}" {administering_route}')
        #doi_ref = "<ol>"
        entry["doi"] = "" # remove doi as it is generated by LLM usually fake
        #entry["note"] = "" # TODO remove note as it is generated by LLM refering fake article
        entry["references"]= articles
        #for art in articles:
            #doi_ref+=f"<li>{art['authors']},{art['title']},{art['journal']},{art['year']}<a href='{art['url']}'>{art['url']}</a></li>"
        #doi_ref +="</ol>" 
        #doi_ref = doi_ref.replace('"',"&quot;")
        #entry["pubmed
    with json_path.open("w") as f:
        json.dump(data, f, indent=2)
def modifyalljson(directory,starti=0):
    models_done=0
    src_dir = Path(directory)               # directory containing *.json files
    for json_path in src_dir.rglob("*.json"):      # use .glob("*.json") for non-recursive
        if models_done>=starti:
            print(f'{models_done}. modifying {json_path}:')
            modifyjson(json_path)   
        else:
            print(f'{models_done}. skipping {json_path}:')
        models_done+=1

# read JSON file related to drug and try to extract PK parameters from the abstract
def readPKfromjson(json_path):
    with json_path.open() as f:
        data = json.load(f)
    for i, entry in enumerate(data):
        articles = entry["references"]
        abstract= ''
        for article in articles:
            abstract += article["abstract"]+'\n'

# create modelica file based on JSON
"""
Generate Modelica pharmacokinetic models (1-compartment, enteral) from a JSON
array of drug PK records.

Each record must contain (case-sensitive): drug, description, pk_description,
ATC, dose (mg), bioavailability, clearance (L/min), volume_of_distribution (L),
ka (1/min), Tlag (min).

The script writes one *.mo file per entry to ./out/<ATC-code>/.
"""

from pathlib import Path
import json
import re
import os

# -----------------------------------------------------------------------------#
# Helpers
# -----------------------------------------------------------------------------#

def camel(s: str) -> str:
    """
    Convert *s* to CamelCase using only letters/digits.
    If the resulting identifier would start with a digit (0-9),
    prepend the letter 'D' so it stays a valid Modelica name.

    Examples
    --------
    >>> camel("sodium fluoride")
    'SodiumFluoride'
    >>> camel("5-fluorouracil")
    'D5Fluorouracil'
    """
    ident = "".join(part.capitalize() for part in re.findall(r"[A-Za-z0-9]+", s))
    if ident and ident[0].isdigit():
        ident = "D_" + ident
    return ident

# -----------------------------------------------------------------------------#
# NEW helpers
# -----------------------------------------------------------------------------#
def is_enteral_route(route: str) -> bool:
    """
    Return True if *route* is considered enteral (dose reaches the GI lumen first).
    """
    enteral = {
        "oral", "po", "peroral",
        "sublingual", "buccal", "oromucosal",
        "rectal", "enteral", "feeding-tube", "gastrostomy", "jejunal"
    }
    return route.lower() in enteral


def pk_base_class(n_comp: int, route: str) -> tuple[str, bool]:
    """
    Decide which Pharmacokinetic.Models.<PK_*C[_enteral]> class to extend.

    Returns
    -------
    (base_class_name, is_enteral)
    """
    n = 1 if n_comp not in (1, 2, 3) else n_comp            # fall-back to 1C
    enteral_flag = is_enteral_route(route)
    suffix = "_enteral" if enteral_flag else ""
    return f"PK_{n}C{suffix}", enteral_flag

from typing import Callable
# ────────────────────────────────────────────────────────────
# per-unit conversion lambdas → m³·s⁻¹
# add more entries as necessary
# ────────────────────────────────────────────────────────────
_FACTORS: dict[str, Callable[[float, float], float]] = {
    "l/h":       lambda cl, w: cl * 0.001 / 3600,
    "l/h/m2":       lambda cl, w: cl * 0.001 / 3600, #TODO topical
    "l/h/m^2":       lambda cl, w: cl * 0.001 / 3600, #TODO topical
    "l/hr/m2":       lambda cl, w: cl * 0.001 / 3600, #TODO topical
    "l/hour":       lambda cl, w: cl * 0.001 / 3600,
    "liter/hour":       lambda cl, w: cl * 0.001 / 3600,
    "liter/h":       lambda cl, w: cl * 0.001 / 3600,
    "l/h (saxagliptin), 9.2 l/h (dapagliflozin)":       lambda cl, w: cl * 0.001 / 3600, #TODO some wrong data, workaround
    "l/h (ivacaftor), 2.54 l/h (lumacaftor)":       lambda cl, w: cl * 0.001 / 3600, #TODO some wrong data, workaround    
    "l/h (estimated, dexamethasone systemic)":      lambda cl, w: cl * 0.001 / 3600, #TODO some wrong data, workaround    
    "l/h/ombitasvir":      lambda cl, w: cl * 0.001 / 3600, #TODO some wrong data, workaround    
    "l/hr":       lambda cl, w: cl * 0.001 / 3600,
    "liters/hour":       lambda cl, w: cl * 0.001 / 3600,
    "l/day":       lambda cl, w: cl * 0.001 / 86400,
    "l/d":       lambda cl, w: cl * 0.001 / 86400,
    "ml/day":       lambda cl, w: cl * 0.000001 / 86400,
    "liter/day":       lambda cl, w: cl * 0.001 / 86400,
    "liters/day":      lambda cl, w: cl * 0.001 / 86400,
    "l/min":     lambda cl, w: cl * 0.001 / 60,
    "liter/min":     lambda cl, w: cl * 0.001 / 60,
    "l/min (omeprazole)":lambda cl, w: cl * 0.001 / 60, #TODO wrong description in unit, workaround
    "l/kg/h":    lambda cl, w: cl * 0.001 / 3600 * w,
    "l/kg/hour":    lambda cl, w: cl * 0.001 / 3600 * w,
    "l/kg/hr":    lambda cl, w: cl * 0.001 / 3600 * w,
    "l/h/kg":    lambda cl, w: cl * 0.001 / 3600 * w,
    "l/h/70kg":  lambda cl, w: cl * 0.001 / 3600 * w/70,    
    "l/hr/kg":    lambda cl, w: cl * 0.001 / 3600 * w,
    "liter/kg/h": lambda cl, w: cl * 0.001 / 3600 * w,
    "liter/hour/kilogram":    lambda cl, w: cl * 0.001 / 3600 * w,
    "liter/h/kg": lambda cl, w: cl * 0.001 / 3600 * w,
    "liter/hour/kg":    lambda cl, w: cl * 0.001 / 3600 * w,
    "l/kg/day":    lambda cl, w: cl * 0.001 / 86400 * w,
    "l/min/kg":  lambda cl, w: cl * 0.001 / 60    * w,
    "l/kg/min":  lambda cl, w: cl * 0.001 / 60    * w,
    "ml/min":    lambda cl, w: cl * 1e-6  / 60,
    "ml/min/kg": lambda cl, w: cl * 1e-6  / 60    * w,
    "ml/kg/min": lambda cl, w: cl * 1e-6  / 60    * w,
    "ml/min/m^2":    lambda cl, w: cl * 1e-6  / 60, #TODO compute m^2 for topical admin
    "ml/min/m2":    lambda cl, w: cl * 1e-6  / 60, #TODO compute m^2 for topical admin
    "ml/min/1.73m2": lambda cl, w: cl * 1e-6  / 60, #TODO compute m^2 for topical admin
    "ml/h":      lambda cl, w: cl * 1e-6  / 3600,
    "ml/hr":      lambda cl, w: cl * 1e-6  / 3600,        
    "ml/hour":      lambda cl, w: cl * 1e-6  / 3600,        
    "milliliter/hour":      lambda cl, w: cl * 1e-6  / 3600,
    "ml/h/kg":   lambda cl, w: cl * 1e-6  / 3600  * w,    
    "ml/hr/kg":   lambda cl, w: cl * 1e-6  / 3600  * w,
    "ml/kg/h":   lambda cl, w: cl * 1e-6  / 3600  * w,
    "ml/kg/hr":   lambda cl, w: cl * 1e-6  / 3600  * w,
    "norm":lambda cl,w: cl        
}


def compute_cl_si(clearance: float,
                  clearance_unit: str,
                  body_weight=70) -> float:
    """
    Convert *clearance* expressed in `clearance_unit`
    to m³·s⁻¹ (SI). Raises KeyError if the unit is unknown.
    """
    if not isinstance(clearance_unit, str):
        print(f"[compute_cl_si] clearance_unit is not a string: {clearance_unit!r} (type {type(clearance_unit).__name__}) – skipped.")        
        unit_key = "norm"
    else:
        unit_key = clearance_unit.strip().split(' ',maxsplit=1)[0].lower() #split(maxsplit=1)[0].lower()
        
    try:
        to_si = _FACTORS[unit_key]
    except KeyError as err:
        print(f"Unit '{clearance_unit}' not recognised")
        to_si = _FACTORS["norm"]
    return to_si(clearance, body_weight)


# -----------------------------------------------------------------------------#
# UPDATED make_model()
# -----------------------------------------------------------------------------#
def make_model2(entry: dict, package: str, package_alias: str, suffix: str) -> tuple[str, str]:
    """Return (template, alias_template) for a single drug entry."""

    # ─────────────────────────────  convenient shorthands  ────────────────────
    weight      = 70
    atc_code    = entry["ATC"]
    drug_name   = entry["drug"]
    route       = entry.get("administering_route", "oral")
    n_comp      = int(entry.get("number_of_compartments", 1))
    base_class, is_enteral = pk_base_class(n_comp, route)

    # ─────────────────────────────  Model names / package  ────────────────────
    model_name           = f"{camel(drug_name)}{suffix}"        # readable alias
    short_model_name     = f"{atc_code}{suffix}"                # ATC-centred
    short_model_package  = f"Pharmacolibrary.Drugs.ATC.{atc_code[0]}"

    # ─────────────────────────────  Unit handling  ────────────────────────────
    admin_mass = entry.get("dose") or 1                      # mg
    vd_L       = entry.get("volume_of_distribution") or 1    # L
    vd_m3      = vd_L / 1_000                                # → m³
    ka_min     = entry.get("ka") or 1                        # 1/min
    ka_s       = ka_min / 60
    tlag_min   = entry.get("Tlag") or 0                      # min
    tlag_s     = tlag_min * 60
    bioav      = entry.get("bioavailability") or 1
    if not is_enteral:                                       # parenteral → F ≈ 1
        bioav = 1
    clearance = entry.get("clearance") or 0
    clearance_unit = entry.get("clearance_unit") or ""
    if clearance!=0:
        clearance_ms = compute_cl_si(clearance,clearance_unit)
    else:
        clearance_ms   = clearance;

    # ─────────────────────────────  Documentation strings  ────────────────────
    descr      = entry["description"].replace('"', "&quot;")
    pk_descr   = entry["pk_description"].replace('"', "&quot;")
    llm_id     = entry["llm_id"]
    doi_ref    = "<ol>" + "".join(f"<li>{a['citation']}</li>" for a in entry.get("references", [])) + "</ol>"
    doi_ref    = doi_ref.replace('"', r'\"')

    # ─────────────────────────────  Parameter list  ───────────────────────────
    param_lines = f"""
    weight         = {weight},
    F              = {bioav},
    Cl             = {clearance_ms},
    adminDuration  = 600,
    adminMass      = {admin_mass} / 1000000,
    adminCount     = 1,
    Vd             = {vd_m3},
    Cmin           = 0.001,
    Cmax           = 0.01,
    Ctox_peak      = 0.02,
    Ctox_trough    = 0.01"""

    if is_enteral:
        param_lines += f""",
    ka             = {ka_s},
    Tlag           = {tlag_s}"""
        
    if n_comp == 2:
        #vdp = entry.get("peripheral_vd")[0] or 1 #
        # if key missing → None; if list is empty → []; both are “falsy”
        vdp = (entry.get("peripheral_vd") or [1])[0]
        vdp_m3      = vdp / 1_000                                # → m³
        k12 = (entry.get("central_peripheral_clearance") or[0])[0] # l/h/kg
        k12_unit = (entry.get("central_peripheral_clearance_unit") or[0])[0] # l/h/kg
        k12_ms = compute_cl_si(k12,k12_unit)
        #k12_ms   = k12 / 1000 / 60                     # m3/s * 70 kg
        param_lines += f""",            
    Vdp             = {vdp_m3},
    k12             = {k12_ms},
    k21             = {k12_ms}
    """

    # ─────────────────────────────  Primary template  ─────────────────────────
    modelica_model = f'''within {package};

model {short_model_name}
  extends Pharmacokinetic.Models.{base_class}({param_lines}
  );

  annotation (Documentation(
    info       = "<html><body><table><tr><td>name:</td><td>{model_name}</td></tr><tr><td>ATC code:</td><td>{short_model_name}</td></tr><td>route:</td><td>{route}</td></tr><tr><td>n-compartments</td><td>{n_comp}</td></tr></table><p>{descr}</p><h4>Pharmacokinetics</h4><p>{pk_descr}</p><h4>References</h4>{doi_ref}</body></html>",
    revisions  = "<html><body><ul><li>06/2025 initial generated model</li></ul></body></html>"
  ));
end {short_model_name};
'''

    # ─────────────────────────────  Alias template  ───────────────────────────
    modelica_model_alias = f'''within {package_alias};

model {model_name}
  extends {short_model_package}.{short_model_name};

  annotation (Documentation(
info       = "<html><body><table><tr><td>name:</td><td>{model_name}</td></tr><tr><td>ATC code:</td><td>{short_model_name}</td></tr><td>route:</td><td>{route}</td></tr><tr><td>n-compartments</td><td>{n_comp}</td></tr></table><p>{descr}</p><h4>Pharmacokinetics</h4><p>{pk_descr}</p><h4>References</h4>{doi_ref}</body></html>",
    revisions  = "<html><body><ul><li>06/2025 initial generated model</li></ul></body></html>",
    experiment (StartTime = 0, StopTime = 86400, Tolerance = 1e-9, Interval = 1)
  ));
end {model_name};
'''

    return modelica_model, modelica_model_alias


# -----------------------------------------------------------------------------#
# Main – adjust input/output paths as needed
# -----------------------------------------------------------------------------#
atc_lookup = dfatc.set_index("atc_code")["atc_name"]             # Series keyed by code
library_path = '<local-path>'
def pkjson2modelica2(json_filename):
    json_file = Path(json_filename).resolve()                 
    with json_file.open(encoding="utf-8") as f:
        data = json.load(f)
        for i, entry in enumerate(data):
            atc = entry["ATC"]
            atc1 = atc[0]
            atc3 = atc[:4]
            atc_lvl1 = camel(atc_lookup.get(atc1))
            atc_lvl3 = camel(atc_lookup.get(atc3))
            model_name = camel(entry['drug'])
            suffix = ''
            if i>0:
                #last_model_name += f'_{i}'
                suffix =f'_{i}'

            target = Path(f"{library_path}/ATC/{atc1}/{atc}{suffix}.mo")
            target_dir = Path(f"{library_path}/ATC/{atc1}")
            target_package = Path(f"Pharmacolibrary.Drugs.ATC.{atc1}")
            target_alias = Path(f"{library_path}/{atc1}_{atc_lvl1}/{atc3}_{atc_lvl3}/{atc}_{model_name}/{model_name}{suffix}.mo")
            target_alias_dir = Path(f"{library_path}/{atc1}_{atc_lvl1}/{atc3}_{atc_lvl3}/{atc}_{model_name}")
            target_alias_package = Path(f"Pharmacolibrary.Drugs.{atc1}_{atc_lvl1}.{atc3}_{atc_lvl3}.{atc}_{model_name}")

            model_code,model_alias = make_model2(entry,target_package,target_alias_package,suffix)
            # Put each model in an ATC-specific folder
            target_dir.mkdir(parents=True,exist_ok=True)            
            #target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(model_code, encoding="utf-8")
            print("Wrote", target)
            #targeta = Path(f"{atc1}/{atc}.mo")
            #targeta_dir = Path(f"ATC/{atc1}")
            
            target_alias_dir.mkdir(parents=True,exist_ok=True)     
            target_alias.write_text(model_alias, encoding="utf-8")
            print("Wrote alias", target_alias)
from pathlib import Path
import os
import sys

def write_package_files2(root: Path) -> None:
    """
    Walk `root` and drop/update
        • package.mo
        • package.order
    in every directory.

    Parameters
    ----------
    root      : Path  – directory that you regard as the *file-system* root
    root_pkg  : str   – Modelica package name that should *lead* every
                        `within` clause (e.g. 'Pharmacolibrary').
                        Pass an empty string for the original behaviour.
    """
    root = root.resolve()
    root_pkg = root.parent.name         # tidy up “..Pharmaco..” → “Pharmaco”

    for dirpath, dirnames, filenames in os.walk(root):
        d = Path(dirpath)

        # ---- build the dotted `within` path --------------------------------
        rel_parts = d.relative_to(root.parent).parts          # parts *inside* `root`
        within_parts = ([root_pkg] if root_pkg else []) + list(rel_parts[:-1])

        within_line = (
            f"within {'.'.join(within_parts)};"
            if within_parts
            else "within ;"
        )

        # ---- write package.mo ---------------------------------------------
        current = d.name
        (d / "package.mo").write_text(
            f"{within_line}\n"
            f"package {current}\n"
            f"  extends Icons.Package;\n"
            f"end {current};\n",
            encoding="utf-8"
        )

        # ---- write package.order ------------------------------------------
        subs = [name for name in dirnames if not name.startswith(".")]
        mos  = [
            Path(f).stem for f in filenames
            if f.endswith(".mo") and f != "package.mo"
        ]

        # start from the same alphabetical ordering:
        order = sorted(subs) + sorted(mos)

        # promote special entries ------------------------------------------
        def promote(item: str, target_pos: int) -> None:
            """Move *item* to *target_pos* if it exists in *order*."""
            try:
                order.remove(item)
                order.insert(target_pos, item)
            except ValueError:
                pass                                     # item not present → ignore

        promote("Overview", 0)                           # always first when present
        promote("Common", 1 if order and order[0] == "Overview" else 0)

        (d / "package.order").write_text(
            "\n".join(order),
            encoding="utf-8"
        )


def convertallpkjson2(directory):
    models_done=0
    src_dir = Path(directory)               # directory containing *.json files
    for json_path in src_dir.rglob("*.json"):      # use .glob("*.json") for non-recursive
        pkjson2modelica2(json_path)   
        models_done+=1
        print(f'{models_done}:',end='')
    # last traverse all directories and create package.mo and package.order
    write_package_files2(Path(library_path))
    
#atc_codes_all
# get knowledge from json to dataframe
#!/usr/bin/env python3
"""
Aggregate 5 000 JSON drug files, create a DataFrame, and
summarise the distribution of `number_of_compartments`.
"""

from pathlib import Path
import json
import pandas as pd

def readDrugsJson(drug_dir="Drugs_gpt4.1"):
    # ---------- 1. CONFIGURATION ----------
    DATA_DIR = Path(drug_dir)  # <-- change me
    GLOB_PATTERN = "*.json"                       # or "**/*.json" to walk sub-dirs
    # ---------- 2. INGEST ALL FILES ----------
    records = []
    for fp in DATA_DIR.glob(GLOB_PATTERN):
        with fp.open("r", encoding="utf-8") as f:
            obj = json.load(f)

            # some files hold a list, others a single dict
            if isinstance(obj, list):
                records.extend(obj)
            else:
                records.append(obj)
    # ---------- 3. BUILD A DATAFRAME ----------
    df = pd.DataFrame(records)
    # OPTIONAL: keep only the columns you care about
    #pk_columns = [
    #    "drug", "ATC", "description", "pk_description",
    #    "number_of_compartments", "administering_route", "dose", "dose_unit",
    #    "bioavailability", "ka", "ka_unit", "Tlag", "Tlag_unit",
    #    "volume_of_distribution", "volume_of_distribution_unit",
    #    "clearance", "clearance_unit", "mechanism_of_action", "references" # if present
    #]
    #df = df.loc[:, [c for c in pk_columns if c in df.columns]]
    # ---------- 4. SAVE THE COLLATED DATA ----------
    df.to_json("all_drugs_pk.json", orient="records", indent=2)
    # ---------- 5. COMPARTMENT DISTRIBUTION ----------
    #print("\nNumber-of-compartments frequency:")
    #compartment_counts = (
    #    df["number_of_compartments"]
    #      .value_counts(dropna=False)   # include NaNs if they exist
    #      .sort_index()                 # ascending by compartment number
    #)
    #print(compartment_counts)
    return df

# define function to suppress fmu logs
import os
import sys

class SuppressNativeOutput:
    def __enter__(self):
        # Redirect stdout and stderr to devnull (low level)
        self._stdout_fd = sys.__stdout__.fileno()
        self._stderr_fd = sys.__stderr__.fileno()

        self._devnull = os.open(os.devnull, os.O_WRONLY)
        self._saved_stdout = os.dup(self._stdout_fd)
        self._saved_stderr = os.dup(self._stderr_fd)

        os.dup2(self._devnull, self._stdout_fd)
        os.dup2(self._devnull, self._stderr_fd)

    def __exit__(self, exc_type, exc_val, exc_tb):
        os.dup2(self._saved_stdout, self._stdout_fd)
        os.dup2(self._saved_stderr, self._stderr_fd)
        os.close(self._devnull)
        os.close(self._saved_stdout)
        os.close(self._saved_stderr)

#Simulation of 6 months PK - palivizumab is administered every 30 days 5 times intramusculary
#![simulation](palivizumab_sim.png)
import fmpy
import matplotlib.pyplot as plt
import ipywidgets as widgets
from IPython.display import display, clear_output
def simulate_show_fmu(filename,var1,var2=None,start_values=None,experimental_data=None,stop_time=86400):
    #filename = '<local-path>'
    output = ['time',var1]
    if var2!=None:
        output.append(var2)
    with SuppressNativeOutput():
        if start_values==None:
            result = fmpy.simulate_fmu(filename,stop_time=stop_time,output=output)
        else:
            result = fmpy.simulate_fmu(filename,start_values=start_values,output=output,stop_time=stop_time)
    #fmpy.plot_result(result)
    #return
    plt.figure(figsize=(10, 3))
    plt.plot(result['time']/86400, result[var1], label=var1) # x in days
    if var2!=None:
        plt.plot(result['time']/86400, result[var2], label=var2) # x in days

    # Add experimental data
    if experimental_data != None:
        #time_exp, conc_exp,study_name = extract_experimental_data_from_url(data_url)
        plt.scatter( [x/86400 for x in experimental_data[0]], experimental_data[1], color='black', label='observed data' , zorder=10)
    plt.xlabel('Time [days]')
    plt.ylabel('concentration [mg/l]')
    plt.legend()
    plt.grid(True)
    plt.show()  
import numpy as np
import optuna
from concurrent.futures import ProcessPoolExecutor, TimeoutError
from concurrent.futures.process import BrokenProcessPool
# ----------------------------------------------------------------------
# 1. GLOBAL executor started once per kernel
EXECUTOR = ProcessPoolExecutor(max_workers=1)
TIMEOUT  = 120          # seconds - tune to suit your FMU runtime
# ----------------------------------------------------------------------
# ---- reference grid once, based on your data length ------------------
target_times = np.arange(10, dtype=float)       # 0 1 2 … 9
filename = '<local-path>'
def _raw_fmu2(start_values):
    """Worker side: run FMU → interpolate → return scalar SSE."""
    with SuppressNativeOutput():
        res = fmpy.simulate_fmu(
        filename,
        start_values=start_values,
        output=['time', 'cell_live','cell_sick'],
        stop_time=float(target_times[-1])
    )

    # interpolate simulation onto the experimental time points
    #sim_y = np.interp(target_times, res['time'], res['cell_live'])

    #err   = sim_y - edata                     # now both are shape (10,)
    return res
def _raw_fmu(start_values, edata):
    """Worker side: run FMU → interpolate → return scalar SSE."""
    with SuppressNativeOutput():
        res = fmpy.simulate_fmu(
        filename,
        start_values=start_values,
        output=['time', 'cell_live'],
        stop_time=float(target_times[-1])
    )

    # interpolate simulation onto the experimental time points
    sim_y = np.interp(target_times, res['time'], res['cell_live'])

    err   = sim_y - edata                     # now both are shape (10,)
    return float(err @ err)                   # SSE

        
def safe_fmu2(start_values, timeout=2):
    with ProcessPoolExecutor(max_workers=1) as ex:
        fut = ex.submit(_raw_fmu2, start_values)
        try:
            return fut.result(timeout=timeout)
        except Exception:
            # give Optuna a clean “fail” it can handle
            raise optuna.TrialPruned()

### fix broken executor
def _get_executor():
    """Returns a *working* ProcessPoolExecutor (creates if needed)."""
    global EXECUTOR
    if EXECUTOR is None or getattr(EXECUTOR, "_broken", False):
        if EXECUTOR is not None:
            # clean up the dead one
            EXECUTOR.shutdown(wait=False, cancel_futures=True)
        EXECUTOR = ProcessPoolExecutor(max_workers=1)
    return EXECUTOR


def safe_fmu(start_values, edata):
    """Submit FMU job with timeout; auto-rebuild pool if it crashes."""
    for _attempt in range(2):          # one retry after a crash
        executor = _get_executor()
        try:
            fut = executor.submit(_raw_fmu, start_values, edata)
        except BrokenProcessPool:
            EXECUTOR = None            # force rebuild next loop
            continue                   # retry

        try:
            return fut.result(timeout=TIMEOUT)
        except TimeoutError:
            fut.cancel()
            raise optuna.TrialPruned()
        except BrokenProcessPool:
            EXECUTOR = None            # worker died during result()
            continue                   # retry outside the loop
        except Exception:
            raise optuna.TrialPruned()

    # both attempts failed → prune trial
    raise optuna.TrialPruned()
def run_simulation(idx,incubation=1,infectious=1,exposed=1,diseased=0.5,mortality=0.8,beta=10):
    global p_data
    if idx>-1:
        edata=p_data[int(idx)]
    start_values = {
    # variable                                      start   unit        description
    't_incubation':incubation,     
    't_infectious':infectious,     
    't_exposed':exposed,
    't_diseased':diseased,    
    'mortality':mortality,
    'beta':beta}
    output = [
    'cell_live',
    'cell_sick']
    with SuppressNativeOutput():
        #result = safe_fmu(start_values,edata)#, output=output, stop_time=9)
        result = _raw_fmu2(start_values)

    # Plot simulation results
    clear_output(wait=True)
    plt.figure(figsize=(5, 3))
    plt.plot(result['time'], result['cell_live'], label='live cells')
    plt.plot(result['time'], result['cell_sick'], label='sick cells')

    # Add experimental data
    #time_exp, conc_exp,study_name = extract_experimental_data_from_url(data_url)
    if idx>-1:
        plt.scatter( list(range(len(edata))), edata, color='black', label='observed data' , zorder=10)

    plt.xlabel('Time [days]')
    plt.ylabel('active cells [%]')
    plt.title('Simulated vs. observed cell infection')
    plt.legend()
    plt.grid(True)
    plt.show()   

def run_cell_simulation(idx,incubation=1,infectious=1,exposed=1,diseased=0.5,mortality=0.8,beta=10):
    run_simulation(idx,incubation,infectious,exposed,diseased,mortality,beta)

# LLM related function
import requests
#models =['llama3.3:70b-instruct-q8_0','deepseek-r1:70b-llama-distill-q8_0','phi4:14b',
#'qwen2.5:72b','mistral-large:123b-instruct-2411-q8_0']
THUNDER_HOST = 'http://example.invalid'
VITO1_HPC_HOST = ollama_host()
VITO3_HPC_HOST = ollama_host()
HOSTS = [VITO3_HPC_HOST,VITO1_HPC_HOST,THUNDER_HOST]
SELECTED_HOST= HOSTS[0]
# 1. Fetch the JSON from the API
def getAvailableModels(host=SELECTED_HOST):
    resp = requests.get(host+'/api/tags')
    resp.raise_for_status()  # will raise an error if the request failed
    # 2. Parse the JSON and extract the "model" field from each entry
    data = resp.json()
    LLM_MODELS = [entry["model"] for entry in data.get("models", [])]
    return LLM_MODELS

# 3. Verify
#print(LLM_MODELS)

import json
import re

def extract_json(text):
    findings = []

    # Try to match fenced code block with ```json ... ```
    json_pattern = r"```json\n(.*?)\n```"
    match = re.search(json_pattern, text, re.DOTALL)
    if match:
        try:
            findings = json.loads(match.group(1))
        except json.JSONDecodeError as e:
            print("Failed to parse fenced JSON:", e)
        return findings

    # Remove <think>...</think> block if present
    text = re.sub(r"<think>.*?</think>", "", text, flags=re.DOTALL)

    # Try to extract JSON object or array
    start_brace = text.find('{')
    start_bracket = text.find('[')

    if start_brace == -1 and start_bracket == -1:
        print("Error: no JSON object or array found")
        return []

    if (start_brace != -1 and (start_brace < start_bracket or start_bracket == -1)):
        # Looks like a dict
        start = start_brace
        end = text.rfind('}')
    else:
        # Looks like a list
        start = start_bracket
        end = text.rfind(']')

    if start != -1 and end != -1 and end > start:
        json_str = text[start:end+1]
        try:
            findings = json.loads(json_str)
        except json.JSONDecodeError as e:
            print("Failed to parse extracted JSON:", e)
    else:
        print("Error: invalid JSON range")

    return findings

def generate_prompt2(name,atc,level3,level4):
    print(f'generate prompt for {name} and {atc}')
    combination = f"""Find at least one example of the drug {name} belonging to {level4} of {level3} that corresponds to ATC code {atc} and report population pharmacokinetic parameters that are referenced in existing knowledge about it or report estimate of pharmacokinetic parameters if no such related knowledge exist. Describe in notes how the PK parameters are estimated or whether they are reported in existing literature in the output JSON structure. If the drug administration is topical, report also PK parameters for local administration."""
    no_combination = f"""For a drug {name} belonging to {level4} of {level3} with ATC code {atc} report population pharmacokinetic parameters that are either published or known for this drug. Describe in notes how the PK parameters are estimated or in existing literature in the output JSON structure. If the drug administration is topical, report also PK parameters for local administration."""
    if name.startswith('combination'):
        first_query = combination
    else:
        first_query = no_combination
    
    prompt2 = f"""
{first_query}
Output all the results in JSON format as array of records. Do not output other reasoning or other description. JSON format must look like:
```
[{{ "drug": "{name}", 
  "description": string,
  "ATC":"{atc}", 
  "pk_description":string,
  "molar_mass": number,
  "molar_mass_unit": string,
  "logP":number,
  "logS":number,
  "number_of_compartments": number, 
  "administering_route":string, 
  "dose":number,
  "dose_unit":string,
  "dose_duration":number, 
  "bioavailability":number,   
  "ka":number,
  "ka_unit":string,
  "Tlag":number,
  "Tlag_unit":string,
  "administering_comment":string,
  "volume_of_distribution":number,
  "volume_of_distribution_unit": string, 
  "volume_of_distribution_comment":string,
  "clearance":number, 
  "clearance_unit":string, 
  "clearance_comment":string,
  "peripheral_vd":[number],
  "peripheral_vd_unit":[string],
  "central_peripheral_clearance":[number],
  "central_peripheral_clearance_unit":[number],  
  "notes":string
}}]``` 
If there is one finding of the drug, output just one record in the array. If there are multiple findings with differences in parameters, report each of the PK model as an record in the array.
Each PK record has the following items:
"description" contains in 4 sentences these information 1. pharmacological description of the drug, 2. what purpose it is used, 3. whether it is still approved and 4. what is the main effect of the drug.
"molar_mass" is a molar mass of the drug or compound usually in unit g/mol or kDa. If not known, put value 0.001.
"molar_mass_unit" is a molar mass unit of the previous molar mass value, usually "g/mol" or "kDa".
"logP" is logP value of compound, a measure of a compound’s lipophilicity. If not known, put value 0.
"logS" is logS value of compound, logarithmic aqueous solubility, If not known, put value 0.
"pk_description" is a pharmacokinetic description of the model parameter, for which individuals, sex, age, some condition the PK parameters are reported
"number_of_compartments" is number >0, 1 is for one-compartment model, 2 for two-compartment model, 3 for three compartment model, etc. 
"administering_route" is usually one word how the drug is administered e.g. orally or intravenous, intraarterial, intramuscular or other ways. 
"dose" is value usually in miligrams how much drug is usually administered at once. 
"dose_unit" is unit of dose, usually miligrams, but can be different  
"dose_duration" is duration of typical dose e.g. in intravenous administration the infusion can take 60 minutes or just 10 seconds.
"bioavailability" is number between 0-1 and if reported in percentage recalculate it to fraction between 0 and 1. 
"ka" in case of oral administration, ka is first order absorption rate in  per minute or per seconds, if not oral administration, it is not used and leave 0 value,
"kan_unit" is unit of ka, it is usually '1/min' as per minute or '1/s' as per seconds,
"Tlag" in case of oral administration, time delay between administration and absorption (default 10 min), if not oral administration, it is not used and leave 0 value,
"Tlag_unit" is unit of Tlag usually 'min' or 's',
"administering_comment" can be empty string or any description related to administering route, dose, does duration etc.
"volume_of_distribution" is number of volume of distribution of central compartment. 
"volume_of_distribution_unit" is unit of the volume_of_distribution value usually in liter or sometimes liter per kilogram.
"volume_of_distribution_comment" is string, can be empty or can be any description related to volume_of_distribution
"clearance" is number of elimination rate, 
"clearance_unit" is unit of the clearance value usually liter per hour or milliliter per hour or milliliter per minute. 
"clearance_comment" is string, can be empty or can be any description related to clearance, e.g. whether it is renal or liver or some other 
"peripheral_vd" is array of peripheral volume distribution, it should contain n-1 values for n-compartmental model, thus it is empty for 1-compartment model
"peripheral_vd_unit" is array of strings of corresponding unit of peripheral volume distribution, is empty for 1-compartment model
"central_peripheral_clearance" is array of values of intercompartmental clearance between central and peripheral compartment, it should contain n-1 values for n-compartmental model, thus it is empty for 1-compartment model
"central_peripheral_clearance_unit" is array of strings of corresponding unit of intercompartmental clearance 
"notes" is the general notes about how the pharmacokinetic parameters were extracted or whether no sources or just estimated was made or other. Any reasoning or other description should be put into 'notes' item in JSON. 
"""
    return prompt2


# define llm chat and PDF-> text routines
from ollama import Client
import time

DEFAULT_LLM='llama3.3:70b'

def llmchat(prompt, model = DEFAULT_LLM, host= SELECTED_HOST,stream = True,showresponse=True,seed=1,temperature=0.1):
    print(f'llmchat model: {model} host: {host}')
    if (model.startswith('llama4')):
        stream = False
    #debug
    #print(f'prompt:{prompt}')
    #end debug
    start = time.time()

    client = Client(host=host)
    result = client.chat(model=model, stream=stream, 
                         options={
                             'raw':True,
                             "seed":seed,
                             "temperature":temperature  
                         }, 
                         messages=[
      {
        'role': 'user',
        'content':prompt,          
      },
    ])    
    if stream:
        response = ""
        for chunk in result:                       # generator of chunks
            piece = chunk["message"]["content"]
            print(piece, end="", flush=True)       # live stream to console
            response += piece
        print()  # newline after stream finishes
    else:
        # `result` is one dict when stream=False
        response = result["message"]["content"]
        if showresponse:
            print(response)    
    end = time.time()
    print(f"Elapsed time: {end - start:.4f} seconds")
    return response

# ── OpenAI integration (e.g. GPT-4.1) ───────────────────────────────────────────
# The API key is read from the OPENAI_API_KEY environment variable – never hard-code
# it in a notebook or commit it. The client is created lazily so that importing this
# module does not require the `openai` package nor a configured key.
DEFAULT_OPENAI_MODEL = 'gpt-4.1'
_openai_client = None

def _openai_insecure_ssl_enabled() -> bool:
    """Return True when OpenAI HTTPS certificate verification should be skipped."""
    return os.environ.get("OPENAI_INSECURE_SSL", "0").strip().lower() in {
        "1", "true", "yes", "on"
    }


def get_openai_client():
    """Return a lazily-created OpenAI client. Requires OPENAI_API_KEY in the environment."""
    global _openai_client
    if _openai_client is None:
        from openai import OpenAI
        api_key = os.environ.get('OPENAI_API_KEY')
        if not api_key:
            raise RuntimeError('OPENAI_API_KEY environment variable is not set')
        kwargs = {"api_key": api_key, "timeout": 900}
        if _openai_insecure_ssl_enabled():
            # Disabled for the public release: TLS verification stays on. Behind a re-signing proxy
            # set REQUESTS_CA_BUNDLE / SSL_CERT_FILE instead.
            # import httpx
            # kwargs["http_client"] = httpx.Client(verify=False, timeout=900)
            print("[openai] insecure TLS mode is not available in this module; TLS verification stays on")
        _openai_client = OpenAI(**kwargs)
    return _openai_client

def openaichat(prompt, model=DEFAULT_OPENAI_MODEL, showresponse=True):
    print(f'openaichat model: {model}')
    client = get_openai_client()
    resp = client.chat.completions.create(
        model=model,
        messages=[{"role": "user", "content": prompt}],
    )
    output_text = resp.choices[0].message.content
    if showresponse:
        print(output_text)
    return output_text

# -- Structured PK output: Pydantic schema + schema-enforced LLM calls ----------
# Forcing the model to emit JSON that matches an explicit schema is far more
# reliable than scraping JSON out of free text. The same schema is reused for
# Ollama (format=<schema>) and OpenAI (response_format json_schema).
from typing import Optional, List
from pydantic import BaseModel, Field, model_validator


class SynonymsModel(BaseModel):
    generic_name: str
    atc: str
    routes: List[str] = []
    synonyms: List[str] = []
    notes_routes: str = ""
    notes_synonyms: str = ""


class AbsorptionModel(BaseModel):
    """Route-specific absorption parameters (these vary with the route)."""
    administering_route: str = ""
    bioavailability: Optional[float] = Field(default=None, ge=0, le=1)
    ka: Optional[float] = None
    ka_unit: str = "1/h"
    Tlag: Optional[float] = None
    Tlag_unit: str = "min"
    dose: Optional[float] = None
    dose_unit: str = "mg"
    dose_duration: Optional[float] = None
    administering_comment: str = ""
    source: str = "estimated"   # "literature" | "estimated"
    notes: str = ""


class DispositionModel(BaseModel):
    """One drug PK model: disposition (shared) + per-route absorption.

    Distribution and elimination (Vd, clearance, compartments) are properties of
    the drug and are reported ONCE; absorption (F, ka, Tlag, dose) depends on the
    administration route and is listed once per route under ``routes``.
    """
    drug: str
    ATC: str
    description: str = ""
    pk_description: str = ""
    molar_mass: Optional[float] = None
    molar_mass_unit: str = "g/mol"
    logP: Optional[float] = None
    logS: Optional[float] = None
    number_of_compartments: int = 1
    volume_of_distribution: Optional[float] = None
    volume_of_distribution_unit: str = "L"
    volume_of_distribution_comment: str = ""
    clearance: Optional[float] = None
    clearance_unit: str = "L/h"
    clearance_comment: str = ""
    peripheral_vd: List[float] = []
    peripheral_vd_unit: List[str] = []
    central_peripheral_clearance: List[float] = []
    central_peripheral_clearance_unit: List[str] = []
    routes: List[AbsorptionModel] = []
    source: str = "estimated"   # "literature" | "estimated"
    doi: str = ""
    notes: str = ""
    llm_id: str = ""

    @model_validator(mode="after")
    def _reconcile(self):
        n = max(int(self.number_of_compartments or 1), 1)
        if self.peripheral_vd:                       # peripheral data => multi-compartment
            n = max(n, len(self.peripheral_vd) + 1)
        self.number_of_compartments = n
        k = n - 1
        self.peripheral_vd = self.peripheral_vd[:k]
        self.peripheral_vd_unit = self.peripheral_vd_unit[:k]
        self.central_peripheral_clearance = self.central_peripheral_clearance[:k]
        self.central_peripheral_clearance_unit = self.central_peripheral_clearance_unit[:k]
        for r in self.routes:                        # canonicalize route tokens
            r.administering_route = normalize_route(r.administering_route)
        return self


def _is_openai_model(model: str) -> bool:
    """Return True when *model* should be routed through the OpenAI API.

    Models starting with 'gpt-oss' are locally-hosted and must NOT use the
    OpenAI API, even though their name begins with 'gpt'.
    """
    m = model.lower()
    return m.startswith("gpt") and not m.startswith("gpt-oss")


def llmchat_structured(prompt, schema, model=DEFAULT_LLM, host=SELECTED_HOST):
    """Call the appropriate backend and force the reply to match `schema`.

    Routes to the OpenAI API when *model* looks like an OpenAI model name
    (i.e. starts with "gpt"), otherwise uses Ollama.
    Returns the raw JSON string; validate it with the matching Pydantic model.
    """
    if _is_openai_model(model):
        print(f"llmchat_structured → OpenAI model: {model}")
        return openaichat_structured(prompt, schema, model=model)
    from ollama import Client
    print(f"llmchat_structured model: {model} host: {host}")
    start = time.time()
    resp = Client(host=host).chat(
        model=model,
        messages=[{"role": "user", "content": prompt}],
        format=schema,
        options={"temperature": 0, "seed": 1},
    )
    print(f"Elapsed time: {time.time() - start:.4f} seconds")
    return resp["message"]["content"]


def openaichat_structured(prompt, schema, schema_name="result", model=DEFAULT_OPENAI_MODEL):
    """Call OpenAI and force the reply to match `schema` via a json_schema response."""
    client = get_openai_client()
    resp = client.chat.completions.create(
        model=model,
        messages=[{"role": "user", "content": prompt}],
        response_format={
            "type": "json_schema",
            "json_schema": {"name": schema_name, "schema": schema, "strict": False},
        },
    )
    return resp.choices[0].message.content


import yaml


def _quote_colon_scalars(text):
    """Quote ``key: value`` scalars whose value contains an unescaped ``: ``.

    Such values otherwise make PyYAML raise "mapping values are not allowed here"
    (a frequent failure for LLM-generated YAML, e.g. ``notes: see Smith: 2020``).
    """
    out = []
    for line in text.splitlines():
        m = re.match(r"^(\s*(?:- )?[A-Za-z_][\w]*):\s+(\S.*)$", line)
        if m:
            key, val = m.group(1), m.group(2).strip()
            if (": " in val or val.endswith(":")) and val[:1] not in {'"', "'", "[", "{", "|", ">", "&", "*", "#"}:
                safe = val.replace("\\", "\\\\").replace('"', '\\"')
                out.append(f'{key}: "{safe}"')
                continue
        out.append(line)
    return "\n".join(out)


def _yaml_loads(textval):
    """Parse possibly fenced YAML/JSON text into a Python object (with a repair pass)."""
    if not textval:
        return None
    m = re.search(r"```(?:ya?ml|json)?\s*(.*?)```", textval, re.DOTALL)
    body = m.group(1) if m else textval
    try:
        return yaml.safe_load(body)
    except yaml.YAMLError:
        return yaml.safe_load(_quote_colon_scalars(body))


def llmchat_yaml(prompt, model=DEFAULT_LLM, host=SELECTED_HOST, temperature=0.3):
    """Free-form Ollama call that asks for YAML (no constrained JSON grammar).

    Constrained JSON decoding makes some local models (e.g. gpt-oss) degenerate
    into repetition/placeholders; asking for YAML and parsing it in Python is far
    more robust. A small temperature also reduces grammar-free repetition loops.
    """
    from ollama import Client
    print(f"llmchat_yaml model: {model} host: {host}")
    full = prompt + ("\n\nReturn ONLY valid YAML matching the structure above. "
                     "No commentary, no code fences.")
    start = time.time()
    resp = Client(host=host).chat(
        model=model,
        messages=[{"role": "user", "content": full}],
        options={"temperature": temperature, "seed": 1},
    )
    print(f"Elapsed time: {time.time() - start:.4f} seconds")
    return resp["message"]["content"]


def extract_drug_pk(prompt, model=DEFAULT_LLM, host=SELECTED_HOST):
    """Return a validated DispositionModel for one drug.

    OpenAI models use schema-enforced JSON; local models use YAML free-generation
    (robust against constrained-decoding degeneration), parsed in Python.
    """
    if _is_openai_model(model):
        raw = openaichat_structured(prompt, DispositionModel.model_json_schema(), model=model)
        data = json.loads(raw)
    else:
        data = _yaml_loads(llmchat_yaml(prompt, model, host))
    if not isinstance(data, dict):
        raise ValueError(f"expected a mapping, got {type(data).__name__}")
    return DispositionModel.model_validate(data)


import os


def model_dir(model: str) -> str:
    """A model tag as a folder-name part: characters Windows refuses in a path
    (':' in 'gpt-oss:120b', and <>"/\\|?*) become '_', so a checkout works there."""
    return re.sub(r'[<>:"/\\|?*]', "_", model)


def extract_info_drugs(x_drugs, model = 'qwen3:32b',host=SELECTED_HOST):
    os.makedirs(f'Drugs_{model_dir(model)}', exist_ok=True)
    for a_drug in x_drugs:
        filename = f'Drugs_{model_dir(model)}/{a_drug["atc"]}.json'
        if os.path.exists(filename) and os.path.isfile(filename):    
            print(f'{filename} exists skipping')
        else:        
            prompt = generate_prompt2(a_drug["rawname"],a_drug["atc"],a_drug["level3"],a_drug["level4"])                    
            pk_drug_text=llmchat(prompt,model,host,stream=False,showresponse=False)    
            pk_drug=extract_json(pk_drug_text)
            # add llm_id tag into each record item
            for pk in pk_drug:
                pk['llm_id'] = model
            # write drug json file  
            with open(filename, "w", encoding="utf-8") as f:
                json.dump(pk_drug, f, indent=4)
def extract_info_drugs_openai(x_drugs, model = DEFAULT_OPENAI_MODEL):
    os.makedirs(f'Drugs_{model_dir(model)}', exist_ok=True)
    for a_drug in x_drugs:
        filename = f'Drugs_{model_dir(model)}/{a_drug["atc"]}.json'
        if os.path.exists(filename) and os.path.isfile(filename):    
            print(f'{filename} exists skipping')
        else:        
            prompt = generate_prompt2(a_drug["rawname"],a_drug["atc"],a_drug["level3"],a_drug["level4"])                    
            pk_drug_text=openaichat(prompt,model,False)    
            pk_drug=extract_json(pk_drug_text)
            # add llm_id tag into each record item
            for pk in pk_drug:
                pk['llm_id'] = model
            # write drug json file  
            with open(filename, "w", encoding="utf-8") as f:
                json.dump(pk_drug, f, indent=4)

def drug_sublist(first,second,third):
    sublist = []
    for drug in drug_list:
        if drug['atc'].startswith(first):
            sublist.append(drug)
        if len(second)>0:                    
            if drug['atc'].startswith(second):
                sublist.append(drug)     
        if len(third)>0:        
            if drug['atc'].startswith(third):
                sublist.append(drug)             
    return sublist

AB_drugs = drug_sublist('A','B','')
CDG_drugs = drug_sublist('C','D','G')
# H J L
HJL_drugs = drug_sublist('H','J','L')
# M N P
MNP_drugs = drug_sublist('M','N','P')
# R S V
RSV_drugs = drug_sublist('R','S','V')
JL_drugs = drug_sublist('J','L','')

# now for llama 3.3
#mymodels = [0,1,3,4,5]
def extract_info_for_model(llmmodel,host=SELECTED_HOST):
    extract_info_drugs(AB_drugs,llmmodel,host)
    extract_info_drugs(CDG_drugs,llmmodel,host)
    extract_info_drugs(HJL_drugs,llmmodel,host)
    extract_info_drugs(MNP_drugs,llmmodel,host)
    extract_info_drugs(RSV_drugs,llmmodel,host)
    #for i in mymodels:
#extract_info_for_model(LLM_MODELS[5]) #mistral    
#extract_info_for_model(LLM_MODELS[0]) #mistral    

### Scripts for V2510 information extraction

def drug_by_atc(atc, drug_list = drug_list):
    """
    Return the first drug dictionary from drug_list that matches the given ATC code.
    Matching is case-insensitive.
    Returns None if no match is found.
    """
    atc = atc.strip().upper()
    for drug in drug_list:
        if drug.get('atc', '').upper() == atc:
            return drug
    return None
    

def extract_syn_articles_params(ATC):
    # for ATC code generate synonyms
    s = extract_synonyms(ATC)
    # for ATC code query pubmed
    pubmed = extract_pubmed(s)
    #return pubmed
    # for ATC code get PK parameters
    # The legacy per-ATC parameter extraction is gone; `python -m pharmacolib.pk.scholar_agent <drug>` replaces it.
    return pubmed


CANONICAL_ROUTES = [
    "oral", "intravenous", "intramuscular", "subcutaneous", "transdermal",
    "topical", "rectal", "inhalation", "nasal", "ophthalmic", "sublingual",
    "buccal", "intrathecal", "epidural", "vaginal", "otic",
]
_ROUTE_ALIASES = {
    "iv": "intravenous", "i.v.": "intravenous", "im": "intramuscular",
    "i.m.": "intramuscular", "sc": "subcutaneous", "sq": "subcutaneous",
    "subcut": "subcutaneous", "po": "oral", "by mouth": "oral", "per os": "oral",
    "inhaled": "inhalation", "intranasal": "nasal", "eye": "ophthalmic",
    "ear": "otic", "cutaneous": "topical", "dermal": "topical",
}


def normalize_route(route: str) -> str:
    """Reduce an LLM route label to one canonical token usable in PubMed queries.

    'Oral (tablet, capsule)' -> 'oral'; 'IV injection' -> 'intravenous'. Weak
    models emit verbose labels that otherwise break the literature search.
    """
    r = re.sub(r"\(.*?\)", " ", (route or "").lower())          # drop parentheticals
    r = r.replace(".", "")                                       # i.v./i.m. -> iv/im
    r = re.sub(r"[^a-z0-9 ]", " ", r).strip()
    if r in _ROUTE_ALIASES:
        return _ROUTE_ALIASES[r]
    for canon in CANONICAL_ROUTES:                              # substring match
        if canon in r:
            return canon
    for token in r.split():                                     # alias by token
        if token in _ROUTE_ALIASES:
            return _ROUTE_ALIASES[token]
    return r.split()[0] if r.split() else "oral"


def extract_synonyms(ATC, model=DEFAULT_LLM, host=SELECTED_HOST):
    """Ask the LLM for administration routes and synonyms (brand/preliminary names).

    Returns a dict matching SynonymsModel; raises if the ATC code is unknown.
    """
    drug_item = drug_by_atc(ATC)
    if drug_item is None:
        raise ValueError(f"ATC code {ATC!r} not found in drug_list")
    drug_name = drug_item["rawname"]
    prompt_synonyms = (
        f'For the drug "{drug_name}" with ATC code "{ATC}", list up to 3 typical '
        f'administration routes and up to 3 of its most common brand or preliminary '
        f'names (synonyms). Set "generic_name" to "{drug_name}" and "atc" to "{ATC}".'
    )
    raw = llmchat_structured(prompt_synonyms, SynonymsModel.model_json_schema(), model, host)
    syn = SynonymsModel.model_validate_json(raw)
    # keep identity fields authoritative even if the model echoes something else
    syn.generic_name = drug_name
    syn.atc = ATC
    # canonicalize routes so they work as PubMed query terms (key for weaker models)
    syn.routes = list(dict.fromkeys(normalize_route(r) for r in syn.routes)) or ["oral"]
    return syn.model_dump()


#s = extract_synonyms('N02BE01')
# get_pubmed_articles2() is defined once near the top of this module and reused here.

def extract_pubmed(synonyms, max_results=3):
    """Query PubMed per route for population-PK literature, de-duplicating by PMID."""
    synonyms_suffix = "".join(f' OR "{s}"[tiab]' for s in synonyms.get("synonyms", []))
    pubmed_knowledge = []
    seen_pmids = set()
    for route in (synonyms.get("routes") or ["oral"]):
        base = (
            f'("{synonyms["generic_name"]}"[tiab] {synonyms_suffix}) AND '
            f'("population pharmacokinetics"[tiab] OR "population pharmacokinetic"[tiab] '
            f'OR "pharmacokinetics"[tiab])'
        )
        hits = get_pubmed_articles2(f'{base} AND ("{route}")', max_results=max_results)
        if not hits:
            # route clause too restrictive -- retry without it so we still get PK papers
            hits = get_pubmed_articles2(base, max_results=max_results)
        articles = []
        for art in hits:
            pmid = art.get("pubmed")
            if pmid and pmid in seen_pmids:
                continue
            if pmid:
                seen_pmids.add(pmid)
            articles.append(art)
        pubmed_knowledge.append({
            "atc": synonyms["atc"],
            "generic_name": synonyms["generic_name"],
            "synonyms": synonyms["synonyms"],
            "route": route,
            "articles": articles,
        })
    return pubmed_knowledge



def add_prompt_to_struct(pubmed, max_abstracts=8, max_abstract_chars=1200):
    """Attach ONE aggregate extraction prompt to a drug's per-route pubmed items.

    All per-route abstracts are pooled and de-duplicated; the model is asked for a
    single disposition (shared Cl/Vd/compartments) plus one absorption block per
    route. The same prompt is reused for every item so extract_info_drugs_pubmed
    can pick it up from drug_pubmed[0].
    """
    if not pubmed:
        return pubmed
    name = pubmed[0]["generic_name"]
    atc = pubmed[0]["atc"]
    synonyms_query = " ".join(pubmed[0].get("synonyms", []))
    routes = [it["route"] for it in pubmed]
    routes_list = ", ".join(routes)
    combo = " (a combination product)" if name.startswith("combination") else ""

    seen = set()
    abstracts = ""
    for it in pubmed:
        for art in it.get("articles", []):
            pmid = art.get("pubmed")
            if pmid in seen:
                continue
            seen.add(pmid)
            if len(seen) > max_abstracts:
                break
            abstracts += f"""title: {art.get('title', '')}
abstract: {(art.get('abstract') or '')[:max_abstract_chars]}

"""

    route_block = ""
    for r in routes:
        route_block += f"""  - administering_route: {r}
    bioavailability: <fraction 0-1; use 1 for intravenous>
    ka: <number or null; absorption rate, null if not absorbed>
    ka_unit: 1/h
    Tlag: <number or null; ~10 for oral if unknown>
    Tlag_unit: min
    dose: <number or null>
    dose_unit: mg
    dose_duration: <number or null>
    source: literature|estimated
    notes: <short>
"""

    prompt = f"""You extract population pharmacokinetic parameters for ONE drug.

Drug: "{name}"{combo}
Synonyms: {synonyms_query}
ATC code: {atc}
Routes to report: {routes_list}

IMPORTANT: distribution and elimination are properties of the drug and DO NOT
change with route -- report number_of_compartments, volume_of_distribution and
clearance ONCE at the top level. Only absorption changes with route -- report
bioavailability, ka, Tlag and dose once PER route under "routes".

Prefer values from the abstracts below or established literature and set
source: literature. If a value is missing, give a literature-typical numeric
estimate and set source: estimated. NEVER leave clearance or
volume_of_distribution empty.

Article abstracts:
{abstracts}
Report exactly these fields (YAML layout shown for reference):

drug: {name}
ATC: {atc}
description: <4 sentences: pharmacology; indication; approval status; main effect>
pk_description: <population: age, sex, condition>
molar_mass: <number or null>
molar_mass_unit: g/mol
logP: <number or null>
logS: <number or null>
number_of_compartments: <integer >= 1>
volume_of_distribution: <number>
volume_of_distribution_unit: L/kg
clearance: <number>
clearance_unit: L/h
peripheral_vd: []                 # n-1 numbers for an n-compartment model, else []
peripheral_vd_unit: []
central_peripheral_clearance: []
central_peripheral_clearance_unit: []
source: literature|estimated
doi: <doi or "">
notes: <how the parameters were obtained>
routes:
{route_block}
Only report the target drug "{name}" (ATC {atc}); ignore other substances,
metabolites and comparators.
"""
    for it in pubmed:
        it["prompt"] = prompt
    return pubmed


def _norm_token(s: str) -> str:
    """Normalize a drug label for robust equality/containment checks."""
    return re.sub(r"[^a-z0-9]", "", (s or "").lower())


def _record_matches_target(rec, target_atc: str, allowed_names_norm: set[str]) -> bool:
    """Return True if an extracted record belongs to the requested ATC/drug."""
    if (rec.ATC or "").strip().upper() != target_atc:
        return False
    rec_name_norm = _norm_token(rec.drug)
    if not rec_name_norm:
        return False
    if rec_name_norm in allowed_names_norm:
        return True
    # Accept mild variations like "paracetamolacetaminophen" when one alias appears.
    return any(alias in rec_name_norm for alias in allowed_names_norm)


def extract_info_drugs_pubmed(drug_pubmed, model=DEFAULT_LLM, host=SELECTED_HOST):
    """Extract one disposition (+ per-route absorption) for a drug; write one JSON/ATC."""
    out_dir = f"Drugs_v2510_{model_dir(model)}"
    os.makedirs(out_dir, exist_ok=True)
    if not drug_pubmed:
        print("[v2] empty pubmed struct, nothing to extract")
        return
    atc = drug_pubmed[0]["atc"]
    filename = os.path.join(out_dir, f"{atc}.json")
    if os.path.isfile(filename):
        print(f"{filename} exists, skipping")
        return
    prompt = drug_pubmed[0].get("prompt")
    if not prompt:
        print(f"[v2] no prompt for {atc}; call add_prompt_to_struct first")
        return

    aliases = [drug_pubmed[0].get("generic_name", "")] + list(drug_pubmed[0].get("synonyms", []) or [])
    allowed = {_norm_token(x) for x in aliases if _norm_token(x)}

    disp = None
    for attempt in range(2):                         # one retry for weak models
        try:
            cand = extract_drug_pk(prompt, model, host)
        except Exception as e:
            print(f"[v2] {atc} extract failed (attempt {attempt + 1}): {e}")
            continue
        if not _record_matches_target(cand, atc, allowed):
            print(f"[v2] {atc} off-target: drug={cand.drug!r} ATC={cand.ATC!r}")
            continue
        disp = cand
        if cand.clearance is not None or cand.volume_of_distribution is not None:
            break                                    # got usable disposition
        print(f"[v2] {atc} no Cl/Vd (attempt {attempt + 1})")

    if disp is None or (disp.clearance is None and disp.volume_of_distribution is None):
        print(f"[v2] no usable disposition for {atc}; not writing")
        return

    disp.ATC = atc
    disp.llm_id = model

    seen = set()
    refs = []
    for it in drug_pubmed:
        for art in it.get("articles", []):
            pmid = art.get("pubmed")
            if pmid and pmid in seen:
                continue
            if pmid:
                seen.add(pmid)
            refs.append(art)

    out = disp.model_dump()
    out["references"] = refs
    with open(filename, "w", encoding="utf-8") as f:
        json.dump([out], f, indent=4)                # single-element list keeps it iterable
    print(f"[v2] wrote {filename}: {len(disp.routes)} route(s), "
          f"nC={disp.number_of_compartments} Cl={disp.clearance} Vd={disp.volume_of_distribution}")


def extract_info_v2_for_model(x_drugs, model=DEFAULT_LLM, host=SELECTED_HOST):
    """Run the PubMed-enriched PK extraction for each drug, skipping done/failed ones."""
    out_dir = f"Drugs_v2510_{model_dir(model)}"
    os.makedirs(out_dir, exist_ok=True)
    for a_drug in x_drugs:
        atc = a_drug["atc"]
        filename = os.path.join(out_dir, f"{atc}.json")
        if os.path.isfile(filename):
            print(f"{filename} exists, skipping")
            continue
        try:
            syn = extract_synonyms(atc, model, host)
            if not syn.get("synonyms") and not syn.get("routes"):
                raise ValueError(f"no usable synonyms/routes: {syn!r}")
            enriched = add_prompt_to_struct(extract_pubmed(syn))
            extract_info_drugs_pubmed(enriched, model, host)
        except Exception as e:
            print(f"[skip {atc}] {type(e).__name__}: {e}")
            continue
