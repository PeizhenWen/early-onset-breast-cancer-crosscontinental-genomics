#!/usr/bin/env python3
"""
Step-0 Live Data Audit Probe for Article 44 (B23):
Probes exact schemas, clinical attributes, molecular profiles, and live counts for:
- pan_origimed_2020 (Breast subset), brca_fuscc_2020, brca_smc_2018
- brca_tcga_pan_can_atlas_2018 (GENETIC_ANCESTRY_LABEL & RACE), msk_chord_2024 (RACE & AGE)
- brca_aurora_2023 (DEM_RACE & MSK-site exclusion), brca_mbcproject_2022 (RACE_CATEGORY)
- NCBI GEO GSE20685 (Taiwan N=327)
- NCI PDC GraphQL PDC000461 (Taiwan Academia Sinica) & PDC000120 (CPTAC Western Breast)
- WHO GHO DEVICES23 & World Bank API v2 female age structure
"""

import json
import urllib.parse
import requests

CBIO = "https://www.cbioportal.org/api"
S = requests.Session()
S.headers.update({"User-Agent": "B23-Step0-Audit/1.0"})


def probe_cbio(study_id: str):
    r_st = S.get(f"{CBIO}/studies/{study_id}", timeout=30)
    st = r_st.json() if r_st.ok else {}
    r_ca = S.get(f"{CBIO}/studies/{study_id}/clinical-attributes?pageSize=200", timeout=30)
    attrs = [a["clinicalAttributeId"] for a in r_ca.json()] if r_ca.ok else []
    r_mp = S.get(f"{CBIO}/studies/{study_id}/molecular-profiles", timeout=30)
    mps = [(m["molecularProfileId"], m["molecularAlterationType"]) for m in r_mp.json()] if r_mp.ok else []
    print(f"\n[cBioPortal] {study_id}: samples={st.get('allSampleCount')} | name={st.get('name')}")
    interesting = [a for a in attrs if any(k in a.upper() for k in ("AGE", "RACE", "ETHN", "ANCEST", "ER", "PR", "HER2", "PAM50", "SUBTYPE", "STAGE", "PURT", "PURIT", "MENOP", "OS_", "DFS", "RFS", "CANCER_TYPE", "SITE", "INST"))]
    print("  Key clinical attrs:", interesting[:35])
    print("  Molecular profiles:", mps[:8])


def probe_geo_gse20685():
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE20nnn/GSE20685/matrix/GSE20685_series_matrix.txt.gz"
    r = S.head(url, timeout=30)
    print(f"\n[GEO GSE20685] HEAD status={r.status_code}, content-length={r.headers.get('Content-Length')}")


def probe_pdc(pdc_id: str):
    q = """
    query($id: String!) {
      study(pdc_study_id: $id) {
        pdc_study_id
        submitter_id_name
        cases_count
        aliquots_count
      }
      clinicalPerStudy(pdc_study_id: $id, acceptDUA: true) {
        case_submitter_id
        age_at_diagnosis
        ethnicity
        race
        gender
        primary_diagnosis
        tumor_stage
        vital_status
      }
    }
    """
    r = S.post("https://pdc.cancer.gov/graphql", json={"query": q, "variables": {"id": pdc_id}}, timeout=45)
    print(f"\n[NCI PDC] {pdc_id}: HTTP {r.status_code}")
    if r.ok:
        d = r.json().get("data", {})
        print("  study:", d.get("study"))
        clin = d.get("clinicalPerStudy") or []
        print(f"  clinical rows={len(clin)}, sample0={clin[0] if clin else None}")
    else:
        print("  err:", r.text[:300])


def probe_who_wb():
    r_who = S.get("https://ghoapi.azureedge.net/api/DEVICES23", timeout=30)
    vals = r_who.json().get("value", []) if r_who.ok else []
    target_iso = {"CHN", "KOR", "SWE", "GBR", "CAN", "FRA", "USA", "ZAF", "NGA"}
    hits = [v for v in vals if v.get("SpatialDim") in target_iso]
    print(f"\n[WHO GHO DEVICES23] total_rows={len(vals)}, target_country_rows={len(hits)}")
    by_iso = {}
    for v in hits:
        iso = v["SpatialDim"]
        yr = v.get("TimeDim", 0)
        if iso not in by_iso or yr > by_iso[iso][0]:
            by_iso[iso] = (yr, v.get("NumericValue"))
    print("  Latest mammography units / 1M females:", by_iso)

    r_wb = S.get("https://api.worldbank.org/v2/country/CHN;KOR;SWE;GBR;CAN;FRA;USA;ZAF;NGA/indicator/SP.POP.3539.FE.5Y?date=2023&format=json&per_page=50", timeout=30)
    print(f"\n[World Bank API v2] HTTP {r_wb.status_code}")
    if r_wb.ok:
        arr = r_wb.json()
        if isinstance(arr, list) and len(arr) > 1:
            print("  Sample 35-39F % share (2023):", [(x["countryiso3code"], round(x["value"], 2) if x["value"] else None) for x in arr[1]])


if __name__ == "__main__":
    for sid in [
        "pan_origimed_2020",
        "brca_fuscc_2020",
        "brca_smc_2018",
        "brca_tcga_pan_can_atlas_2018",
        "msk_chord_2024",
        "brca_aurora_2023",
        "brca_mbcproject_2022",
    ]:
        probe_cbio(sid)
    probe_geo_gse20685()
    probe_pdc("PDC000461")
    probe_pdc("PDC000120")
    probe_who_wb()
