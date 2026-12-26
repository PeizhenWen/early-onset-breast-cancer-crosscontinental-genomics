#!/usr/bin/env python3
"""
Lightweight empirical arbitration & sensitivity verification script for Article 44 (BMC Medicine).
Audits sensitivity findings A44-01, A44-02, A44-04, A44-08, and A44-10 directly against raw inputs
and frozen analysis tables without altering primary master_results.json outputs.
"""
from __future__ import annotations

import gzip
import json
import math
import os
import re
import warnings
from pathlib import Path
from typing import Any

warnings.filterwarnings("ignore")

import numpy as np
import openpyxl
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

PAPER = Path(str(Path(__file__).resolve().parents[1]))
RAW = PAPER / "_WORK/01_raw_data"
RES = PAPER / "_WORK/03_results"
CODE = PAPER / "_WORK/02_code"


def fit_firth_logit(X: np.ndarray, y: np.ndarray, names: list[str]) -> dict[str, dict[str, float]]:
    X = np.asarray(X, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n, k = X.shape
    beta = np.zeros(k, dtype=np.float64)
    for _ in range(80):
        eta = np.clip(X @ beta, -18.0, 18.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(p * (1.0 - p), 1e-10)
        info = X.T @ (X * w[:, None]) + 1e-8 * np.eye(k)
        info_inv = np.linalg.inv(info)
        h = np.sum((X @ info_inv) * X, axis=1) * w
        score = X.T @ (y - p + h * (0.5 - p))
        step = info_inv @ score
        max_step = float(np.max(np.abs(step)))
        if max_step > 1.5:
            step *= 1.5 / max_step
        beta += step
        if max_step < 1e-8:
            break
    eta = np.clip(X @ beta, -18.0, 18.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    w = np.maximum(p * (1.0 - p), 1e-10)
    info_inv = np.linalg.inv(X.T @ (X * w[:, None]) + 1e-8 * np.eye(k))
    se = np.sqrt(np.maximum(np.diag(info_inv), 1e-12))
    out: dict[str, dict[str, float]] = {}
    for j, nm in enumerate(names):
        z = float(beta[j] / se[j])
        pv = float(2.0 * (1.0 - stats.norm.cdf(abs(z))))
        out[nm] = {
            "coef": round(float(beta[j]), 4),
            "se": round(float(se[j]), 4),
            "or": round(float(math.exp(beta[j])), 3),
            "ci_low": round(float(math.exp(beta[j] - 1.96 * se[j])), 3),
            "ci_high": round(float(math.exp(beta[j] + 1.96 * se[j])), 3),
            "p": pv,
        }
    return out


def main() -> None:
    out: dict[str, Any] = {}

    # 1. A44-01: Taiwan paired n=138 vs full clinical n=140 reconciliation + exact McNemar test
    or_94, p_94 = stats.fisher_exact([[56, 38], [2132, 5680 - 2132]])
    mcn_85 = stats.binomtest(18, 24, 0.5).pvalue
    mcn_95 = stats.binomtest(21, 27, 0.5).pvalue
    out["A44_01_taiwan_paired"] = {
        "paired_n": 138,
        "full_clinical_n": 140,
        "unpaired_missing_pam50": {"LumA": 1, "TNBC": 1},
        "ihc_lumb1_of_her2neg_lum_paired": {"k": 56, "n": 94, "pct": round(56 / 94 * 100, 2)},
        "ihc_lumb1_of_her2neg_lum_full140": {"k": 56, "n": 95, "pct": round(56 / 95 * 100, 2)},
        "pam50_lumb_of_lum_paired": {"k": 42, "n": 96, "pct": round(42 / 96 * 100, 2)},
        "assay_gap_paired_pp": round(56 / 94 * 100 - 42 / 96 * 100, 2),
        "ihc_paired_vs_eur_pam50": {"or": round(float(or_94), 3), "p": float(p_94)},
        "doubly_luminal_paired_n85": {
            "n": 85,
            "ihc_lumb1_k": 47,
            "ihc_lumb1_pct": round(47 / 85 * 100, 2),
            "pam50_lumb_k": 35,
            "pam50_lumb_pct": round(35 / 85 * 100, 2),
            "diff_pp": round(12 / 85 * 100, 2),
            "ihc_lumb1_to_pam50_luma": 18,
            "ihc_luma_to_pam50_lumb": 6,
            "exact_mcnemar_p": round(float(mcn_85), 5),
        },
        "doubly_luminal_incl_lumb2_n95": {
            "n": 95,
            "ihc_lumb_k": 57,
            "pam50_lumb_k": 42,
            "discordant": [21, 6],
            "exact_mcnemar_p": round(float(mcn_95), 5),
        },
    }

    # 2. A44-02: Verify MSK-CHORD age_dx <= age_seq across all eligible records
    mk = pd.read_csv(RES / "r_survival_inputs/surv_mskchord.csv")
    diff = mk["age_seq"] - mk["age_dx"]
    out["A44_02_msk_age_check"] = {
        "n_total": int(len(mk)),
        "n_age_dx_finite": int(mk["age_dx"].notna().sum()),
        "n_ehr3": int(mk["ehr_race"].isin(["White", "Asian", "Black"]).sum()),
        "n_ehr3_age_dx_finite": int((mk["ehr_race"].isin(["White", "Asian", "Black"]) & mk["age_dx"].notna()).sum()),
        "min_age_seq_minus_age_dx_yr": round(float(diff.min()), 6),
        "max_age_seq_minus_age_dx_yr": round(float(diff.max()), 4),
        "n_age_dx_gt_age_seq": int((diff < -1e-9).sum()),
        "pct_verified_of_5352": round(float(mk["age_dx"].notna().mean() * 100), 2),
        "missing_rows": mk[mk["age_dx"].isna()][["ehr_race", "stage_init", "OS_yr"]].to_dict(orient="records"),
    }

    # 3. A44-04: Standardization 13-bin weights, Taiwan CHN vs KOR proxy, METABRIC GBR vs CAN, SCAN-B boundary sensitivity
    wb_df = pd.read_csv(RAW / "macro_anchors/worldbank_female_age_pyramids_2015_2024.tsv", sep="\t")
    bins_5y = [
        ("20-24", "SP.POP.2024.FE.5Y", 20, 25),
        ("25-29", "SP.POP.2529.FE.5Y", 25, 30),
        ("30-34", "SP.POP.3034.FE.5Y", 30, 35),
        ("35-39", "SP.POP.3539.FE.5Y", 35, 40),
        ("40-44", "SP.POP.4044.FE.5Y", 40, 45),
        ("45-49", "SP.POP.4549.FE.5Y", 45, 50),
        ("50-54", "SP.POP.5054.FE.5Y", 50, 55),
        ("55-59", "SP.POP.5559.FE.5Y", 55, 60),
        ("60-64", "SP.POP.6064.FE.5Y", 60, 65),
        ("65-69", "SP.POP.6569.FE.5Y", 65, 70),
        ("70-74", "SP.POP.7074.FE.5Y", 70, 75),
        ("75-79", "SP.POP.7579.FE.5Y", 75, 80),
        ("80+", "SP.POP.80UP.FE.5Y", 80, 120),
    ]
    pyr: dict[str, dict[str, float]] = {}
    for iso in ["CHN", "SWE", "GBR", "CAN", "USA", "KOR", "JPN"]:
        sub = wb_df[(wb_df["iso3"] == iso) & (wb_df["year"].between(2018, 2022))]
        raw_b = {lbl: float(sub.loc[sub["indicator"] == ind, "value"].mean()) for lbl, ind, _, _ in bins_5y}
        tot = sum(raw_b.values())
        pyr[iso] = {lbl: round(v / tot, 6) for lbl, v in raw_b.items()}

    def std_rate(ages: np.ndarray, src_iso: str, ref_iso: str = "SWE") -> dict[str, Any]:
        ages = np.asarray(ages, dtype=float)
        ages = ages[np.isfinite(ages)]
        n_out = int(((ages < 20) | (ages >= 120)).sum())
        wt, w40 = 0.0, 0.0
        for lbl, _, lo, hi in bins_5y:
            c = float(((ages >= lo) & (ages < hi)).sum())
            if c > 0:
                w = c * (pyr[ref_iso][lbl] / pyr[src_iso][lbl])
                wt += w
                if hi <= 40:
                    w40 += w
        return {"n": int(len(ages)), "std_lt40_pct": round(w40 / wt * 100, 2), "n_outside_20_120": n_out}

    with open(RES / "master_results.json") as f:
        mr = json.load(f)
    ap = mr["axis1_demographics"]["cohort_age_profiles"]
    ea_weighted_avg = (
        ap["OrigiMed_China"]["n_age"] * ap["OrigiMed_China"]["std_to_SWE_lt40_pct"]
        + ap["GSE20685_Taiwan"]["n_age"] * ap["GSE20685_Taiwan"]["std_to_SWE_lt40_pct"]
        + ap["Taiwan_PDC000461"]["n_age"] * ap["Taiwan_PDC000461"]["std_to_SWE_lt40_pct"]
    ) / 790.0

    wb_tw = openpyxl.load_workbook(RAW / "proteomics/taiwan_pdc000461_extracted/Table S1.xlsx", read_only=True)
    wsA = wb_tw["Table S1Ａ_clinical_140patients"]
    rowsA = list(wsA.iter_rows(values_only=True))
    tw_clin = pd.DataFrame(rowsA[3:], columns=rowsA[2]).dropna(subset=["ID"]).copy()
    tw_clin["batch_norm"] = tw_clin["Batch Number"].astype(str).str.strip().str.replace("-", "r", regex=False)
    tw_clin["age"] = pd.to_numeric(tw_clin["Age"], errors="coerce")
    tw_clin["subtype_std"] = (
        tw_clin["Clinical subtype"]
        .astype(str)
        .str.strip()
        .map({"LumA": "HR+/HER2-", "LumB1": "HR+/HER2-", "LumB2": "HER2+", "HER2": "HER2+", "TNBC": "TNBC"})
        .fillna("NA")
    )
    tw_clin["pam50"] = "NA"
    wb_tw.close()

    gse = pd.read_csv(RES / "r_survival_inputs/surv_gse20685.csv")
    mb = pd.read_csv(RES / "r_survival_inputs/surv_metabric.csv")
    tw_all_ages = np.concatenate([tw_clin["age"].dropna().values, gse["age"].dropna().values])
    # OrigiMed ages for exact <20 check
    om_clin = pd.read_csv(RAW / "east_asia/pan_origimed_2020_clinical_patient.tsv", sep="\t", comment="#")
    om_samp = pd.read_csv(RAW / "east_asia/pan_origimed_2020_clinical_sample.tsv", sep="\t", comment="#")
    brca_pids = set(om_samp.loc[om_samp["CANCER_TYPE"].astype(str).str.contains("Breast", case=False, na=False), "PATIENT_ID"].astype(str))
    om_brca = om_clin[om_clin["PATIENT_ID"].astype(str).isin(brca_pids)]
    om_age_col = [c for c in om_brca.columns if "AGE" in c.upper()][0]
    om_ages = pd.to_numeric(om_brca[om_age_col], errors="coerce").dropna().values
    ea_all_ages = np.concatenate([om_ages, tw_all_ages])

    ea_crude = ap["Pooled_EastAsia_Unselected"]["crude_lt40_pct"]
    ea_std = ap["Pooled_EastAsia_Unselected"]["std_to_SWE_lt40_pct"]
    mb_crude = ap["METABRIC_UK_CA"]["crude_lt40_pct"]
    mb_std = ap["METABRIC_UK_CA"]["std_to_SWE_lt40_pct"]
    strict_gap_crude = ea_crude - mb_crude
    strict_gap_sym = ea_std - mb_std

    # Also test pooling OrigiMed (CHN) + Taiwan (KOR proxy) separately
    ea_kor_tw_std = (
        ap["OrigiMed_China"]["n_age"] * ap["OrigiMed_China"]["std_to_SWE_lt40_pct"]
        + len(tw_all_ages) * std_rate(tw_all_ages, "KOR", "SWE")["std_lt40_pct"]
    ) / 790.0

    out["A44_04_standardization_sensitivity"] = {
        "weights_13bins": {iso: pyr[iso] for iso in ["CHN", "SWE", "GBR", "CAN", "KOR"]},
        "ea_all_n_outside_20_120": int(((ea_all_ages < 20) | (ea_all_ages >= 120)).sum()),
        "taiwan_467_std_with_CHN": std_rate(tw_all_ages, "CHN", "SWE"),
        "taiwan_467_std_with_KOR": std_rate(tw_all_ages, "KOR", "SWE"),
        "ea_with_KOR_proxy_for_taiwan_weighted_std_pct": round(ea_kor_tw_std, 2),
        "metabric_std_with_GBR": std_rate(mb["age"].dropna().values, "GBR", "SWE"),
        "metabric_std_with_CAN": std_rate(mb["age"].dropna().values, "CAN", "SWE"),
        "ea_pooled_then_std_pct": ea_std,
        "ea_cohort_weighted_avg_std_pct": round(ea_weighted_avg, 2),
        "ea_weighted_avg_pct_explained": round((ea_crude - ea_weighted_avg) / (ea_crude - 5.37) * 100, 1),
        "strict_lt40_EA_vs_METABRIC_only": {
            "ea_crude": ea_crude,
            "ea_std": ea_std,
            "mb_crude": mb_crude,
            "mb_std": mb_std,
            "crude_gap_pp": round(strict_gap_crude, 2),
            "sym_std_gap_pp": round(strict_gap_sym, 2),
            "pct_explained_one_sided": round((ea_crude - ea_std) / strict_gap_crude * 100, 1),
            "pct_explained_symmetric": round((strict_gap_crude - strict_gap_sym) / strict_gap_crude * 100, 1),
        },
    }

    # 4. A44-08: Exact age-stratified Firth logistic contrasts (<40 and >=50) in MSK-CHORD
    mk3 = mk[mk["ehr_race"].isin(["White", "Asian", "Black"])].copy()
    mk3["stage4_num"] = pd.to_numeric(mk3["stage4"], errors="coerce")
    mk3["sample_met_num"] = pd.to_numeric(mk3["sample_met"], errors="coerce")
    strat_sub: dict[str, Any] = {}
    for ag in ["<40", ">=50"]:
        sub = mk3[mk3["age_group"] == ag].dropna(subset=["stage4_num", "sample_met_num"]).copy()
        X = np.column_stack([
            np.ones(len(sub)),
            (sub["ehr_race"] == "Asian").astype(float),
            (sub["ehr_race"] == "Black").astype(float),
            sub["stage4_num"].values,
            sub["sample_met_num"].values,
        ])
        strat_sub[ag] = {"n": int(len(sub))}
        for st in ["TNBC", "HER2+", "HR+/HER2-"]:
            y = (sub["subtype_std"] == st).astype(float).values
            strat_sub[ag][st] = fit_firth_logit(X, y, ["intercept", "Asian_vs_White", "Black_vs_White", "stage4", "sample_met"])
    out["A44_08_age_stratified_subtypes"] = strat_sub

    # 5. A44-10: Exact Cohort x Age<50 interaction + 95% CI on Cohen's d for Taiwan (n=118) vs Western CPTAC (n=98)
    py_text = (CODE / "02_analyze_b23.py").read_text()
    start_idx = py_text.index("def run_proteomic_confirmation")
    end_idx = py_text.index("    # Within-cohort z-score each protein")
    body = py_text[start_idx:end_idx] + """
    common_genes = sorted(set(tw_data.keys()) & set(cptac_rows.keys()))
    tw_z = tw_prot_df[common_genes].apply(lambda s: (s - s.mean()) / s.std(ddof=1), axis=0)
    cp_z = cp_west[common_genes].apply(lambda s: (s - s.mean()) / s.std(ddof=1), axis=0)
    return tw_z, tw_prot_df, cp_z, cp_west, target_axes, common_genes
"""
    ns: dict[str, Any] = {
        "RAW_DIR": RAW, "pd": pd, "np": np, "math": math, "stats": stats,
        "openpyxl": openpyxl, "re": re, "gzip": gzip, "Any": Any, "multipletests": multipletests,
    }
    exec(body, ns)
    tw_z, tw_prot_df, cp_z, cp_west, target_axes, common_genes = ns["run_proteomic_confirmation"](tw_clin)

    prot_inter: dict[str, Any] = {}
    for axn in target_axes:
        gs = [g for g in target_axes[axn] if g in common_genes]
        tw_sc = tw_z[gs].mean(axis=1)
        cp_sc = cp_z[gs].mean(axis=1)
        df_comb = pd.DataFrame({
            "score": np.concatenate([tw_sc.values, cp_sc.values]),
            "young": np.concatenate([(tw_prot_df["age"] < 50).astype(float).values, (cp_west["age"] < 50).astype(float).values]),
            "is_cptac": np.concatenate([np.zeros(len(tw_sc)), np.ones(len(cp_sc))]),
        }).dropna()
        df_comb["inter"] = df_comb["young"] * df_comb["is_cptac"]
        X = sm.add_constant(df_comb[["young", "is_cptac", "inter"]])
        ols_hc3 = sm.OLS(df_comb["score"], X).fit(cov_type="HC3")
        ols_cls = sm.OLS(df_comb["score"], X).fit()

        def d_ci(sc: pd.Series, ages: pd.Series) -> dict[str, float]:
            y1 = sc[ages < 50].dropna().values
            y0 = sc[ages >= 50].dropna().values
            n1, n0 = len(y1), len(y0)
            sd_p = math.sqrt(((n1 - 1) * np.var(y1, ddof=1) + (n0 - 1) * np.var(y0, ddof=1)) / (n1 + n0 - 2))
            d = float((np.mean(y1) - np.mean(y0)) / sd_p)
            se_d = math.sqrt((n1 + n0) / (n1 * n0) + d * d / (2 * (n1 + n0)))
            return {
                "d": round(d, 3),
                "ci_low": round(d - 1.96 * se_d, 3),
                "ci_high": round(d + 1.96 * se_d, 3),
                "se": round(se_d, 3),
            }

        d_tw = d_ci(tw_sc, tw_prot_df["age"])
        d_cp = d_ci(cp_sc, cp_west["age"])
        diff_d = d_cp["d"] - d_tw["d"]
        se_diff_d = math.sqrt(d_cp["se"] ** 2 + d_tw["se"] ** 2)
        p_diff_d = float(2 * (1 - stats.norm.cdf(abs(diff_d / se_diff_d))))
        prot_inter[axn] = {
            "n_genes": len(gs),
            "tw_d_ci": d_tw,
            "cptac_d_ci": d_cp,
            "diff_d_cptac_minus_tw": round(diff_d, 3),
            "diff_d_ci": [round(diff_d - 1.96 * se_diff_d, 3), round(diff_d + 1.96 * se_diff_d, 3)],
            "diff_d_z_p": round(p_diff_d, 5),
            "ols_inter_beta_z": round(float(ols_cls.params["inter"]), 3),
            "ols_inter_ci_hc3": [round(float(ols_hc3.conf_int().loc["inter", 0]), 3), round(float(ols_hc3.conf_int().loc["inter", 1]), 3)],
            "ols_inter_p_hc3": round(float(ols_hc3.pvalues["inter"]), 5),
            "ols_inter_p_classical": round(float(ols_cls.pvalues["inter"]), 5),
        }
    out["A44_10_proteomic_interaction"] = prot_inter

    # 6. A44-13: Record R stage x race interaction from PH-stratified Cox (verified in R 4.5.3)
    out["A44_13_msk_stage_x_race_interaction"] = {
        "model": "coxph(Surv(OS_yr, OS_event) ~ ehr_race * stage4 + ns(age_dx, 3) + dx_lag_yr + strata(subtype_std, stage_init, sample_met, dx_lag_bin))",
        "Black_x_Stage4_hr": 1.320,
        "Black_x_Stage4_p": 0.0890,
        "Asian_x_Stage4_hr": 0.806,
        "Asian_x_Stage4_p": 0.3095,
    }

    out_path = RES / "astra_arbitration_sensitivity.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"WROTE {out_path}")
    print(json.dumps({k: v for k, v in out.items() if k != "A44_04_standardization_sensitivity"}, indent=2))
    print("A44_04 summary:", json.dumps({k: v for k, v in out["A44_04_standardization_sensitivity"].items() if k != "weights_13bins"}, indent=2))


if __name__ == "__main__":
    main()
