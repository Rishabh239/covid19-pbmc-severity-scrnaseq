#!/usr/bin/env python
"""Post-review sensitivity and non-monocyte negative-control lineage checks.

Computes all 24 contrasts summarized in Table 3 of the manuscript:
- GSE161918 CD14 classical monocytes: DSM_high vs DSM_low (15 vs 15),
  DSM_high(+3 Critical lacking DSM) vs DSM_low (18 vs 15),
  Severe/Critical vs Healthy (30 vs 13)
- GSE161918 NK_CD16hi negative control: DSM_high vs DSM_low (15 vs 14, >=50 cells/donor)
- GSE150728 CD14 Monocytes: Vent vs NonVent (4 vs 3), COVID-19 vs Healthy (7 vs 6)
- GSE150728 B cells negative control: COVID-19 vs Healthy (5 vs 6, >=30 cells/donor)
- GSE155673 CD14 Monocytes: Severe vs Healthy (4 vs 5)

Preregistration DOI: https://doi.org/10.5281/zenodo.25512782
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO))

from src.differential_state import aggregate_counts
from src.replication_stats import (
    H1_MHC_II,
    H2_ALARMINS,
    HYPOTHESIS_DIRECTIONS,
    holm_bonferroni,
    one_sided_hypothesis_test,
    score_donor_modules,
)

REP = REPO / "results" / "replication"
OUT_CSV = REP / "sensitivity_and_negctrl_summary.csv"


def deseq2_sizefactor_log2(counts_df: pd.DataFrame) -> pd.DataFrame:
    mat = counts_df.to_numpy(dtype=np.float64)
    pos_mask = np.all(mat > 0, axis=1)
    sub = mat[pos_mask] if pos_mask.sum() >= 50 else (mat + 1.0)
    log_gm = np.mean(np.log(sub), axis=1, keepdims=True)
    ratios = np.exp(np.log(sub) - log_gm)
    sf = np.median(ratios, axis=0)
    sf = np.where(sf > 0, sf, 1.0)
    return pd.DataFrame(np.log2(mat / sf[None, :] + 1.0), index=counts_df.index, columns=counts_df.columns)


def make_symbol_matrix_from_raw(adata: ad.AnnData) -> tuple[sp.csr_matrix, list[str]]:
    X = adata.raw.X if adata.raw is not None else adata.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    var_df = adata.raw.var if adata.raw is not None else adata.var
    symbols = var_df["feature_name"].astype(str).tolist() if "feature_name" in var_df.columns else var_df.index.astype(str).tolist()
    seen: dict[str, int] = {}
    unique_syms: list[str] = []
    for s in symbols:
        if s not in seen:
            seen[s] = 0
            unique_syms.append(s)
        else:
            seen[s] += 1
            unique_syms.append(f"{s}-{seen[s]}")
    return X, unique_syms


def run_contrast(
    norm_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    ids: list[str],
    group_col: str,
    test_lvl: str,
    ref_lvl: str,
    cohort_lineage: str,
    contrast_label: str,
    gene_sets: dict[str, list[str]],
) -> list[dict]:
    scores, cov = score_donor_modules(norm_df[ids], gene_sets)
    df = meta_df.loc[ids].join(scores, how="inner")
    rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        res = one_sided_hypothesis_test(
            df.loc[df[group_col] == test_lvl, h_name],
            df.loc[df[group_col] == ref_lvl, h_name],
            direction=direction,
        )
        rows.append({
            "cohort_lineage": cohort_lineage,
            "contrast": contrast_label,
            "hypothesis": h_name,
            "direction": direction,
            **cov[h_name],
            **res,
        })
    p_holm = holm_bonferroni([r["p_one_sided"] for r in rows])
    for r, ph in zip(rows, p_holm):
        r["p_holm"] = ph
        r["replicated_holm_005"] = bool(ph < 0.05)
    return rows


def main() -> None:
    h3_genes = [ln.strip() for ln in (REP / "GSE155673" / "h3_hallmark_ifna_genes.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    gene_sets = {"H1_MHC_II": list(H1_MHC_II), "H2_ALARMINS": list(H2_ALARMINS), "H3_IFN_ALPHA": h3_genes}

    all_rows: list[dict] = []

    # GSE161918 CD14 classical monocytes
    pb161 = pd.read_csv(REP / "GSE161918" / "cd14_mono_pseudobulk_counts.csv", index_col=0)
    meta161 = pd.read_csv(REP / "GSE161918" / "cohort_metadata.csv", index_col=0)
    meta161["dsm_group"] = meta161["dsm_group"].fillna("NA").astype(str)
    meta161["dsm_18v15"] = np.where(
        (meta161["dsm_group"] == "NA") & (meta161["native_severity"] == "Critical"),
        "DSM_high",
        meta161["dsm_group"],
    )
    norm161 = deseq2_sizefactor_log2(pb161)
    elig161 = [d for d in pb161.columns if d in meta161.index]
    dsm15 = [d for d in elig161 if meta161.loc[d, "dsm_group"] in ("DSM_high", "DSM_low")]
    dsm18 = [d for d in elig161 if meta161.loc[d, "dsm_18v15"] in ("DSM_high", "DSM_low")]
    sev161 = [d for d in elig161 if meta161.loc[d, "mapped_group"] == "severe"]
    hc161 = [d for d in elig161 if meta161.loc[d, "mapped_group"] == "healthy"]

    all_rows.extend(run_contrast(norm161, meta161, dsm15, "dsm_group", "DSM_high", "DSM_low", "GSE161918 CD14", "DSM_high_vs_DSM_low_15v15", gene_sets))
    all_rows.extend(run_contrast(norm161, meta161, dsm18, "dsm_18v15", "DSM_high", "DSM_low", "GSE161918 CD14", "DSM_high_plus3Crit_vs_DSM_low_18v15", gene_sets))

    # GSE161918 NK_CD16hi negative control (>=50 cells/donor)
    a161 = ad.read_h5ad(REPO / "data" / "GSE161918" / "liu2021_innate.h5ad")
    sub_nk = a161[a161.obs["author_cell_type"].astype(str) == "NK_CD16hi"].copy()
    tp_rank = {"T0": 0, "T1": 1, "T2": 2, "T3": 3, "HC": 0}
    sub_nk.obs["_tp_rank"] = sub_nk.obs["timepoint"].astype(str).map(tp_rank).fillna(99).astype(int)
    sub_nk.obs["donor_id"] = sub_nk.obs["donor_id"].astype(str)
    earliest_tp = sub_nk.obs.groupby("donor_id")["_tp_rank"].min().to_dict()
    sub_nk = sub_nk[[earliest_tp[d] == r for d, r in zip(sub_nk.obs["donor_id"], sub_nk.obs["_tp_rank"])]].copy()
    sub_nk.obs["cell_type_fixed"] = "NK_CD16hi"
    sub_nk.obs["sev_c"] = sub_nk.obs["severity"].astype(str).replace({"": "HC", "nan": "HC"})
    X_nk, gn_nk = make_symbol_matrix_from_raw(sub_nk)
    pb_nk, _ = aggregate_counts(X_nk, sub_nk.obs, gn_nk, sample_key="donor_id", celltype_key="cell_type_fixed", condition_key="sev_c", min_cells=50)
    pb_nk.columns = [c.split("|", 1)[0] for c in pb_nk.columns]
    pb_nk = pb_nk.loc[pb_nk.mean(axis=1) >= 1.0].copy()
    norm_nk = deseq2_sizefactor_log2(pb_nk)
    elig_nk = [d for d in pb_nk.columns if d in meta161.index and meta161.loc[d, "dsm_group"] in ("DSM_high", "DSM_low")]
    all_rows.extend(run_contrast(norm_nk, meta161, elig_nk, "dsm_group", "DSM_high", "DSM_low", "GSE161918 NK_CD16hi", "DSM_high_vs_DSM_low_15v14", gene_sets))

    # GSE150728 CD14 Monocytes
    pb150 = pd.read_csv(REP / "GSE150728" / "cd14_mono_pseudobulk_counts.csv", index_col=0)
    meta150 = pd.read_csv(REP / "GSE150728" / "cohort_metadata.csv", index_col=0)
    meta150["disease_grp"] = np.where(meta150["ventilated"] == "Healthy", "Healthy", "COVID")
    norm150 = deseq2_sizefactor_log2(pb150)
    elig150 = [d for d in pb150.columns if d in meta150.index]
    vent_ids = [d for d in elig150 if meta150.loc[d, "ventilated"] == "Vent"]
    nonvent_ids = [d for d in elig150 if meta150.loc[d, "ventilated"] == "NonVent"]
    hc150_ids = [d for d in elig150 if meta150.loc[d, "ventilated"] == "Healthy"]

    all_rows.extend(run_contrast(norm150, meta150, vent_ids + nonvent_ids, "ventilated", "Vent", "NonVent", "GSE150728 CD14", "Vent_vs_NonVent_4v3", gene_sets))
    all_rows.extend(run_contrast(norm150, meta150, vent_ids + nonvent_ids + hc150_ids, "disease_grp", "COVID", "Healthy", "GSE150728 CD14", "COVID_vs_Healthy_7v6", gene_sets))

    # GSE150728 B cells negative control (>=30 cells/donor)
    a150 = ad.read_h5ad(REPO / "data" / "GSE150728" / "wilk2020_pbmc.h5ad")
    sub_b = a150[a150.obs["cell.type.fine"].astype(str) == "B"].copy()
    sub_b.obs["donor_id"] = sub_b.obs["Donor"].astype(str) if "Donor" in sub_b.obs.columns else sub_b.obs["donor_id"].astype(str)
    sub_b.obs["cell_type_fixed"] = "B"
    sub_b.obs["vent_c"] = sub_b.obs["Ventilated"].astype(str) if "Ventilated" in sub_b.obs.columns else sub_b.obs["disease"].astype(str)
    X_b, gn_b = make_symbol_matrix_from_raw(sub_b)
    pb_b, _ = aggregate_counts(X_b, sub_b.obs, gn_b, sample_key="donor_id", celltype_key="cell_type_fixed", condition_key="vent_c", min_cells=30)
    pb_b.columns = [c.split("|", 1)[0] for c in pb_b.columns]
    pb_b = pb_b.loc[pb_b.mean(axis=1) >= 1.0].copy()
    norm_b = deseq2_sizefactor_log2(pb_b)
    elig_b = [d for d in pb_b.columns if d in meta150.index]
    all_rows.extend(run_contrast(norm_b, meta150, elig_b, "disease_grp", "COVID", "Healthy", "GSE150728 B cells", "COVID_vs_Healthy_5v6", gene_sets))

    # GSE161918 Severe/Critical vs Healthy (30 vs 13)
    all_rows.extend(run_contrast(norm161, meta161, sev161 + hc161, "mapped_group", "severe", "healthy", "GSE161918 CD14", "Severe_Critical_vs_Healthy_30v13", gene_sets))

    # GSE155673 Severe vs Healthy (4 vs 5)
    pb155 = pd.read_csv(REP / "GSE155673" / "cd14_mono_pseudobulk_counts.csv", index_col=0)
    meta155 = pd.read_csv(REP / "GSE155673" / "cohort_metadata.csv", index_col=0)
    norm155 = deseq2_sizefactor_log2(pb155)
    elig155 = [d for d in pb155.columns if d in meta155.index]
    sev155 = [d for d in elig155 if meta155.loc[d, "condition"] == "severe"]
    hc155 = [d for d in elig155 if meta155.loc[d, "condition"] == "healthy"]
    all_rows.extend(run_contrast(norm155, meta155, sev155 + hc155, "condition", "severe", "healthy", "GSE155673 CD14", "Severe_vs_Healthy_4v5", gene_sets))

    out_df = pd.DataFrame(all_rows)
    out_df.to_csv(OUT_CSV, index=False)
    print(f"Wrote {len(out_df)} rows to {OUT_CSV}")


if __name__ == "__main__":
    main()
