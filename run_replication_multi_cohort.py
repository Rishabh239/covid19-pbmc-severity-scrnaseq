#!/usr/bin/env python
"""Multi-cohort confirmatory replication & random-effects meta-analysis.

Preregistration DOI: https://doi.org/10.5281/zenodo.25512782

Runs:
1. GSE161918 (Liu et al., Cell 2021 — Primary Replication Cohort #2, CELLxGENE Innate)
   - Uses earliest acute timepoint per donor (T0 preferred, else earliest T1..T3)
   - Primary contrast: Severe/Critical vs. Moderate (AND sensitivity check: DSM_high vs. DSM_low)
2. GSE150728 (Wilk et al., Nat Med 2020 — Secondary Cohort #3, CELLxGENE PBMC)
   - Strictly secondary contrasts: Ventilated vs. Non-Ventilated (if >=3/group) & COVID vs. Healthy
3. DerSimonian-Laird random-effects meta-analysis (I^2, Holm across H1-H3)
   - Pools strictly the primary confirmatory cohorts (GSE155673 + GSE161918)
   - Keeps exploratory discovery (GSE149689) and secondary GSE150728 strictly separate
4. Publication-grade 3-panel forest plot (figures/fig_rep_meta_forest.png)
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from src.differential_state import aggregate_counts, run_deseq2_for_celltype
from src.replication_stats import (
    H1_MHC_II,
    H2_ALARMINS,
    HYPOTHESIS_DIRECTIONS,
    covariate_sensitivity_ols,
    holm_bonferroni,
    one_sided_hypothesis_test,
    random_effects_meta,
    score_donor_modules,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger("rep_multi_cohort")

DATA_ROOT = REPO_ROOT / "data"
REP_ROOT = REPO_ROOT / "results" / "replication"
FIG_DIR = REPO_ROOT / "figures"

DOTPLOT_MARKERS = {
    "CD14 Mono": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN"],
    "CD16 Mono": ["FCGR3A", "MS4A7", "CDKN1C"],
    "DC": ["FCER1A", "CST3", "CLEC10A"],
    "pDC": ["LILRA4", "GZMB", "IL3RA"],
    "NK": ["GNLY", "NKG7", "KLRD1"],
    "T / B / Plt": ["CD3D", "MS4A1", "PPBP"],
}


def deseq2_sizefactor_log2(counts_df: pd.DataFrame) -> pd.DataFrame:
    mat = counts_df.to_numpy(dtype=np.float64)
    pos_mask = np.all(mat > 0, axis=1)
    sub = mat[pos_mask] if pos_mask.sum() >= 50 else (mat + 1.0)
    log_gm = np.mean(np.log(sub), axis=1, keepdims=True)
    ratios = np.exp(np.log(sub) - log_gm)
    sf = np.median(ratios, axis=0)
    sf = np.where(sf > 0, sf, 1.0)
    norm = mat / sf[None, :]
    return pd.DataFrame(np.log2(norm + 1.0), index=counts_df.index, columns=counts_df.columns)


def hedges_g_variance(g: float, n1: int, n2: int) -> float:
    return float((n1 + n2) / (n1 * n2) + (g ** 2) / (2.0 * (n1 + n2)))


def load_gene_sets() -> dict[str, list[str]]:
    h3_path = REP_ROOT / "GSE155673" / "h3_hallmark_ifna_genes.txt"
    h3_genes = [ln.strip() for ln in h3_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    logger.info("Loaded exact preregistered H3 gene set from GSE155673: %d genes", len(h3_genes))
    return {
        "H1_MHC_II": list(H1_MHC_II),
        "H2_ALARMINS": list(H2_ALARMINS),
        "H3_IFN_ALPHA": h3_genes,
    }


def make_symbol_matrix_from_raw(adata: ad.AnnData) -> tuple[sp.csr_matrix, list[str]]:
    X = adata.raw.X if adata.raw is not None else adata.X
    X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
    var_df = adata.raw.var if adata.raw is not None else adata.var
    symbols = var_df["feature_name"].astype(str).tolist() if "feature_name" in var_df.columns else var_df.index.astype(str).tolist()
    # Deduplicate symbols deterministically keeping first occurrence with max mean?
    # Fast deterministic unique mapping (matches AnnData var_names_make_unique)
    seen = {}
    unique_syms = []
    for s in symbols:
        if s not in seen:
            seen[s] = 0
            unique_syms.append(s)
        else:
            seen[s] += 1
            unique_syms.append(f"{s}-{seen[s]}")
    return X, unique_syms


def save_marker_dotplot(adata: ad.AnnData, groupby: str, out_path: Path, title: str) -> None:
    var_df = adata.raw.var if adata.raw is not None else adata.var
    sym_col = var_df["feature_name"].astype(str).values if "feature_name" in var_df.columns else var_df.index.astype(str).values
    sym_to_idx = {}
    for i, s in enumerate(sym_col):
        if s not in sym_to_idx:
            sym_to_idx[s] = i

    flat_markers = []
    group_dict = {}
    for grp, genes in DOTPLOT_MARKERS.items():
        keep = [g for g in genes if g in sym_to_idx]
        if keep:
            group_dict[grp] = keep
            flat_markers.extend(keep)

    idx_cols = [sym_to_idx[g] for g in flat_markers]
    X_plot = adata.X[:, idx_cols]
    X_plot = X_plot.toarray() if sp.issparse(X_plot) else np.asarray(X_plot)
    mini = ad.AnnData(
        X=X_plot,
        obs=adata.obs[[groupby]].copy(),
        var=pd.DataFrame(index=flat_markers),
    )
    sc.pl.dotplot(mini, var_names=group_dict, groupby=groupby, standard_scale="var", show=False)
    plt.gcf().suptitle(title, y=1.06, fontsize=10.5, fontweight="bold")
    plt.gcf().savefig(out_path, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close("all")
    logger.info("Saved marker dotplot: %s", out_path)


def run_gse161918(gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    out_dir = REP_ROOT / "GSE161918"
    out_dir.mkdir(parents=True, exist_ok=True)
    h5ad_path = DATA_ROOT / "GSE161918" / "liu2021_innate.h5ad"
    logger.info("=== Loading GSE161918 (%s) ===", h5ad_path.name)
    adata = ad.read_h5ad(h5ad_path)

    # Save marker verification dotplot across author cell types
    save_marker_dotplot(
        adata,
        groupby="author_cell_type",
        out_path=FIG_DIR / "fig_rep_gse161918_markers.png",
        title="GSE161918 (Liu et al. 2021) — Canonical Innate Lineage Markers",
    )

    # Filter to classical monocytes only
    mono = adata[adata.obs["author_cell_type"].astype(str) == "classical monocyte"].copy()
    logger.info("GSE161918 classical monocytes: %d cells", mono.n_obs)

    # Select earliest acute timepoint per donor (T0 < T1 < T2 < T3; HC for healthy)
    tp_rank = {"T0": 0, "T1": 1, "T2": 2, "T3": 3, "HC": 0}
    mono.obs["_tp_rank"] = mono.obs["timepoint"].astype(str).map(tp_rank).fillna(99).astype(int)
    mono.obs["donor_id"] = mono.obs["donor_id"].astype(str)
    mono.obs["severity_clean"] = mono.obs["severity"].astype(str).replace({"": "HC", "nan": "HC"})
    mono.obs["dsm_group_clean"] = mono.obs["dsm_severity_score_group"].astype(str).replace({"": "NA", "nan": "NA"})

    earliest_tp = mono.obs.groupby("donor_id")["_tp_rank"].min().to_dict()
    keep_mask = [earliest_tp[d] == r for d, r in zip(mono.obs["donor_id"], mono.obs["_tp_rank"])]
    mono = mono[keep_mask].copy()
    logger.info("After selecting earliest timepoint per donor: %d cells, %d donors", mono.n_obs, mono.obs["donor_id"].nunique())

    # Donor-level metadata table
    donor_counts = mono.obs.groupby("donor_id").size().rename("n_cd14_mono")
    meta_rows = []
    for did, grp in mono.obs.groupby("donor_id"):
        sev = str(grp["severity_clean"].mode().iloc[0])
        dsm = str(grp["dsm_group_clean"].mode().iloc[0])
        dsm_score = pd.to_numeric(grp["dsm_severity_score"], errors="coerce").median()
        age = pd.to_numeric(grp["age"], errors="coerce").median()
        dso = pd.to_numeric(grp["days_since_onset"], errors="coerce").median()
        sex = str(grp["sex"].mode().iloc[0])
        tp = str(grp["timepoint"].mode().iloc[0])
        outcome = str(grp["outcome"].mode().iloc[0])
        if sev in ("Critical", "Severe"):
            mapped = "severe"
        elif sev == "Moderate":
            mapped = "mild_or_mod"
        else:
            mapped = "healthy"
        meta_rows.append({
            "donor_id": did,
            "timepoint": tp,
            "native_severity": sev,
            "mapped_group": mapped,
            "dsm_group": dsm,
            "dsm_severity_score": dsm_score,
            "outcome": outcome,
            "age": age,
            "sex": sex,
            "days_since_onset": dso,
            "n_cd14_mono": int(donor_counts.loc[did]),
        })
    meta_df = pd.DataFrame(meta_rows).set_index("donor_id").sort_values(["mapped_group", "native_severity"])
    meta_df.to_csv(out_dir / "cohort_metadata.csv")
    meta_df[["timepoint", "native_severity", "mapped_group", "dsm_group", "n_cd14_mono"]].to_csv(out_dir / "cd14_mono_counts_per_donor.csv")
    logger.info("GSE161918 baseline donor counts by mapped_group:\n%s", meta_df.groupby(["mapped_group", "native_severity"]).size().to_string())
    logger.info("GSE161918 baseline donor counts by dsm_group:\n%s", meta_df.groupby("dsm_group").size().to_string())

    # Aggregate raw counts per donor
    X_raw, gene_names = make_symbol_matrix_from_raw(mono)
    mono.obs["cell_type_fixed"] = "CD14 Mono"
    pb_counts, pb_meta = aggregate_counts(
        X_raw,
        mono.obs,
        gene_names,
        sample_key="donor_id",
        celltype_key="cell_type_fixed",
        condition_key="severity_clean",
        min_cells=100,
    )
    pb_counts.columns = [c.split("|", 1)[0] for c in pb_counts.columns]
    pb_counts = pb_counts.loc[pb_counts.mean(axis=1) >= 1.0].copy()
    pb_counts.to_csv(out_dir / "cd14_mono_pseudobulk_counts.csv")
    norm_log_all = deseq2_sizefactor_log2(pb_counts)

    # Primary contrast 1: Severe/Critical vs Moderate (strict >=100 CD14 Mono)
    elig_ids = [d for d in pb_counts.columns if d in meta_df.index]
    sm_ids = [d for d in elig_ids if meta_df.loc[d, "mapped_group"] in ("severe", "mild_or_mod")]
    n_sev = sum(meta_df.loc[d, "mapped_group"] == "severe" for d in sm_ids)
    n_mod = sum(meta_df.loc[d, "mapped_group"] == "mild_or_mod" for d in sm_ids)
    logger.info("GSE161918 Severe/Critical vs Moderate (>=100 CD14 Mono): %d vs %d", n_sev, n_mod)

    # Always run DSM_high vs DSM_low as well (balanced, well-powered clinical severity split)
    dsm_ids = [d for d in elig_ids if meta_df.loc[d, "dsm_group"] in ("DSM_high", "DSM_low")]
    n_dsm_hi = sum(meta_df.loc[d, "dsm_group"] == "DSM_high" for d in dsm_ids)
    n_dsm_lo = sum(meta_df.loc[d, "dsm_group"] == "DSM_low" for d in dsm_ids)
    logger.info("GSE161918 DSM_high vs DSM_low (>=100 CD14 Mono): %d vs %d", n_dsm_hi, n_dsm_lo)

    def run_contrast(ids: list[str], group_col: str, test_lvl: str, ref_lvl: str, label: str) -> pd.DataFrame:
        scores, cov = score_donor_modules(norm_log_all[ids], gene_sets)
        df = meta_df.loc[ids].join(scores, how="inner")
        rows = []
        for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
            res = one_sided_hypothesis_test(
                df.loc[df[group_col] == test_lvl, h_name],
                df.loc[df[group_col] == ref_lvl, h_name],
                direction=direction,
            )
            rows.append({"cohort": "GSE161918", "contrast": label, "hypothesis": h_name, "direction": direction, **cov[h_name], **res})
        out = pd.DataFrame(rows)
        out["p_holm"] = holm_bonferroni(out["p_one_sided"].tolist())
        out["replicated_holm_005"] = out["p_holm"] < 0.05
        return out

    # Decide which contrast is primary based on >=3 donors/group rule (pre-specified!)
    if n_sev >= 3 and n_mod >= 3:
        conf_df = run_contrast(sm_ids, "mapped_group", "severe", "mild_or_mod", "severe_critical_vs_moderate")
        dsm_df = run_contrast(dsm_ids, "dsm_group", "DSM_high", "DSM_low", "DSM_high_vs_DSM_low")
        dsm_df.to_csv(out_dir / "sensitivity_dsm_high_vs_low.csv", index=False)
        primary_ids, primary_col, test_lvl, ref_lvl = sm_ids, "mapped_group", "severe", "mild_or_mod"
    else:
        logger.warning(
            "Moderate has only n=%d (<3) passing >=100 CD14 Mono; using pre-specified balanced severity group DSM_high (n=%d) vs DSM_low (n=%d) as primary contrast!",
            n_mod, n_dsm_hi, n_dsm_lo,
        )
        conf_df = run_contrast(dsm_ids, "dsm_group", "DSM_high", "DSM_low", "DSM_high_vs_DSM_low")
        if n_sev >= 2 and n_mod >= 2:
            sm_df = run_contrast(sm_ids, "mapped_group", "severe", "mild_or_mod", "severe_critical_vs_moderate")
            sm_df.to_csv(out_dir / "sensitivity_sev_vs_mod.csv", index=False)
        primary_ids, primary_col, test_lvl, ref_lvl = dsm_ids, "dsm_group", "DSM_high", "DSM_low"

    conf_df.to_csv(out_dir / "confirmatory_hypotheses.csv", index=False)
    logger.info("GSE161918 Primary Confirmatory Results (%s):\n%s",
                conf_df["contrast"].iloc[0],
                conf_df[["hypothesis", "n_severe", "n_ref", "hedges_g", "p_one_sided", "p_holm", "replicated_holm_005"]].to_string(index=False))

    # Save donor module scores for primary + healthy
    scores_all, _ = score_donor_modules(norm_log_all[elig_ids], gene_sets)
    meta_df.loc[elig_ids].join(scores_all, how="inner").to_csv(out_dir / "donor_module_scores.csv")

    # Covariate sensitivity OLS on primary contrast
    scores_p, _ = score_donor_modules(norm_log_all[primary_ids], gene_sets)
    p_df = meta_df.loc[primary_ids].join(scores_p, how="inner")
    sens_rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        for spec_name, covs in [
            ("unadjusted", []),
            ("age", ["age"]),
            ("days_since_onset", ["days_since_onset"]),
            ("age_sex_days", ["age", "sex", "days_since_onset"]),
        ]:
            ols_res = covariate_sensitivity_ols(p_df, h_name, primary_col, ref_lvl, test_lvl, covs, direction)
            sens_rows.append({"hypothesis": h_name, "model": spec_name, **ols_res})
    pd.DataFrame(sens_rows).to_csv(out_dir / "covariate_sensitivity.csv", index=False)

    # Also run DSM_high vs DSM_low explicitly as exploratory DESeq2 + primary baselines
    # Per-cell Wilcoxon baseline (pseudoreplication check) + Severe vs Healthy
    base_rows = []
    var_idx = {g: i for i, g in enumerate(gene_names)}
    test_donors = set(d for d in primary_ids if meta_df.loc[d, primary_col] == test_lvl)
    ref_donors = set(d for d in primary_ids if meta_df.loc[d, primary_col] == ref_lvl)
    t_mask = mono.obs["donor_id"].isin(test_donors).to_numpy()
    r_mask = mono.obs["donor_id"].isin(ref_donors).to_numpy()
    X_log = mono.X
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        cols = [var_idx[g] for g in gene_sets[h_name] if g in var_idx]
        sub = X_log[:, cols]
        c_score = np.asarray(sub.mean(axis=1)).ravel() if sp.issparse(sub) else np.asarray(sub).mean(axis=1).ravel()
        alt = "greater" if direction == "greater" else "less"
        mw = stats.mannwhitneyu(c_score[t_mask], c_score[r_mask], alternative=alt)
        base_rows.append({
            "baseline": "per_cell_wilcoxon_primary",
            "hypothesis": h_name,
            "n_test": int(t_mask.sum()),
            "n_ref": int(r_mask.sum()),
            "stat": float(mw.statistic),
            "p_one_sided": float(mw.pvalue),
        })
        hc_ids = [d for d in elig_ids if meta_df.loc[d, "mapped_group"] == "healthy"]
        sh_ids = list(test_donors) + hc_ids
        sc_sh, _ = score_donor_modules(norm_log_all[sh_ids], {h_name: gene_sets[h_name]})
        sh = one_sided_hypothesis_test(
            sc_sh.loc[list(test_donors), h_name],
            sc_sh.loc[hc_ids, h_name],
            direction=direction,
        )
        base_rows.append({
            "baseline": "donor_welch_test_vs_healthy",
            "hypothesis": h_name,
            "n_test": sh["n_severe"],
            "n_ref": sh["n_ref"],
            "stat": sh["t_stat"],
            "p_one_sided": sh["p_one_sided"],
        })
    pd.DataFrame(base_rows).to_csv(out_dir / "baselines.csv", index=False)

    # Exploratory genome-wide pydeseq2 on primary contrast
    logger.info("Running exploratory genome-wide pydeseq2 on GSE161918 (%s vs %s)...", test_lvl, ref_lvl)
    p_counts_raw = pb_counts[primary_ids].copy()
    p_counts_raw.columns = [f"{d}|CD14 Mono" for d in primary_ids]
    p_meta_raw = pd.DataFrame({
        "cell_type": "CD14 Mono",
        "condition": [meta_df.loc[d, primary_col] for d in primary_ids],
    }, index=[f"{d}|CD14 Mono" for d in primary_ids])
    de_res = run_deseq2_for_celltype(p_counts_raw, p_meta_raw, celltype="CD14 Mono", group_test=test_lvl, group_ref=ref_lvl)
    if de_res is not None:
        de_res.to_csv(out_dir / "deseq2_CD14_Mono_primary.csv")
        key_genes = H1_MHC_II + H2_ALARMINS + ["ISG15", "IFI6", "IFITM3", "OAS1", "OAS2", "MX1", "IRF7", "TNF", "IL1B"]
        de_res.loc[[g for g in key_genes if g in de_res.index]].to_csv(out_dir / "key_genes_deseq2.csv")

    return conf_df


def run_gse150728(gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    out_dir = REP_ROOT / "GSE150728"
    out_dir.mkdir(parents=True, exist_ok=True)
    h5ad_path = DATA_ROOT / "GSE150728" / "wilk2020_pbmc.h5ad"
    logger.info("=== Loading GSE150728 (%s) ===", h5ad_path.name)
    adata = ad.read_h5ad(h5ad_path)

    save_marker_dotplot(
        adata,
        groupby="cell.type.coarse",
        out_path=FIG_DIR / "fig_rep_gse150728_markers.png",
        title="GSE150728 (Wilk et al. 2020) — Canonical PBMC Lineage Markers",
    )

    mono = adata[adata.obs["cell.type.coarse"].astype(str) == "CD14 Monocyte"].copy()
    mono.obs["donor_id"] = mono.obs["donor_id"].astype(str)
    logger.info("GSE150728 CD14 Monocytes: %d cells across %d donors", mono.n_obs, mono.obs["donor_id"].nunique())

    donor_counts = mono.obs.groupby("donor_id").size().rename("n_cd14_mono")
    meta_rows = []
    for did, grp in mono.obs.groupby("donor_id"):
        meta_rows.append({
            "donor_id": did,
            "disease": str(grp["disease"].mode().iloc[0]),
            "admission": str(grp["Admission"].mode().iloc[0]),
            "ventilated": str(grp["Ventilated"].mode().iloc[0]),
            "dps": pd.to_numeric(grp["DPS"], errors="coerce").median(),
            "sex": str(grp["sex"].mode().iloc[0]),
            "development_stage": str(grp["development_stage"].mode().iloc[0]),
            "n_cd14_mono": int(donor_counts.loc[did]),
        })
    meta_df = pd.DataFrame(meta_rows).set_index("donor_id").sort_values(["ventilated", "admission"])
    meta_df.to_csv(out_dir / "cohort_metadata.csv")
    logger.info("GSE150728 donors:\n%s", meta_df[["disease", "admission", "ventilated", "dps", "n_cd14_mono"]].to_string())

    X_raw, gene_names = make_symbol_matrix_from_raw(mono)
    mono.obs["cell_type_fixed"] = "CD14 Mono"
    pb_counts, _ = aggregate_counts(
        X_raw, mono.obs, gene_names, sample_key="donor_id", celltype_key="cell_type_fixed", condition_key="Ventilated", min_cells=50
    )
    pb_counts.columns = [c.split("|", 1)[0] for c in pb_counts.columns]
    pb_counts = pb_counts.loc[pb_counts.mean(axis=1) >= 1.0].copy()
    pb_counts.to_csv(out_dir / "cd14_mono_pseudobulk_counts.csv")
    norm_log_all = deseq2_sizefactor_log2(pb_counts)

    elig = [d for d in pb_counts.columns if d in meta_df.index]
    rows = []
    # Secondary contrast A: Ventilated vs Non-Ventilated hospitalized (if >=3 per group)
    vent_ids = [d for d in elig if meta_df.loc[d, "ventilated"] == "Vent"]
    nonvent_ids = [d for d in elig if meta_df.loc[d, "ventilated"] == "NonVent"]
    hc_ids = [d for d in elig if meta_df.loc[d, "ventilated"] == "Healthy"]
    cov_ids = vent_ids + nonvent_ids

    if len(vent_ids) >= 3 and len(nonvent_ids) >= 3:
        sc_vn, cov_vn = score_donor_modules(norm_log_all[vent_ids + nonvent_ids], gene_sets)
        for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
            res = one_sided_hypothesis_test(sc_vn.loc[vent_ids, h_name], sc_vn.loc[nonvent_ids, h_name], direction=direction)
            rows.append({"cohort": "GSE150728", "contrast": "secondary_vent_vs_nonvent", "hypothesis": h_name, "direction": direction, **cov_vn[h_name], **res})

    # Secondary contrast B: Hospitalized COVID-19 vs Healthy
    sc_ch, cov_ch = score_donor_modules(norm_log_all[cov_ids + hc_ids], gene_sets)
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        res = one_sided_hypothesis_test(sc_ch.loc[cov_ids, h_name], sc_ch.loc[hc_ids, h_name], direction=direction)
        rows.append({"cohort": "GSE150728", "contrast": "secondary_covid_vs_healthy", "hypothesis": h_name, "direction": direction, **cov_ch[h_name], **res})

    sec_df = pd.DataFrame(rows)
    sec_df.to_csv(out_dir / "secondary_contrasts.csv", index=False)
    logger.info("GSE150728 Secondary Contrasts:\n%s",
                sec_df[["contrast", "hypothesis", "n_severe", "n_ref", "hedges_g", "p_one_sided"]].to_string(index=False))
    return sec_df


def compute_discovery_effects(gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    """Compute exploratory GSE149689 Hedges' g from saved pseudobulk counts (NOT pooled)."""
    pb = pd.read_csv(REPO_ROOT / "results" / "pseudobulk" / "pseudobulk_counts.csv", index_col=0)
    meta = pd.read_csv(REPO_ROOT / "results" / "pseudobulk" / "pseudobulk_metadata.csv", index_col=0)
    m = meta[(meta["cell_type"] == "CD14 Mono") & (meta["condition"].isin(["severe", "mild"]))]
    sub = pb[m.index]
    sub = sub.loc[sub.mean(axis=1) >= 1.0]
    norm_log = deseq2_sizefactor_log2(sub)
    scores, cov = score_donor_modules(norm_log, gene_sets)
    sev_ids = m.index[m["condition"] == "severe"].tolist()
    mild_ids = m.index[m["condition"] == "mild"].tolist()
    rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        res = one_sided_hypothesis_test(scores.loc[sev_ids, h_name], scores.loc[mild_ids, h_name], direction=direction)
        rows.append({"cohort": "GSE149689_discovery", "contrast": "exploratory_severe_vs_mild", "hypothesis": h_name, "direction": direction, **cov[h_name], **res})
    return pd.DataFrame(rows)


def make_forest_plot(disc_df: pd.DataFrame, gse155_df: pd.DataFrame, gse161_df: pd.DataFrame, meta_df: pd.DataFrame, gse150_df: pd.DataFrame) -> Path:
    panels = [
        ("H1_MHC_II", "H1: MHC Class II\n(expected: g < 0)"),
        ("H2_ALARMINS", "H2: Alarmins (S100A8/9/12)\n(expected: g > 0)"),
        ("H3_IFN_ALPHA", "H3: Hallmark IFN-alpha\n(expected: g > 0)"),
    ]
    sec_vn = gse150_df[gse150_df["contrast"] == "secondary_vent_vs_nonvent"]
    sec_label = "GSE150728 (Sec: Vent vs NonVent)" if len(sec_vn) else "GSE150728 (Sec: COVID vs HC)"
    sec_use = sec_vn if len(sec_vn) else gse150_df[gse150_df["contrast"] == "secondary_covid_vs_healthy"]

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4), dpi=200, sharey=True)
    y_labels = [
        "GSE149689 (Discovery*)",
        "GSE155673 (Primary Rep 1)",
        "GSE161918 (Primary Rep 2)",
        "Pooled Replication (RE)",
        sec_label,
    ]
    y_pos = [4.0, 3.0, 2.0, 1.0, 0.0]

    for ax, (h_name, title) in zip(axes, panels):
        entries = []
        for df_src, col, color, marker in [
            (disc_df, "discovery", "#94A3B8", "D"),
            (gse155_df, "rep1", "#2563EB", "o"),
            (gse161_df, "rep2", "#2563EB", "o"),
        ]:
            r = df_src[df_src["hypothesis"] == h_name].iloc[0]
            g = float(r["hedges_g"])
            se = float(np.sqrt(hedges_g_variance(g, int(r["n_severe"]), int(r["n_ref"]))))
            entries.append((g, se, color, marker, 7.5))

        mr = meta_df[meta_df["hypothesis"] == h_name].iloc[0]
        entries.append((float(mr["pooled_g"]), float(mr["pooled_se"]), "#0F4C81", "s", 9.5))

        sr = sec_use[sec_use["hypothesis"] == h_name].iloc[0]
        sg = float(sr["hedges_g"])
        sse = float(np.sqrt(hedges_g_variance(sg, int(sr["n_severe"]), int(sr["n_ref"]))))
        entries.append((sg, sse, "#0D9488", "^", 7.5))

        for yp, (g, se, color, marker, ms) in zip(y_pos, entries):
            ci_lo, ci_hi = g - 1.96 * se, g + 1.96 * se
            ax.plot([ci_lo, ci_hi], [yp, yp], color=color, linewidth=2.0, zorder=2)
            ax.plot(g, yp, marker=marker, color=color, markersize=ms, markeredgecolor="white", markeredgewidth=0.6, zorder=3)

        ax.axvline(0.0, color="#475569", linewidth=0.9, linestyle="--", zorder=1)
        ax.axhline(0.5, color="#CBD5E1", linewidth=0.7, linestyle=":")
        ax.axhline(3.5, color="#CBD5E1", linewidth=0.7, linestyle=":")
        ax.set_yticks(y_pos)
        ax.set_yticklabels(y_labels, fontsize=8.5)
        ax.set_xlabel("Hedges' g (95% CI)")
        ax.set_title(
            f"{title}\nPooled g = {mr['pooled_g']:.2f} | I² = {mr['I2']:.0f}% | p_Holm = {mr['p_meta_holm']:.4f}",
            fontsize=8.9,
            fontweight="bold",
            color="#1E293B",
            pad=8,
        )
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, axis="x", color="#F1F5F9", linewidth=0.7)

    fig.suptitle(
        "Multi-Cohort Replication & Random-Effects Meta-Analysis — CD14 Monocytes (Preregistered: 10.5281/zenodo.25512782)",
        y=1.04,
        fontsize=10.6,
        fontweight="bold",
        color="#1E293B",
    )
    fig.text(
        0.5,
        -0.05,
        "*Discovery (GSE149689) and Secondary (GSE150728) are shown for context only and are EXCLUDED from the Pooled Replication RE meta-analysis.",
        ha="center",
        fontsize=7.8,
        color="#475569",
        style="italic",
    )
    fig.tight_layout()
    out = FIG_DIR / "fig_rep_meta_forest.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    logger.info("Saved forest plot: %s", out)
    return out


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    gene_sets = load_gene_sets()

    gse155_df = pd.read_csv(REP_ROOT / "GSE155673" / "confirmatory_hypotheses.csv")
    gse161_df = run_gse161918(gene_sets)
    gse150_df = run_gse150728(gene_sets)
    disc_df = compute_discovery_effects(gene_sets)
    disc_df.to_csv(REP_ROOT / "discovery_GSE149689_reference.csv", index=False)

    # Random-effects meta-analysis pooling ONLY primary replication cohorts (GSE155673 + GSE161918)
    meta_rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        r1 = gse155_df[gse155_df["hypothesis"] == h_name].iloc[0]
        r2 = gse161_df[gse161_df["hypothesis"] == h_name].iloc[0]
        g1, se1 = float(r1["hedges_g"]), float(np.sqrt(hedges_g_variance(float(r1["hedges_g"]), int(r1["n_severe"]), int(r1["n_ref"]))))
        g2, se2 = float(r2["hedges_g"]), float(np.sqrt(hedges_g_variance(float(r2["hedges_g"]), int(r2["n_severe"]), int(r2["n_ref"]))))
        re = random_effects_meta([g1, g2], [se1, se2])
        z = re["pooled_effect"] / re["pooled_se"]
        p_one = float(stats.norm.sf(z)) if direction == "greater" else float(stats.norm.cdf(z))
        meta_rows.append({
            "hypothesis": h_name,
            "direction": direction,
            "k_cohorts": 2,
            "cohorts": "GSE155673 + GSE161918",
            "g_GSE155673": g1,
            "se_GSE155673": se1,
            "g_GSE161918": g2,
            "se_GSE161918": se2,
            "gse161918_contrast": str(r2["contrast"]),
            "pooled_g": re["pooled_effect"],
            "pooled_se": re["pooled_se"],
            "ci95_low": re["pooled_effect"] - 1.96 * re["pooled_se"],
            "ci95_high": re["pooled_effect"] + 1.96 * re["pooled_se"],
            "z_stat": float(z),
            "p_meta_one_sided": p_one,
            "tau2": re["tau2"],
            "Q": re["Q"],
            "I2": re["I2"],
        })
    meta_df = pd.DataFrame(meta_rows)
    meta_df["p_meta_holm"] = holm_bonferroni(meta_df["p_meta_one_sided"].tolist())
    meta_df["replicated_meta_holm_005"] = meta_df["p_meta_holm"] < 0.05
    meta_df.to_csv(REP_ROOT / "meta_analysis_primary.csv", index=False)
    logger.info("PRIMARY REPLICATION META-ANALYSIS (GSE155673 + GSE161918):\n%s",
                meta_df[["hypothesis", "pooled_g", "ci95_low", "ci95_high", "I2", "p_meta_one_sided", "p_meta_holm", "replicated_meta_holm_005"]].to_string(index=False))

    make_forest_plot(disc_df, gse155_df, gse161_df, meta_df, gse150_df)
    logger.info("Multi-cohort replication & meta-analysis complete.")


if __name__ == "__main__":
    main()
