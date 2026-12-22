#!/usr/bin/env python
"""Preregistered confirmatory replication on GSE155673 (Zenodo DOI: 10.5281/zenodo.25512782).

Pipeline:
1. Download the 12 mRNA donor 10x sparse matrices + feature file from NCBI GEO.
2. Verify raw integer counts and attach verified GEO donor metadata.
3. Run independent QC, Harmony integration over sample_id, Leiden clustering,
   and canonical PBMC marker-score annotation (reusing src/integration.py).
4. Save canonical marker dotplot to visually verify CD14 Mono purity.
5. Compute donor-level CD14 monocyte pseudobulk DESeq2 normalized log2 counts,
   test fixed one-sided hypotheses H1 (MHC-II lower), H2 (Alarmins greater),
   H3 (MSigDB Hallmark IFN-alpha greater) with Holm correction across H1-H3.
6. Run covariate sensitivity OLS models, exploratory genome-wide pydeseq2 DE,
   per-cell Wilcoxon pseudoreplication baseline, and severe-vs-healthy check.
7. Save summary tables and 3-panel donor-level replication figure.
"""
from __future__ import annotations

import logging
import re
import sys
import urllib.request
from pathlib import Path

import anndata as ad
import gseapy as gp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io as sio
import scipy.sparse as sp
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from src.differential_state import make_pseudobulk, run_deseq2_for_celltype
from src.integration import DEFAULT_PBMC_MARKERS, annotate_pbmc, integrate_samples
from src.replication_stats import (
    H1_MHC_II,
    H2_ALARMINS,
    HYPOTHESIS_DIRECTIONS,
    covariate_sensitivity_ols,
    holm_bonferroni,
    one_sided_hypothesis_test,
    score_donor_modules,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
logger = logging.getLogger("rep_gse155673")

DATA_DIR = REPO_ROOT / "data" / "GSE155673"
OUT_DIR = REPO_ROOT / "results" / "replication" / "GSE155673"
FIG_DIR = REPO_ROOT / "figures"

# Verified directly from NCBI GEO SOFT records (cohort-metadata.md, Zenodo 10.5281/zenodo.25512782)
DONOR_METADATA = [
    {"sample_key": "cov01", "gsm": "GSM4712885", "donor_id": "nCOV3EUHM",    "age": 75, "sex": "F", "condition": "severe",   "native_severity": "Severe",   "days_since_onset": 15.0},
    {"sample_key": "cov02", "gsm": "GSM4712887", "donor_id": "nCOV7EUHM",    "age": 53, "sex": "F", "condition": "moderate", "native_severity": "Moderate", "days_since_onset": 9.0},
    {"sample_key": "cov03", "gsm": "GSM4712889", "donor_id": "nCOV1EUHM",    "age": 75, "sex": "F", "condition": "moderate", "native_severity": "Moderate", "days_since_onset": 2.0},
    {"sample_key": "cov04", "gsm": "GSM4712891", "donor_id": "nCOV6EUHM",    "age": 59, "sex": "M", "condition": "severe",   "native_severity": "Severe",   "days_since_onset": 16.0},
    {"sample_key": "cov07", "gsm": "GSM4712893", "donor_id": "280",          "age": 84, "sex": "F", "condition": "healthy",  "native_severity": "NA",       "days_since_onset": np.nan},
    {"sample_key": "cov08", "gsm": "GSM4712895", "donor_id": "259",          "age": 68, "sex": "F", "condition": "healthy",  "native_severity": "NA",       "days_since_onset": np.nan},
    {"sample_key": "cov09", "gsm": "GSM4712897", "donor_id": "279",          "age": 38, "sex": "M", "condition": "healthy",  "native_severity": "NA",       "days_since_onset": np.nan},
    {"sample_key": "cov10", "gsm": "GSM4712899", "donor_id": "nCOV021EUHM",  "age": 60, "sex": "F", "condition": "severe",   "native_severity": "Severe",   "days_since_onset": 15.0},
    {"sample_key": "cov11", "gsm": "GSM4712901", "donor_id": "nCOV024EUHM",  "age": 48, "sex": "M", "condition": "severe",   "native_severity": "Severe",   "days_since_onset": 8.0},
    {"sample_key": "cov12", "gsm": "GSM4712903", "donor_id": "nCOV0029EUHM", "age": 47, "sex": "F", "condition": "moderate", "native_severity": "Moderate", "days_since_onset": 9.0},
    {"sample_key": "cov17", "gsm": "GSM4712905", "donor_id": "265",          "age": 90, "sex": "M", "condition": "healthy",  "native_severity": "NA",       "days_since_onset": np.nan},
    {"sample_key": "cov18", "gsm": "GSM4712907", "donor_id": "258",          "age": 70, "sex": "F", "condition": "healthy",  "native_severity": "NA",       "days_since_onset": np.nan},
]


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "covid-replication-zenodo-25512782/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8", errors="replace")


def download_file(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        logger.info("Cached: %s (%d bytes)", dest.name, dest.stat().st_size)
        return
    # Convert ftp:// to https:// for reliable download
    url = url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov")
    logger.info("Downloading %s ...", dest.name)
    req = urllib.request.Request(url, headers={"User-Agent": "covid-replication-zenodo-25512782/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp:
        dest.write_bytes(resp.read())
    logger.info("  Saved %s (%d bytes)", dest.name, dest.stat().st_size)


def fetch_gse155673_files() -> dict[str, Path]:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    soft = fetch_text("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155673&targ=self&form=text&view=quick")
    urls = []
    for line in soft.splitlines():
        if line.startswith("!Series_supplementary_file = "):
            urls.append(line.split(" = ", 1)[1].strip())
    logger.info("Found %d Series supplementary files on GEO", len(urls))
    paths: dict[str, Path] = {}
    for u in urls:
        fname = u.rsplit("/", 1)[-1]
        dest = DATA_DIR / fname
        download_file(u, dest)
        paths[fname] = dest
    return paths


def load_gse155673_anndata(files: dict[str, Path]) -> ad.AnnData:
    # Identify shared features/genes file if present
    feat_candidates = [f for f in files if ("features" in f.lower() or "genes" in f.lower()) and "cov" not in f.lower()]
    if not feat_candidates:
        raise FileNotFoundError(f"No shared features/genes file found among: {sorted(files.keys())[:15]}")
    feat_file = files[sorted(feat_candidates)[0]]
    logger.info("Using shared feature file: %s", feat_file.name)

    feat_df = pd.read_csv(feat_file, sep="\t", header=None)
    if feat_df.shape[1] >= 3:
        gene_names = feat_df.iloc[:, 1].astype(str).tolist()
        feat_types = feat_df.iloc[:, 2].astype(str).tolist()
        rna_mask = np.array(["gene expression" in t.lower() or t.lower() == "rna" for t in feat_types])
        if rna_mask.any() and not rna_mask.all():
            logger.info("Filtering features to Gene Expression only: %d / %d", int(rna_mask.sum()), len(rna_mask))
        else:
            rna_mask = np.ones(len(gene_names), dtype=bool)
    elif feat_df.shape[1] == 2:
        gene_names = feat_df.iloc[:, 1].astype(str).tolist()
        rna_mask = np.ones(len(gene_names), dtype=bool)
    else:
        gene_names = feat_df.iloc[:, 0].astype(str).tolist()
        rna_mask = np.ones(len(gene_names), dtype=bool)

    adatas = []
    for meta in DONOR_METADATA:
        key = meta["sample_key"]
        mtx_name = f"GSE155673_{key}_matrix.mtx.gz"
        bc_name = f"GSE155673_{key}_barcodes.tsv.gz"
        if mtx_name not in files or bc_name not in files:
            raise FileNotFoundError(f"Missing {mtx_name} or {bc_name}")

        X = sio.mmread(files[mtx_name]).tocsc().T.tocsr()  # cells x features
        bcs = pd.read_csv(files[bc_name], sep="\t", header=None).iloc[:, 0].astype(str).tolist()

        # Check shape matches feature file (or try local features if different)
        if X.shape[1] != len(rna_mask):
            raise ValueError(
                f"Shape mismatch for {key}: matrix has {X.shape[1]} features, "
                f"{feat_file.name} has {len(rna_mask)}. Files: {sorted(files.keys())}"
            )
        X = X[:, rna_mask].copy()
        genes = [g for g, keep in zip(gene_names, rna_mask) if keep]

        # Ensure raw integer counts check
        sample_vals = X.data[:1000] if X.data.size else np.array([0])
        if not np.allclose(sample_vals, np.round(sample_vals)):
            raise ValueError(f"Non-integer counts detected in {key}")

        obs = pd.DataFrame(
            {
                "sample_id": meta["sample_key"],
                "donor_id": meta["donor_id"],
                "gsm": meta["gsm"],
                "condition": meta["condition"],
                "native_severity": meta["native_severity"],
                "age": float(meta["age"]),
                "sex": meta["sex"],
                "days_since_onset": float(meta["days_since_onset"]) if pd.notna(meta["days_since_onset"]) else np.nan,
            },
            index=[f"{key}_{b}" for b in bcs],
        )
        var = pd.DataFrame(index=genes)
        a = ad.AnnData(X=X.astype(np.float32), obs=obs, var=var)
        a.var_names_make_unique()
        adatas.append(a)
        logger.info("  Loaded %s (%s, %s): %d cells x %d genes", key, meta["donor_id"], meta["condition"], a.n_obs, a.n_vars)

    combined = ad.concat(adatas, join="inner", merge="same")
    combined.obs_names_make_unique()
    logger.info("Combined GSE155673 raw AnnData: %d cells x %d genes", combined.n_obs, combined.n_vars)
    return combined


def get_h3_ifna_genes() -> list[str]:
    lib = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
    key = "Interferon Alpha Response"
    if key not in lib:
        hits = [k for k in lib if "interferon alpha" in k.lower()]
        if not hits:
            raise KeyError(f"Could not locate Interferon Alpha Response in MSigDB_Hallmark_2020: {list(lib)[:10]}")
        key = hits[0]
    genes = sorted(set(str(g).strip() for g in lib[key]))
    (OUT_DIR / "h3_hallmark_ifna_genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    logger.info("Loaded H3 gene set %r: %d genes", key, len(genes))
    return genes


def deseq2_sizefactor_log2(counts_df: pd.DataFrame) -> pd.DataFrame:
    """DESeq2 median-of-ratios size-factor normalization -> log2(norm + 1)."""
    mat = counts_df.to_numpy(dtype=np.float64)
    # Genes with positive counts in all samples for geometric mean
    pos_mask = np.all(mat > 0, axis=1)
    if pos_mask.sum() < 50:
        # Fallback to positive-count pseudo-count shift
        log_gm = np.mean(np.log(mat + 1.0), axis=1, keepdims=True)
        ratios = np.exp(np.log(mat + 1.0) - log_gm)
        sf = np.median(ratios, axis=0)
    else:
        sub = mat[pos_mask]
        log_gm = np.mean(np.log(sub), axis=1, keepdims=True)
        ratios = np.exp(np.log(sub) - log_gm)
        sf = np.median(ratios, axis=0)
    sf = np.where(sf > 0, sf, 1.0)
    norm = mat / sf[None, :]
    return pd.DataFrame(np.log2(norm + 1.0), index=counts_df.index, columns=counts_df.columns)


def make_summary_figure(donor_df: pd.DataFrame, conf_df: pd.DataFrame) -> Path:
    panels = [
        ("H1_MHC_II", "H1: MHC Class II\n(expected: Severe < Moderate)"),
        ("H2_ALARMINS", "H2: Alarmins (S100A8/9/12)\n(expected: Severe > Moderate)"),
        ("H3_IFN_ALPHA", "H3: Hallmark IFN-alpha\n(expected: Severe > Moderate)"),
    ]
    order = ["healthy", "moderate", "severe"]
    colors = {"healthy": "#93C5FD", "moderate": "#2563EB", "severe": "#B91C1C"}
    rng = np.random.default_rng(42)

    fig, axes = plt.subplots(1, 3, figsize=(12.0, 4.1), dpi=200)
    for ax, (col, title) in zip(axes, panels):
        for xi, grp in enumerate(order):
            vals = donor_df.loc[donor_df["condition"] == grp, col].dropna().to_numpy()
            jitter = rng.uniform(-0.12, 0.12, size=len(vals))
            ax.scatter(
                np.full(len(vals), xi) + jitter,
                vals,
                s=68,
                color=colors[grp],
                edgecolor="white",
                linewidth=0.7,
                zorder=3,
            )
            if len(vals):
                ax.plot([xi - 0.22, xi + 0.22], [np.median(vals), np.median(vals)], color="#0F172A", linewidth=1.8, zorder=4)

        row = conf_df[conf_df["hypothesis"] == col].iloc[0]
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels(["Healthy\n(n=%d)" % (donor_df["condition"] == "healthy").sum(),
                            "Moderate\n(n=%d)" % (donor_df["condition"] == "moderate").sum(),
                            "Severe\n(n=%d)" % (donor_df["condition"] == "severe").sum()],
                           fontsize=8.6)
        ax.set_ylabel("Donor mean z-score (CD14 Mono)" if col == "H1_MHC_II" else "")
        ax.set_title(
            f"{title}\ng = {row['hedges_g']:.2f} | p_1s = {row['p_one_sided']:.4f} | p_Holm = {row['p_holm']:.4f}",
            fontsize=9.1,
            fontweight="bold",
            color="#1E293B",
            pad=8,
        )
        ax.axhline(0.0, color="#CBD5E1", linewidth=0.8, linestyle="--", zorder=1)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, axis="y", color="#F1F5F9", linewidth=0.7)

    fig.suptitle(
        "GSE155673 Confirmatory Replication — Donor-Level CD14 Monocyte Module Scores (Preregistered: 10.5281/zenodo.25512782)",
        y=1.04,
        fontsize=10.6,
        fontweight="bold",
        color="#1E293B",
    )
    fig.tight_layout()
    out = FIG_DIR / "fig_rep_gse155673_summary.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    pd.DataFrame(DONOR_METADATA).to_csv(OUT_DIR / "cohort_metadata.csv", index=False)

    processed_cache = DATA_DIR / "cohort_processed.h5ad"
    if processed_cache.exists():
        logger.info("Loading cached processed AnnData: %s", processed_cache)
        adata = ad.read_h5ad(processed_cache)
    else:
        files = fetch_gse155673_files()
        adata = load_gse155673_anndata(files)

        logger.info("Running Harmony integration + Leiden clustering (independent cohort processing)...")
        adata = integrate_samples(
            adata,
            batch_key="sample_id",
            method="harmony",
            n_top_genes=2000,
            n_pcs=30,
            n_neighbors=15,
            resolution=1.0,
            min_genes=200,
            max_counts=25000,
            max_mt_pct=10.0,
            results_dir=str(OUT_DIR / "integration"),
            run_qc=True,
        )

        adata, mapping, scores_df = annotate_pbmc(adata)
        scores_df.to_csv(OUT_DIR / "celltype_scores.csv")
        pd.Series(mapping, name="cell_type").to_csv(OUT_DIR / "cluster_to_celltype.csv")
        adata.write_h5ad(processed_cache)
        logger.info("Cached processed AnnData to %s", processed_cache)

    # Canonical marker dotplot to verify CD14 Mono annotation (preregistration requirement)
    marker_dict = {k: [g for g in v if g in adata.raw.var_names] for k, v in DEFAULT_PBMC_MARKERS.items()}
    marker_dict = {k: v for k, v in marker_dict.items() if v}
    sc.pl.dotplot(
        adata,
        var_names=marker_dict,
        groupby="cell_type",
        use_raw=True,
        standard_scale="var",
        show=False,
    )
    plt.gcf().savefig(FIG_DIR / "fig_rep_gse155673_markers.png", dpi=180, bbox_inches="tight", facecolor="white")
    plt.close("all")
    logger.info("Saved marker verification dotplot.")

    # Check CD14 Mono counts per donor
    cd14 = adata[adata.obs["cell_type"] == "CD14 Mono"].copy()
    donor_counts = cd14.obs.groupby(["sample_id", "donor_id", "condition"], observed=True).size().reset_index(name="n_cd14_mono")
    donor_counts.to_csv(OUT_DIR / "cd14_mono_counts_per_donor.csv", index=False)
    logger.info("CD14 Mono counts per donor:\n%s", donor_counts.to_string(index=False))

    n_sev_100 = int(((donor_counts["condition"] == "severe") & (donor_counts["n_cd14_mono"] >= 100)).sum())
    n_mod_100 = int(((donor_counts["condition"] == "moderate") & (donor_counts["n_cd14_mono"] >= 100)).sum())
    n_sev_50 = int(((donor_counts["condition"] == "severe") & (donor_counts["n_cd14_mono"] >= 50)).sum())
    n_mod_50 = int(((donor_counts["condition"] == "moderate") & (donor_counts["n_cd14_mono"] >= 50)).sum())
    if n_sev_50 < 3 or n_mod_50 < 3:
        raise RuntimeError(f"Failed >=50 CD14 Mono fallback inclusion rule: severe={n_sev_50}, moderate={n_mod_50}")

    sub100 = donor_counts[
        donor_counts["condition"].isin(["severe", "moderate"]) & (donor_counts["n_cd14_mono"] < 100)
    ]
    if len(sub100) > 0:
        deviation_note = "; ".join(
            f"{r.sample_id}={int(r.n_cd14_mono)} (<100, >=50)" for r in sub100.itertuples()
        )
        deviation_note = f"Relaxed min CD14 Mono cutoff from >=100 to >=50 to retain >=3 donors/group: {deviation_note}"
        logger.warning("PREREGISTRATION DEVIATION: %s", deviation_note)
    else:
        deviation_note = "none"
    logger.info(
        "Inclusion check: >=100 (severe=%d, moderate=%d) | >=50 (severe=%d, moderate=%d)",
        n_sev_100, n_mod_100, n_sev_50, n_mod_50,
    )

    # Pseudobulk counts per donor for CD14 Mono (all 12 donors including healthy for plotting)
    pb_counts, pb_meta = make_pseudobulk(cd14, sample_key="sample_id", celltype_key="cell_type", condition_key="condition", layer="counts", min_cells=10)
    # Rename columns from "sample_id|CD14 Mono" to "sample_id"
    pb_counts.columns = [c.split("|", 1)[0] for c in pb_counts.columns]
    pb_meta = pb_meta.copy()
    pb_meta.index = pb_meta["sample_id"].astype(str)

    # Filter lowly expressed genes across donors (mean >= 1 count)
    pb_counts = pb_counts.loc[pb_counts.mean(axis=1) >= 1.0].copy()
    pb_counts.to_csv(OUT_DIR / "cd14_mono_pseudobulk_counts.csv")
    norm_log_all = deseq2_sizefactor_log2(pb_counts)

    # Fixed preregistered gene sets
    h3_genes = get_h3_ifna_genes()
    gene_sets = {
        "H1_MHC_II": H1_MHC_II,
        "H2_ALARMINS": H2_ALARMINS,
        "H3_IFN_ALPHA": h3_genes,
    }

    # Score donors across all 12 donors (for visualization & healthy baseline),
    # AND compute primary confirmatory stats strictly on Severe vs Moderate.
    scores_all, cov_all = score_donor_modules(norm_log_all, gene_sets)
    meta_df = pd.DataFrame(DONOR_METADATA).set_index("sample_key")
    donor_df = meta_df.join(scores_all, how="inner").join(donor_counts.set_index("sample_id")[["n_cd14_mono"]], how="left")
    donor_df.to_csv(OUT_DIR / "donor_module_scores.csv")

    sev_mod_ids = donor_df.index[donor_df["condition"].isin(["severe", "moderate"])].tolist()
    scores_sm, cov_sm = score_donor_modules(norm_log_all[sev_mod_ids], gene_sets)
    sm_df = meta_df.loc[sev_mod_ids].join(scores_sm, how="inner")

    conf_rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        sev_vals = sm_df.loc[sm_df["condition"] == "severe", h_name]
        mod_vals = sm_df.loc[sm_df["condition"] == "moderate", h_name]
        res = one_sided_hypothesis_test(sev_vals, mod_vals, direction=direction)
        cov_info = cov_sm[h_name]
        conf_rows.append({
            "hypothesis": h_name,
            "direction": direction,
            **cov_info,
            **res,
        })
    conf_df = pd.DataFrame(conf_rows)
    conf_df["p_holm"] = holm_bonferroni(conf_df["p_one_sided"].tolist())
    conf_df["replicated_holm_005"] = conf_df["p_holm"] < 0.05
    conf_df["prereg_deviation_note"] = deviation_note
    conf_df.to_csv(OUT_DIR / "confirmatory_hypotheses.csv", index=False)
    logger.info("Confirmatory results (Severe vs Moderate):\n%s", conf_df[["hypothesis", "n_genes_present", "hedges_g", "p_one_sided", "p_holm", "replicated_holm_005"]].to_string(index=False))

    # Strict >=100 CD14 Mono sensitivity check (excludes donors with <100 cells, e.g. cov02=83)
    strict_ids = donor_df.index[
        donor_df["condition"].isin(["severe", "moderate"]) & (donor_df["n_cd14_mono"] >= 100)
    ].tolist()
    scores_strict, cov_strict = score_donor_modules(norm_log_all[strict_ids], gene_sets)
    strict_df = meta_df.loc[strict_ids].join(scores_strict, how="inner")
    strict_rows = []
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        res_s = one_sided_hypothesis_test(
            strict_df.loc[strict_df["condition"] == "severe", h_name],
            strict_df.loc[strict_df["condition"] == "moderate", h_name],
            direction=direction,
        )
        strict_rows.append({"hypothesis": h_name, "direction": direction, **cov_strict[h_name], **res_s})
    strict_out = pd.DataFrame(strict_rows)
    strict_out["p_holm"] = holm_bonferroni(strict_out["p_one_sided"].tolist())
    strict_out["replicated_holm_005"] = strict_out["p_holm"] < 0.05
    strict_out.to_csv(OUT_DIR / "strict_100cell_sensitivity.csv", index=False)
    logger.info("Strict >=100-cell sensitivity (%d severe vs %d moderate):\n%s",
                int((strict_df["condition"] == "severe").sum()),
                int((strict_df["condition"] == "moderate").sum()),
                strict_out[["hypothesis", "hedges_g", "p_one_sided", "p_holm", "replicated_holm_005"]].to_string(index=False))

    # Covariate sensitivity OLS models
    sens_rows = []
    cov_specs = [
        ("unadjusted", []),
        ("age", ["age"]),
        ("days_since_onset", ["days_since_onset"]),
        ("age_sex_days", ["age", "sex", "days_since_onset"]),
    ]
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        for spec_name, covs in cov_specs:
            ols_res = covariate_sensitivity_ols(sm_df, h_name, "condition", "moderate", "severe", covs, direction)
            sens_rows.append({"hypothesis": h_name, "model": spec_name, **ols_res})
    pd.DataFrame(sens_rows).to_csv(OUT_DIR / "covariate_sensitivity.csv", index=False)

    # Preregistered baselines: (a) per-cell Wilcoxon (pseudoreplication check), (b) Severe vs Healthy donor-level
    base_rows = []
    X_log = cd14.raw.X if cd14.raw is not None else cd14.X
    var_names = cd14.raw.var_names if cd14.raw is not None else cd14.var_names
    var_idx = {g: i for i, g in enumerate(var_names)}
    sev_mask = (cd14.obs["condition"] == "severe").to_numpy()
    mod_mask = (cd14.obs["condition"] == "moderate").to_numpy()
    for h_name, direction in HYPOTHESIS_DIRECTIONS.items():
        idx_genes = [var_idx[g] for g in gene_sets[h_name] if g in var_idx]
        sub_mat = X_log[:, idx_genes]
        cell_score = np.asarray(sub_mat.mean(axis=1)).ravel() if sp.issparse(sub_mat) else np.asarray(sub_mat).mean(axis=1).ravel()
        alt = "greater" if direction == "greater" else "less"
        mw = stats.mannwhitneyu(cell_score[sev_mask], cell_score[mod_mask], alternative=alt)
        base_rows.append({
            "baseline": "per_cell_wilcoxon_sev_vs_mod",
            "hypothesis": h_name,
            "n_test": int(sev_mask.sum()),
            "n_ref": int(mod_mask.sum()),
            "stat": float(mw.statistic),
            "p_one_sided": float(mw.pvalue),
        })
        sh = one_sided_hypothesis_test(
            donor_df.loc[donor_df["condition"] == "severe", h_name],
            donor_df.loc[donor_df["condition"] == "healthy", h_name],
            direction=direction,
        )
        base_rows.append({
            "baseline": "donor_welch_sev_vs_healthy",
            "hypothesis": h_name,
            "n_test": sh["n_severe"],
            "n_ref": sh["n_ref"],
            "stat": sh["t_stat"],
            "p_one_sided": sh["p_one_sided"],
        })
    pd.DataFrame(base_rows).to_csv(OUT_DIR / "baselines.csv", index=False)

    # Exploratory genome-wide pydeseq2 (CD14 Mono severe vs moderate, BH-corrected)
    logger.info("Running exploratory genome-wide pydeseq2 (CD14 Mono severe vs moderate)...")
    sm_counts_raw = pb_counts[sev_mod_ids].copy()
    sm_counts_raw.columns = [f"{s}|CD14 Mono" for s in sm_counts_raw.columns]
    sm_meta_raw = pb_meta.loc[sev_mod_ids].copy()
    sm_meta_raw.index = [f"{s}|CD14 Mono" for s in sm_meta_raw.index]
    de_res = run_deseq2_for_celltype(
        sm_counts_raw, sm_meta_raw, celltype="CD14 Mono",
        group_test="severe", group_ref="moderate",
    )
    if de_res is None:
        raise RuntimeError("pydeseq2 returned None for CD14 Mono severe vs moderate")
    de_res.to_csv(OUT_DIR / "deseq2_CD14_Mono_severe_vs_moderate.csv")

    key_genes = H1_MHC_II + H2_ALARMINS + ["ISG15", "IFI6", "IFITM3", "OAS1", "OAS2", "MX1", "IRF7", "TNF", "IL1B"]
    key_tbl = de_res.loc[[g for g in key_genes if g in de_res.index]].copy()
    key_tbl.to_csv(OUT_DIR / "key_genes_deseq2.csv")

    # Summary figure
    fig_path = make_summary_figure(donor_df, conf_df)
    logger.info("Saved summary figure: %s", fig_path)
    logger.info("GSE155673 confirmatory replication complete.")


if __name__ == "__main__":
    main()
