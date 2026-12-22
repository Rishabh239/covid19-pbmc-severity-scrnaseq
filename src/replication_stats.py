"""Preregistered confirmatory replication statistics (Zenodo DOI 10.5281/zenodo.25512782).

Implements:
- Fixed one-sided gene-set hypothesis tests (H1 MHC-II lower, H2 Alarmins
  greater, H3 Hallmark IFN-alpha greater) on donor-level pseudobulk profiles.
- Holm-Bonferroni step-down correction across H1, H2, and H3.
- Covariate sensitivity OLS models with explicit collinearity reporting.
- DerSimonian-Laird random-effects meta-analysis with I^2 for multi-cohort pooling.
"""
from __future__ import annotations

from typing import Dict, List, Mapping, Sequence, Tuple
import numpy as np
import pandas as pd
from scipy import stats

H1_MHC_II: List[str] = ["HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74"]
H2_ALARMINS: List[str] = ["S100A8", "S100A9", "S100A12"]

HYPOTHESIS_DIRECTIONS: Dict[str, str] = {
    "H1_MHC_II": "lower",
    "H2_ALARMINS": "greater",
    "H3_IFN_ALPHA": "greater",
}


def score_donor_modules(
    norm_log_df: pd.DataFrame,
    gene_sets: Mapping[str, Sequence[str]],
) -> Tuple[pd.DataFrame, Dict[str, Dict[str, int]]]:
    """Compute standardized per-donor gene-set scores.

    ``norm_log_df``: rows = genes, columns = donors, values = log2(DESeq2_norm + 1).
    Each gene is z-scored across donors (ddof=1); a donor's module score is the
    mean z-score across present genes with non-zero variance.
    """
    scores = {}
    coverage = {}
    for name, genes in gene_sets.items():
        gene_list = list(genes)
        present = [g for g in gene_list if g in norm_log_df.index]
        if not present:
            raise ValueError(f"No genes from {name} found in expression matrix.")
        sub = norm_log_df.loc[present].astype(np.float64)
        means = sub.mean(axis=1)
        stds = sub.std(axis=1, ddof=1)
        valid = stds > 1e-12
        sub_z = sub.loc[valid].sub(means.loc[valid], axis=0).div(stds.loc[valid], axis=0)
        scores[name] = sub_z.mean(axis=0)
        coverage[name] = {
            "n_genes_total": len(gene_list),
            "n_genes_present": len(present),
            "n_genes_variable": int(valid.sum()),
        }
    return pd.DataFrame(scores), coverage


def one_sided_hypothesis_test(
    scores_severe: Sequence[float],
    scores_ref: Sequence[float],
    direction: str,
) -> Dict[str, float]:
    """One-sided Welch t-test strictly in the preregistered direction.

    direction == "lower": H_a is mean(severe) < mean(ref).
    direction == "greater": H_a is mean(severe) > mean(ref).
    Opposite-direction effects produce p > 0.5 and count against the hypothesis.
    """
    a = np.asarray(scores_severe, dtype=np.float64)
    b = np.asarray(scores_ref, dtype=np.float64)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        raise ValueError(f"Need >= 2 donors per group, got {len(a)} vs {len(b)}.")

    diff = float(np.mean(a) - np.mean(b))
    va = float(np.var(a, ddof=1))
    vb = float(np.var(b, ddof=1))
    se = float(np.sqrt(va / len(a) + vb / len(b)))
    if se <= 1e-12:
        t_stat = 0.0
        df_w = float(len(a) + len(b) - 2)
        p_one = 0.5
    else:
        t_stat = diff / se
        num = (va / len(a) + vb / len(b)) ** 2
        den = ((va / len(a)) ** 2 / (len(a) - 1)) + ((vb / len(b)) ** 2 / (len(b) - 1))
        df_w = float(num / den) if den > 0 else float(len(a) + len(b) - 2)
        if direction == "greater":
            p_one = float(stats.t.sf(t_stat, df_w))
        elif direction == "lower":
            p_one = float(stats.t.cdf(t_stat, df_w))
        else:
            raise ValueError(f"Unknown direction: {direction!r}")

    # Pooled SD for Cohen's d & small-sample corrected Hedges' g
    sp = np.sqrt(((len(a) - 1) * va + (len(b) - 1) * vb) / (len(a) + len(b) - 2))
    d = float(diff / sp) if sp > 1e-12 else 0.0
    j_corr = 1.0 - (3.0 / (4.0 * (len(a) + len(b) - 2) - 1.0))
    hedges_g = float(d * j_corr)

    return {
        "n_severe": int(len(a)),
        "n_ref": int(len(b)),
        "mean_severe": float(np.mean(a)),
        "mean_ref": float(np.mean(b)),
        "mean_diff": diff,
        "se_diff": se,
        "cohens_d": d,
        "hedges_g": hedges_g,
        "t_stat": float(t_stat),
        "df_welch": df_w,
        "p_one_sided": p_one,
    }


def holm_bonferroni(pvals: Sequence[float]) -> List[float]:
    """Exact Holm step-down adjusted p-values (preserving input order)."""
    p = np.asarray(pvals, dtype=np.float64)
    m = len(p)
    order = np.argsort(p)
    adj_sorted = np.empty(m, dtype=np.float64)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = (m - rank) * p[idx]
        running_max = max(running_max, val)
        adj_sorted[rank] = min(1.0, running_max)
    adj = np.empty(m, dtype=np.float64)
    adj[order] = adj_sorted
    return [float(x) for x in adj]


def covariate_sensitivity_ols(
    df: pd.DataFrame,
    score_col: str,
    group_col: str,
    ref_level: str,
    test_level: str,
    covariates: Sequence[str],
    direction: str,
) -> Dict[str, object]:
    """OLS sensitivity model: score ~ is_test + covariates, with collinearity checks."""
    import statsmodels.api as sm

    sub = df[df[group_col].isin([ref_level, test_level])].copy()
    sub["_is_test"] = (sub[group_col] == test_level).astype(np.float64)

    design_cols = ["_is_test"]
    for cov in covariates:
        if cov not in sub.columns:
            continue
        series = sub[cov]
        if pd.api.types.is_numeric_dtype(series):
            col_name = cov
            sub[col_name] = series.astype(np.float64)
        else:
            # Binary encode categorical covariate (e.g., sex: F=0, M=1)
            uniq = sorted(series.dropna().astype(str).unique().tolist())
            if len(uniq) < 2:
                continue
            col_name = f"{cov}_is_{uniq[-1]}"
            sub[col_name] = (series.astype(str) == uniq[-1]).astype(np.float64)
        design_cols.append(col_name)

    sub = sub.dropna(subset=[score_col] + design_cols)
    y = sub[score_col].to_numpy(dtype=np.float64)
    X = sm.add_constant(sub[design_cols].astype(np.float64), has_constant="add")
    rank = int(np.linalg.matrix_rank(X.to_numpy()))
    n_obs, n_params = X.shape
    cond = float(np.linalg.cond(X.to_numpy())) if rank == n_params else float("inf")
    df_resid = n_obs - rank

    warning = ""
    if rank < n_params:
        warning = f"rank_deficient (rank={rank} < params={n_params})"
    elif cond > 100.0:
        warning = f"high_collinearity (cond={cond:.1f})"
    if df_resid < 1:
        return {
            "n_obs": n_obs,
            "df_resid": df_resid,
            "coef_test": float("nan"),
            "se_test": float("nan"),
            "p_one_sided": float("nan"),
            "condition_number": cond,
            "warning": warning or "insufficient_df",
        }

    fit = sm.OLS(y, X).fit()
    coef = float(fit.params["_is_test"])
    se = float(fit.bse["_is_test"])
    t_val = float(fit.tvalues["_is_test"])
    if not np.isfinite(t_val):
        p_one = float("nan")
    elif direction == "greater":
        p_one = float(stats.t.sf(t_val, df_resid))
    else:
        p_one = float(stats.t.cdf(t_val, df_resid))

    return {
        "n_obs": int(n_obs),
        "df_resid": int(df_resid),
        "coef_test": coef,
        "se_test": se,
        "p_one_sided": p_one,
        "condition_number": cond,
        "warning": warning,
    }


def random_effects_meta(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, float]:
    """DerSimonian-Laird random-effects meta-analysis with I^2."""
    y = np.asarray(effects, dtype=np.float64)
    s = np.asarray(ses, dtype=np.float64)
    w = 1.0 / (s ** 2)
    k = len(y)
    if k == 0:
        raise ValueError("Empty effects array.")
    if k == 1:
        return {"pooled_effect": float(y[0]), "pooled_se": float(s[0]), "tau2": 0.0, "I2": 0.0, "Q": 0.0}

    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / c) if c > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    i2 = max(0.0, 100.0 * (Q - df) / Q) if Q > 0 else 0.0
    return {"pooled_effect": mu_re, "pooled_se": se_re, "tau2": float(tau2), "I2": float(i2), "Q": Q}
