#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
两样本孟德尔随机化（Two-sample MR）—— pandas 分块版
====================================================
- 数据：FinnGen R12（已下载，beta=log(OR)）
- IV：暴露 GWAS p<5e-8 的 SNP，1Mb 距离 clump
- 方法：IVW（主）、MR-Egger、加权中位数
- 敏感性：Cochran's Q、Egger 截距
"""
import os
import csv
import math
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "results", "mr")

FILES = {
    "colorectum__CRC": "colorectum__CRC.gz",
    "colorectum__Adenoma": "colorectum__Adenoma.gz",
    "colorectum__UC": "colorectum__UC.gz",
    "colorectum__CD": "colorectum__CD.gz",
}

COLS = ["#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta", "af_alt"]
P_THRESH = 5e-8
CLUMP_KB = 1000


def log(m):
    print(f"[MR] {m}", flush=True)


def read_gwas(gz_path, p_thresh=None, rsid_set=None):
    """pandas 分块读取 FinnGen gz，返回 dict rsid->字段。"""
    out = {}
    for chunk in pd.read_csv(gz_path, sep="\t", usecols=COLS,
                             chunksize=2_000_000, compression="gzip",
                             low_memory=False, dtype={"#chrom": str}):
        if p_thresh is not None:
            chunk = chunk[chunk["pval"] < p_thresh]
        if rsid_set is not None:
            chunk = chunk[chunk["rsids"].isin(rsid_set)]
        if len(chunk) == 0:
            continue
        chunk = chunk.dropna(subset=["beta", "sebeta", "af_alt"])
        for rsid, chrom, pos, ref, alt, p, b, se, af in zip(
                chunk["rsids"], chunk["#chrom"], chunk["pos"], chunk["ref"],
                chunk["alt"], chunk["pval"], chunk["beta"], chunk["sebeta"],
                chunk["af_alt"]):
            out[rsid] = {"chr": str(chrom), "pos": int(pos), "ref": ref, "alt": alt,
                         "beta": float(b), "se": float(se), "p": float(p), "af": float(af)}
    return out


def clump(snps):
    kept = []
    for rsid in sorted(snps, key=lambda k: snps[k]["p"]):
        s = snps[rsid]
        if all(snps[k]["chr"] != s["chr"] or abs(snps[k]["pos"] - s["pos"]) > CLUMP_KB * 1000
               for k in kept):
            kept.append(rsid)
    return kept


def harmonize(exp_snps, out_snps):
    rows = []
    for rsid in exp_snps:
        if rsid not in out_snps:
            continue
        e, o = exp_snps[rsid], out_snps[rsid]
        beta_out = o["beta"]
        a1e, a2e, a1o, a2o = e["alt"], e["ref"], o["alt"], o["ref"]
        if a1e == a1o and a2e == a2o:
            pass
        elif a1e == a2o and a2e == a1o:
            beta_out = -beta_out
        elif (a1e + a2e) in ("AT", "TA", "CG", "GC"):
            if abs(e["af"] - (1 - o["af"])) < abs(e["af"] - o["af"]):
                beta_out = -beta_out
            if 0.4 < e["af"] < 0.6:
                continue
        else:
            continue
        rows.append((rsid, e["beta"], e["se"], beta_out, o["se"]))
    return rows


def norm_cdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def mr_analysis(rows):
    n = len(rows)
    beta_exp = np.array([r[1] for r in rows])
    se_exp = np.array([r[2] for r in rows])
    beta_out = np.array([r[3] for r in rows])
    se_out = np.array([r[4] for r in rows])
    beta_iv = beta_out / beta_exp
    se_iv = se_out / np.abs(beta_exp)
    w = 1 / se_iv ** 2

    beta_ivw = np.sum(beta_iv * w) / np.sum(w)
    se_ivw = 1 / np.sqrt(np.sum(w))
    z = beta_ivw / se_ivw
    p_ivw = 2 * (1 - norm_cdf(abs(z)))
    q = np.sum(w * (beta_iv - beta_ivw) ** 2)
    q_p = stats.chi2.sf(q, n - 1) if n > 1 else 1.0

    # 随机效应（Q 显著时）
    if q_p < 0.05 and n > 1:
        tau2 = max(0, (q - (n - 1)) / (np.sum(w) - np.sum(w**2) / np.sum(w)))
        w_re = 1 / (se_iv**2 + tau2)
        b_re = np.sum(beta_iv * w_re) / np.sum(w_re)
        se_re = 1 / np.sqrt(np.sum(w_re))
        p_re = 2 * (1 - norm_cdf(abs(b_re / se_re)))
        beta_ivw, se_ivw, p_ivw = b_re, se_re, p_re

    # Egger
    if n >= 3:
        w_egg = 1 / se_out ** 2
        X = np.column_stack([np.ones(n), beta_exp])
        W = np.diag(w_egg)
        try:
            coef = np.linalg.solve(X.T @ W @ X, X.T @ W @ beta_out)
            resid = beta_out - X @ coef
            cov = (np.sum(w_egg * resid**2) / (n - 2)) * np.linalg.inv(X.T @ W @ X)
            e_slope, e_int = coef[1], coef[0]
            e_se, i_se = np.sqrt(cov[1, 1]), np.sqrt(cov[0, 0])
            e_p = 2 * (1 - norm_cdf(abs(e_slope / e_se)))
            i_p = 2 * (1 - norm_cdf(abs(e_int / i_se)))
        except np.linalg.LinAlgError:
            e_slope = e_se = e_p = e_int = i_se = i_p = np.nan
    else:
        e_slope = e_se = e_p = e_int = i_se = i_p = np.nan

    # 加权中位数
    order = np.argsort(beta_iv)
    w_s = w[order]
    cum = np.cumsum(w_s) / np.sum(w_s)
    beta_wm = beta_iv[order][np.searchsorted(cum, 0.5)]
    se_wm = se_ivw  # 近似

    return {"n_snp": n, "ivw_beta": beta_ivw, "ivw_se": se_ivw, "ivw_p": p_ivw,
            "q": q, "q_p": q_p, "egger_beta": e_slope, "egger_se": e_se, "egger_p": e_p,
            "egger_int": e_int, "egger_int_se": i_se, "egger_int_p": i_p,
            "wm_beta": beta_wm, "wm_se": se_wm,
            "wm_p": 2 * (1 - norm_cdf(abs(beta_wm / se_wm))) if se_wm else np.nan}


def main():
    os.makedirs(OUT, exist_ok=True)
    pairs = [
        ("colorectum__UC", "colorectum__CRC"),
        ("colorectum__CD", "colorectum__CRC"),
        ("colorectum__Adenoma", "colorectum__CRC"),
        ("colorectum__UC", "colorectum__Adenoma"),
        ("colorectum__CD", "colorectum__Adenoma"),
    ]
    results = []
    exp_cache = {}

    def read_exp(key):
        if key not in exp_cache:
            log(f"读取暴露 {key} (p<5e-8) ...")
            exp_cache[key] = read_gwas(os.path.join(DATA, FILES[key]), p_thresh=P_THRESH)
        return exp_cache[key]

    def read_out(key, rsids):
        log(f"读取结局 {key} (匹配 {len(rsids)} 个 IV) ...")
        return read_gwas(os.path.join(DATA, FILES[key]), rsid_set=set(rsids))

    for exp, outc in pairs:
        log(f"\n===== MR: {exp} → {outc} =====")
        exp_all = read_exp(exp)
        iv = clump(exp_all)
        log(f"  暴露显著 SNP: {len(exp_all)}, clump 后 IV: {len(iv)}")
        out_snps = read_out(outc, iv)
        rows = harmonize({r: exp_all[r] for r in iv}, out_snps)
        log(f"  harmonize 后: {len(rows)} SNP")
        if len(rows) < 2:
            log("  IV 不足，跳过")
            continue
        res = mr_analysis(rows)
        res.update(exposure=exp, outcome=outc)
        results.append(res)
        or_ = np.exp(res["ivw_beta"])
        print(f"  IVW: beta={res['ivw_beta']:.4f} (OR={or_:.2f}), p={res['ivw_p']:.3e}, n={res['n_snp']}")
        print(f"  Egger: beta={res['egger_beta']:.4f}, p={res['egger_p']:.3e}, 截距p={res['egger_int_p']:.3e}")
        print(f"  Q={res['q']:.1f} (p={res['q_p']:.3e})")

    if results:
        path = os.path.join(OUT, "mr_results.csv")
        with open(path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["exposure", "outcome", "n_snp", "method", "beta", "se", "p",
                        "OR", "OR_lo", "OR_hi"])
            for r in results:
                for m in ["ivw", "egger", "wm"]:
                    b = r[f"{m}_beta"]; se = r[f"{m}_se"]; p = r[f"{m}_p"]
                    if pd.isna(b):
                        continue
                    or_ = np.exp(b)
                    w.writerow([r["exposure"], r["outcome"], r["n_snp"], m.upper(),
                                round(b, 4), round(se, 4), f"{p:.3e}",
                                round(or_, 2), round(np.exp(b - 1.96 * se), 2),
                                round(np.exp(b + 1.96 * se), 2)])
        log(f"\n结果已保存: {path}")


if __name__ == "__main__":
    main()
