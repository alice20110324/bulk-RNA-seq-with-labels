#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LDSC 遗传相关性（rg）可复现流水线
====================================

用途：对「跨器官上皮癌轴」和「消化道轴」的两两疾病做遗传相关性分析，
用"共享遗传病因"佐证转录组发现的"共享分子机制"。

三步（与 LD Score Regression 标准流程一致）：
  1) 预处理（munge_sumstats）：把 GWAS summary statistics 转成 LDSC 输入格式
  2) 参考 LD score：自动下载 1000G EUR 参考（若缺失）
  3) 遗传相关（--rg）：轴内两两配对，输出 rg / SE / p / h2

设计要点（与转录组结论对齐）：
  - 消化道轴混有「癌 + 非癌」，脚本会额外拆「癌 vs 非癌」交叉分析，
    避免"细胞周期"信号把结果淹没（对应 transcriptomic 层"拆开富集"的逻辑）。
  - 无公开 GWAS 的性状（如胃黏膜肠上皮化生）会自动跳过并在报告中标注。

依赖：python3 + 已安装 ldsc（或脚本自动 git clone）+ matplotlib
运行：python run_ldsc_rg.py
"""
import os
import sys
import csv
import subprocess
import urllib.request
import glob
import re
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = os.path.join(HERE, "config_traits.csv")
DATA = os.path.join(HERE, "data")            # 原始 sumstats
MUNGE = os.path.join(HERE, "munged")         # munge 后 .sumstats.gz
LDSC_DIR = os.path.join(HERE, "ldsc")
LD_SCORES = os.path.join(HERE, "eur_w_ld_chr")  # 参考 LD score 根目录
OUT = os.path.join(HERE, "results")

# 两个轴（key 必须与 config_traits.csv 的 key 一致）
AXES = {
    "epithelial_cancer": ["bladder__BLCA", "breast__BRCA", "uterus__Endometrioid",
                          "uterus__Serous", "lung__LUAD", "lung__LUSC"],
    "gi_tract": ["colorectum__CRC", "colorectum__COAD", "colorectum__READ",
                 "colorectum__Adenoma", "colorectum__UC", "colorectum__CD",
                 "stomach__STAD", "stomach__Intestinal_type", "stomach__Diffuse_type",
                 "stomach__Intestinal_metaplasia"],
}

GWAS_MUNGE_KW = ["--N-col", "N", "--snp", "rsids", "--a1", "alt", "--a2", "ref",
                 "--p", "pval", "--signed-sumstats", "beta", "0"]


def log(msg):
    print(f"[LDSC-RG] {msg}", flush=True)


def load_config():
    traits = []
    with open(CONFIG, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            row = {k: (v or "").strip() for k, v in row.items()}
            row["available"] = row["source"].upper() != "CUSTOM"
            traits.append(row)
    return {t["key"]: t for t in traits}


def sh(cmd, **kw):
    log("$ " + " ".join(cmd))
    return subprocess.run(cmd, check=True, **kw)


def ensure_ldsc():
    if os.path.exists(os.path.join(LDSC_DIR, "ldsc.py")):
        return
    log("clone ldsc ...")
    if shutil.which("git") is None:
        sys.exit("需要 git 来 clone ldsc；请先安装或手动下载 "
                 "https://github.com/bulik/ldsc 到 ldsc/")
    sh(["git", "clone", "--depth", "1", "https://github.com/bulik/ldsc.git", LDSC_DIR])


def ensure_ld_scores():
    marker = os.path.join(LD_SCORES, "eur_w_ld_chr", "1.l2.ldscore.gz")
    if os.path.exists(marker):
        return
    log("下载 1000G EUR 参考 LD score ...")
    url = ("https://data.broadinstitute.org/alkesgroup/LDSCORE/"
           "eur_w_ld_chr.tar.bz2")
    tar = os.path.join(HERE, "eur_w_ld_chr.tar.bz2")
    if not os.path.exists(tar):
        urllib.request.urlretrieve(url, tar)
    sh(["tar", "-xjf", tar, "-C", HERE])
    log("LD score 就绪")


def download_sumstats(cfg):
    key = cfg["key"]
    if not cfg.get("url"):
        return None
    local = os.path.join(DATA, f"{key}.gz")
    os.makedirs(DATA, exist_ok=True)
    if not os.path.exists(local):
        log(f"下载 {cfg['label']} -> {local}")
        urllib.request.urlretrieve(cfg["url"], local)
    return local


def munge(cfg, raw):
    key = cfg["key"]
    out_prefix = os.path.join(MUNGE, key)
    if os.path.exists(out_prefix + ".sumstats.gz"):
        return out_prefix + ".sumstats.gz"
    os.makedirs(MUNGE, exist_ok=True)
    log(f"munge {cfg['label']} ({key}) ...")
    cmd = ["python", os.path.join(LDSC_DIR, "munge_sumstats.py"),
           "--sumstats", raw, "--out", out_prefix] + GWAS_MUNGE_KW
    sh(cmd)
    return out_prefix + ".sumstats.gz"


def run_rg(munged_paths, names, tag):
    """两两 --rg，返回 (结果行列表, log 目录)"""
    log_dir = os.path.join(OUT, tag, "logs")
    os.makedirs(log_dir, exist_ok=True)
    rows = []
    n = len(munged_paths)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = munged_paths[i], munged_paths[j]
            na, nb = names[i], names[j]
            logfile = os.path.join(log_dir, f"{na}__{nb}.log")
            cmd = ["python", os.path.join(LDSC_DIR, "ldsc.py"),
                   "--rg", a + "," + b,
                   "--ref-ld-chr", os.path.join(LD_SCORES, "eur_w_ld_chr"),
                   "--w-ld-chr", os.path.join(LD_SCORES, "eur_w_ld_chr"),
                   "--out", logfile.replace(".log", "")]
            sh(cmd)
            rows.append(parse_rg_log(logfile, na, nb))
    return rows


def parse_rg_log(logfile, na, nb):
    rg = se = p = None
    with open(logfile, encoding="utf-8", errors="ignore") as f:
        txt = f.read()
    m = re.search(r"Genetic Correlation:\s*(-?[\d.]+)\s*\(\s*([\d.]+)\s*\)", txt)
    if m:
        rg, se = float(m.group(1)), float(m.group(2))
    m = re.search(r"P:\s*([\d.eE-]+)", txt)
    if m:
        p = float(m.group(1))
    return {"A": na, "B": nb, "rg": rg, "se": se, "p": p}


def write_csv(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["trait_A", "trait_B", "rg", "se", "p", "fdr"])
        # Benjamini-Hochberg FDR
        ps = [r["p"] for r in rows if r["p"] is not None]
        ps_sorted = sorted(ps)
        def fdr(p):
            if p is None:
                return None
            rank = ps_sorted.index(p) + 1
            q = p * len(ps) / rank
            return round(min(q, 1.0), 6)
        for r in rows:
            w.writerow([r["A"], r["B"], r["rg"], r["se"], r["p"], fdr(r["p"])])
    log(f"结果表已保存: {path} ({len(rows)} 对)")


def heatmap(rows, traits, path, title):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(traits)
    M = np.full((n, n), np.nan)
    for r in rows:
        i, j = traits.index(r["A"]), traits.index(r["B"])
        M[i, j] = M[j, i] = r["rg"]
    fig, ax = plt.subplots(figsize=(max(6, n * 0.9), max(5, n * 0.8)))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels(traits, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(traits, fontsize=8)
    for i in range(n):
        for j in range(n):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center",
                        fontsize=7, color="k")
    plt.colorbar(im, label="genetic correlation (rg)")
    ax.set_title(title, fontsize=11)
    plt.tight_layout()
    plt.savefig(path, dpi=150)
    plt.close()
    log(f"热图已保存: {path}")


def main():
    os.makedirs(OUT, exist_ok=True)
    cfg_all = load_config()
    ensure_ldsc()
    ensure_ld_scores()

    for ax, keys in AXES.items():
        log(f"\n{'='*60}\n轴: {ax} ({len(keys)} 个疾病)")
        # 可用性状
        avail = [(k, cfg_all[k]) for k in keys if cfg_all[k]["available"]]
        skipped = [k for k in keys if not cfg_all[k]["available"]]
        if skipped:
            log(f"跳过（无公开 GWAS）: {skipped}")

        munged, names = [], []
        for k, cfg in avail:
            raw = download_sumstats(cfg)
            if raw is None:
                continue
            mp = munge(cfg, raw)
            munged.append(mp)
            names.append(k)

        # (1) 全轴两两
        rows = run_rg(munged, names, ax)
        write_csv(rows, os.path.join(OUT, ax, f"{ax}_rg_all_pairs.csv"))
        heatmap(rows, names, os.path.join(OUT, ax, f"{ax}_rg_heatmap.png"),
                f"{ax}: pairwise genetic correlation")

        # (2) 癌 vs 非癌 拆分（仅对含非癌的轴，如消化道轴）
        types = [cfg_all[k]["type"] for k in names]
        if set(types) & {"noncancer", "precancerous"}:
            cancer_idx = [i for i, t in enumerate(types) if t == "cancer"]
            other_idx = [i for i, t in enumerate(types) if t in ("noncancer", "precancerous")]
            cross_rows = []
            for i in cancer_idx:
                for j in other_idx:
                    a, b = munged[i], munged[j]
                    na, nb = names[i], names[j]
                    logfile = os.path.join(OUT, ax, "logs", f"cross__{na}__{nb}.log")
                    cmd = ["python", os.path.join(LDSC_DIR, "ldsc.py"),
                           "--rg", a + "," + b,
                           "--ref-ld-chr", os.path.join(LD_SCORES, "eur_w_ld_chr"),
                           "--w-ld-chr", os.path.join(LD_SCORES, "eur_w_ld_chr"),
                           "--out", logfile.replace(".log", "")]
                    sh(cmd)
                    cross_rows.append(parse_rg_log(logfile, na, nb))
            write_csv(cross_rows, os.path.join(OUT, ax, f"{ax}_rg_cancer_vs_noncancer.csv"))
            log(f"癌 vs 非癌 交叉对: {len(cross_rows)} 对")

    log("\n全部完成。结果在 results/ 目录。")


if __name__ == "__main__":
    main()
