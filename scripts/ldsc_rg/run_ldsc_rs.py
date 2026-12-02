#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LDSC 遗传相关性流水线（ldsc-rs Rust 版，修复版）
================================================
- 数据源：FinnGen R12（GRCh38，beta=log(OR)，alt=effect allele）
- 参考：1000G EUR LD score（eur_w_ld_chr/）
- 工具：ldsc_rs/ldsc.exe

关键修正（相对旧版）：
  1) Rust 版 rg 输出在 stdout（不是 .log 文件）→ 直接 capture stdout 解析
  2) --rg a,b,c,... 只算「第一个 vs 其余」→ 分批循环覆盖全部 C(n,2) 配对
"""
import os
import sys
import csv
import subprocess
import urllib.request
import ssl
import time as _t

HERE = os.path.dirname(os.path.abspath(__file__))
LDSC = os.path.join(HERE, "ldsc_rs", "ldsc.exe")
CONFIG = os.path.join(HERE, "config_traits.csv")
DATA = os.path.join(HERE, "data")
MUNGED = os.path.join(HERE, "munged")
LD_CHR = os.path.join(HERE, "eur_w_ld_chr")
SNPLIST = os.path.join(LD_CHR, "w_hm3.snplist")
OUT = os.path.join(HERE, "results")
BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{}.gz"

AXES = {
    "epithelial_cancer": ["bladder__BLCA", "breast__BRCA", "uterus__Endometrioid",
                          "lung__LUAD", "colorectum__CRC", "stomach__STAD"],
    "gi_tract": ["colorectum__CRC", "stomach__STAD", "colorectum__Adenoma",
                 "colorectum__UC", "colorectum__CD"],
}

CTX = ssl.create_default_context(); CTX.check_hostname = False; CTX.verify_mode = ssl.CERT_NONE


def log(m):
    print(f"[LDSC] {m}", flush=True)


def load_config():
    with open(CONFIG, newline="", encoding="utf-8-sig") as f:
        return {r["key"]: {k: (v or "").strip() for k, v in r.items()}
                for r in csv.DictReader(f)}


def _head_size(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    resp = urllib.request.urlopen(req, timeout=60, context=CTX)
    return int(resp.headers.get("Content-Length", 0))


def dl(url, out):
    """Range 断点续传 + 完整性校验 + 重试。"""
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if os.path.exists(out):
        try:
            if _head_size(url) == os.path.getsize(out):
                return out
        except Exception:
            pass
        os.remove(out)
    part = out + ".part"
    for _ in range(100):
        resume = os.path.getsize(part) if os.path.exists(part) else 0
        headers = {"User-Agent": "Mozilla/5.0"}
        if resume > 0:
            headers["Range"] = f"bytes={resume}-"
        try:
            req = urllib.request.Request(url, headers=headers)
            resp = urllib.request.urlopen(req, timeout=600, context=CTX)
            status = getattr(resp, "status", 200)
            clen = int(resp.headers.get("Content-Length", 0))
            full = resume + clen if status == 206 else clen
            mode = "ab" if status == 206 else "wb"
            with open(part, mode) as f:
                while True:
                    b = resp.read(1 << 20)
                    if not b:
                        break
                    f.write(b)
            done = os.path.getsize(part)
            if full and done >= full:
                os.replace(part, out)
                log(f"完成 {os.path.basename(out)} ({done/1e6:.0f} MB)")
                return out
            _t.sleep(3)
        except Exception as e:
            log(f"  异常 {e.__class__.__name__}: {str(e)[:50]}")
            _t.sleep(5)
    raise RuntimeError(f"下载失败: {url}")


def munge(cfg):
    prefix = os.path.join(MUNGED, cfg["key"])
    if os.path.exists(prefix + ".sumstats.gz"):
        return prefix + ".sumstats.gz"
    raw = os.path.join(DATA, cfg["key"] + ".gz")
    os.makedirs(MUNGED, exist_ok=True)
    cmd = [LDSC, "munge-sumstats", "--sumstats", raw, "--out", prefix,
           "--snp", "rsids", "--a1", "alt", "--a2", "ref", "--p", "pval",
           "--signed-sumstats", "beta,0",
           "--N-cas", cfg["N_cas"], "--N-con", cfg["N_con"],
           "--merge-alleles", SNPLIST]
    log(f"munge {cfg['key']} ...")
    subprocess.run(cmd, check=True)
    return prefix + ".sumstats.gz"


def run_rg_batch(paths):
    """--rg 第一个 vs 其余；返回 parsed rows。"""
    cmd = [LDSC, "rg", "--rg", ",".join(paths),
           "--ref-ld-chr", LD_CHR + os.sep,
           "--w-ld-chr", LD_CHR + os.sep,
           "--out", os.path.join(OUT, "_tmp")]
    r = subprocess.run(cmd, capture_output=True, text=True)
    return parse_summary(r.stdout)


def parse_summary(stdout):
    rows = []
    in_summary = False
    for line in stdout.split("\n"):
        s = line.strip()
        if s.startswith("Summary of Genetic Correlation Results"):
            in_summary = True
            continue
        if in_summary and s and not s.startswith("p1"):
            parts = s.split()
            if len(parts) >= 6 and parts[0].endswith(".sumstats.gz"):
                a = os.path.basename(parts[0]).replace(".sumstats.gz", "")
                b = os.path.basename(parts[1]).replace(".sumstats.gz", "")
                try:
                    rg = float(parts[2]); se = float(parts[3]); p = float(parts[5])
                except (ValueError, IndexError):
                    continue
                rows.append({"A": a, "B": b, "rg": rg, "se": se, "p": p})
    return rows


def write_csv(rows, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["trait_A", "trait_B", "rg", "se", "p"])
        for r in rows:
            w.writerow([r["A"], r["B"], r["rg"], r["se"], r["p"]])
    log(f"结果表: {path} ({len(rows)} 对)")


def heatmap(rows, traits, path, title):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(traits)
    M = np.full((n, n), np.nan)
    for r in rows:
        try:
            i, j = traits.index(r["A"]), traits.index(r["B"])
        except ValueError:
            continue
        M[i, j] = M[j, i] = r["rg"]
    fig, ax = plt.subplots(figsize=(max(6, n * 0.85), max(5, n * 0.75)))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels([t.split("__")[1] for t in traits], rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels([t.split("__")[1] for t in traits], fontsize=8)
    for i in range(n):
        for j in range(n):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center", fontsize=7, color="k")
    plt.colorbar(im, label="genetic correlation (rg)")
    ax.set_title(title, fontsize=11)
    plt.tight_layout()
    plt.savefig(path, dpi=150)
    plt.close()
    log(f"热图: {path}")


def main():
    cfg_all = load_config()
    for d in (DATA, MUNGED, OUT):
        os.makedirs(d, exist_ok=True)

    for ax, keys in AXES.items():
        log(f"\n===== 轴: {ax} ({len(keys)} traits) =====")
        # 1) 下载
        for k in keys:
            dl(BASE.format(cfg_all[k]["endpoint"]), os.path.join(DATA, k + ".gz"))
        # 2) munge
        munged = [munge(cfg_all[k]) for k in keys]
        # 3) 全部两两（分批：每次"第一个 vs 其余"）
        rows = []
        n = len(keys)
        for i in range(n - 1):
            rows.extend(run_rg_batch(munged[i:]))
            log(f"  {ax}: 已完成 {len(rows)}/{n*(n-1)//2} 对")
        write_csv(rows, os.path.join(OUT, ax, f"{ax}_rg_all_pairs.csv"))
        heatmap(rows, keys, os.path.join(OUT, ax, f"{ax}_rg_heatmap.png"),
                f"{ax}: pairwise genetic correlation")
        # 4) 癌 vs 非癌 交叉（消化道轴，作为 all_pairs 的过滤视图）
        types = {k: cfg_all[k]["type"] for k in keys}
        if set(types.values()) & {"noncancer", "precancerous"}:
            cross = [r for r in rows
                     if types[r["A"]] == "cancer" and types[r["B"]] in ("noncancer", "precancerous")
                     or types[r["B"]] == "cancer" and types[r["A"]] in ("noncancer", "precancerous")]
            write_csv(cross, os.path.join(OUT, ax, f"{ax}_rg_cancer_vs_noncancer.csv"))

    log("\n全部完成。")


if __name__ == "__main__":
    main()
