#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""对归一化表达数据做二组差异分析：log2(x+1) + Welch t检验 + BH FDR。"""
import csv, os, sys
import numpy as np
import pandas as pd
from scipy import stats

PROJ = sys.argv[1]          # e.g. ADPKD
INFILE = sys.argv[2]        # labeled csv path
DISEASE = sys.argv[3]       # disease label
OUTDIR = "deg_analysis"

os.makedirs(OUTDIR, exist_ok=True)

with open(INFILE, encoding="utf-8-sig") as f:
    r = csv.reader(f)
    header = next(r)
    rows = list(r)

labels = [row[0] for row in rows]
genes = header[4:]
n = len(rows)

mat = np.zeros((n, len(genes)), dtype=np.float64)
for i, row in enumerate(rows):
    for j, v in enumerate(row[4:]):
        try:
            mat[i, j] = float(v)
        except Exception:
            mat[i, j] = 0.0

# log2(x+1)
mat_log = np.log2(mat + 1.0)

d_idx = np.array([i for i, l in enumerate(labels) if l == DISEASE])
n_idx = np.array([i for i, l in enumerate(labels) if l == "Normal"])
print(f"{PROJ}: {len(d_idx)} {DISEASE} vs {len(n_idx)} Normal, {len(genes)} 基因", flush=True)

# 过滤：至少在两组中位表达非全零
keep = []
for j in range(len(genes)):
    a = mat_log[d_idx, j]
    b = mat_log[n_idx, j]
    if np.median(a) > 0 or np.median(b) > 0:
        keep.append(j)
print(f"过滤后基因: {len(keep)}/{len(genes)}", flush=True)

results = []
for j in keep:
    a = mat_log[d_idx, j]
    b = mat_log[n_idx, j]
    lfc = np.mean(a) - np.mean(b)
    if np.std(a) == 0 and np.std(b) == 0:
        t, p = 0.0, 1.0
    else:
        t, p = stats.ttest_ind(a, b, equal_var=False)
    results.append((genes[j], lfc, t, p))

df = pd.DataFrame(results, columns=["gene", "log2FoldChange", "t", "pvalue"])
# BH FDR（手动实现）
from scipy import stats as _s
p = df["pvalue"].values
n = len(p)
order = np.argsort(p)
p_sorted = p[order]
q = np.ones(n)
for i in range(n - 1, -1, -1):
    q[i] = min(p_sorted[i] * n / (i + 1), q[i + 1] if i + 1 < n else 1.0)
padj = np.ones(n)
for i in range(n):
    padj[order[i]] = min(1.0, q[i])
df["padj"] = padj
df = df.sort_values("padj")

out = os.path.join(OUTDIR, f"{PROJ}_{DISEASE}_vs_Normal_DEG.csv")
df.to_csv(out, index=False, encoding="utf-8-sig")
sig = df[df["padj"] < 0.05]
print(f"{PROJ}: padj<0.05 共 {len(sig)} (上调 {(sig['log2FoldChange']>0).sum()} / 下调 {(sig['log2FoldChange']<0).sum()})", flush=True)
print(f"saved {out}", flush=True)
