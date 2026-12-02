#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""统一所有 labeled 数据集为 log2(CPM+1)，输出对齐合并矩阵。"""
import glob, os
import numpy as np
import pandas as pd
from collections import Counter

SKIP = {
    "GASTRIC_Correa_labeled.csv",
    "LIVER_METABOLISM_labeled.csv",
    "merged_sample_groups_labeled.csv",
    "log2CPM_merged_combat_labeled.csv",
    "UTERUS_UCEC_corrected_labeled.csv",
}
NO_SCALE_INFER = {
    "CKD_glomerulus_labeled.csv": "raw_counts",
    "CKD_tubulointerstitium_labeled.csv": "raw_counts",
    "CKD_whole_kidney_labeled.csv": "raw_counts",
    "HN_merged_labeled.csv": "raw_counts",
    "LIVER_METABOLISM_corrected_labeled.csv": "normalized_counts",
}

files = [f for f in glob.glob("**/*_labeled.csv", recursive=True)
         if "deg_analysis" not in f and os.path.basename(f) not in SKIP]
print(f"文件数 {len(files)}", flush=True)

def get_g0(h):
    """稳健检测基因列起点：最后一个元数据列的下一位"""
    meta_cols = {"label", "sample", "dataset", "etiology", "disease_detail", "scale", "batch_site", "gender"}
    g0 = 0
    for i, c in enumerate(h):
        if c in meta_cols:
            g0 = i + 1
    return g0

# ---- Pass 1: 元信息 + 基因交集 ----
meta = []
seen = set()
gene_sets = []
layouts = {}
for f in files:
    base = os.path.basename(f)
    with open(f, encoding="utf-8-sig") as fh:
        h = fh.readline().rstrip("\n").split(",")
    g0 = get_g0(h)
    li = h.index("label") if "label" in h else 0
    samp_i = h.index("sample") if "sample" in h else 1
    di = h.index("dataset") if "dataset" in h else -1
    si = h.index("scale") if "scale" in h else -1
    has_scale = si >= 0
    layouts[f] = (g0, samp_i, si, has_scale, h[g0:])
    gene_sets.append(set(h[g0:]))
    # 按列名读取元信息（健壮，避免 BOM/列序问题）
    want = [c for c in ["label", "sample", "dataset", "scale"] if c in h]
    dfm = pd.read_csv(f, usecols=want, keep_default_na=False, low_memory=False)
    has_s = "sample" in dfm.columns
    has_l = "label" in dfm.columns
    has_d = "dataset" in dfm.columns
    has_sc = "scale" in dfm.columns
    for _, row in dfm.iterrows():
        sample = str(row["sample"]) if has_s else str(row.iloc[1])
        if sample in seen:
            continue
        seen.add(sample)
        label = str(row["label"]) if has_l else ""
        dataset = str(row["dataset"]) if has_d else base
        scale = str(row["scale"]) if has_sc else NO_SCALE_INFER.get(base, "raw_counts")
        meta.append((sample, label, dataset, scale, f))

n = len(meta)
print(f"样本数 {n}", flush=True)

inter = set(gene_sets[0])
for gs in gene_sets[1:]:
    inter &= gs
genes = sorted(inter)
print(f"基因交集 {len(genes)}", flush=True)

# ---- Pass 2: 构建矩阵 ----
mat = np.zeros((n, len(genes)), dtype=np.float32)
sample2row = {m[0]: i for i, m in enumerate(meta)}
scale_map = {m[0]: m[3] for m in meta}

for f in files:
    base = os.path.basename(f)
    g0, samp_i, si, has_scale, genes_f = layouts[f]
    df = pd.read_csv(f, keep_default_na=False, low_memory=False)
    gene_block = df.iloc[:, g0:]
    # 快速转 float（向量化）
    try:
        G = gene_block.to_numpy(dtype=np.float32, na_value=0.0)
    except Exception:
        G = gene_block.apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=np.float32)
    gpos = {g: k for k, g in enumerate(genes_f)}
    file_idx = np.array([gpos[g] for g in genes])
    samp_col = df.columns[samp_i]
    for r_i, sample in enumerate(df[samp_col].values):
        sample = str(sample)
        if sample not in sample2row:
            continue
        mrow = sample2row[sample]
        scale = scale_map.get(sample, NO_SCALE_INFER.get(base, "raw_counts"))
        v = G[r_i]
        if scale == "raw_counts":
            total = v.sum()
            cpmf = 1e6 / total if total > 0 else 1.0
            conv = np.log2(v * cpmf + 1.0)
        elif scale == "log2_CPM":
            conv = v
        else:
            conv = np.log2(np.maximum(v, 0.0) + 1.0)
        mat[mrow] = conv[file_idx]

print("矩阵构建完成", flush=True)

np.savez_compressed("log2CPM_merged.npz", mat=mat)
with open("log2CPM_merged_genes.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(genes))
with open("log2CPM_merged_metadata.csv", "w", newline="", encoding="utf-8-sig") as f:
    f.write("sample,label,dataset,scale\n")
    for sample, label, dataset, scale, ff in meta:
        f.write(f"{sample},{label},{dataset},{scale}\n")

print(f"矩阵形状: {mat.shape}", flush=True)
print(f"label 分布: {dict(Counter(m[1] for m in meta))}", flush=True)
print(f"scale 分布: {dict(Counter(m[3] for m in meta))}", flush=True)
print("saved: log2CPM_merged.npz / log2CPM_merged_genes.txt / log2CPM_merged_metadata.csv", flush=True)
