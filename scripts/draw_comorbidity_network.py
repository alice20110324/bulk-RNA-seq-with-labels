#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""共病网络图：节点=疾病，边=相似度，颜色=模块。"""
import numpy as np
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from scipy.stats import rankdata
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.manifold import MDS

# 加载
d = np.load("comorbidity_deg/disease_log2FC.npz")
LFC = d["lfc"]; names = d["diseases"]; organs = d["organs"]; labels = d["labels"]
n = len(names)

# rank 相关相似度
Lr = np.apply_along_axis(rankdata, 1, LFC)
Lr = (Lr - Lr.mean(1, keepdims=True)) / (Lr.std(1, keepdims=True) + 1e-9)
S = np.corrcoef(Lr)
np.fill_diagonal(S, 0)

# 层次聚类 → 模块
dist = 1 - S
np.fill_diagonal(dist, 0)
Z = linkage(dist[np.triu_indices(n, 1)], method="average")
k = 6  # 模块数
clusters = fcluster(Z, k, criterion="maxclust")

# 模块配色
cmap = plt.cm.tab10
colors = [cmap((c - 1) % 10) for c in clusters]

# MDS 布局（放大间距）
mds = MDS(n_components=2, dissimilarity="precomputed", random_state=42)
pos = mds.fit_transform(dist)
# 拉开布局
pos = pos * 1.5

# 画图
fig, ax = plt.subplots(figsize=(20, 16), dpi=140)

# 边：只画 top 相似度（跨模块 + 同模块强边），控制密度
edge_thresh = 0.55
for i in range(n):
    for j in range(i + 1, n):
        s = S[i, j]
        if s >= edge_thresh:
            alpha = min(1.0, (s - edge_thresh) / 0.25)
            lw = 0.4 + (s - edge_thresh) * 2.5
            ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]],
                    color="#555555", lw=lw, alpha=alpha * 0.7, zorder=1)

# 节点（大小按连接度）
deg = (S >= edge_thresh).sum(axis=1)
sizes = 250 + deg * 18
ax.scatter(pos[:, 0], pos[:, 1], c=colors, s=sizes, edgecolors="black",
           linewidths=1.0, zorder=3, alpha=0.95)

# 标签（深色描边白字，提升可读性）
for i in range(n):
    lab = labels[i]
    ax.annotate(lab, (pos[i, 0], pos[i, 1]), fontsize=6.2,
                ha="center", va="center", zorder=4, color="white",
                fontweight="bold", path_effects=[pe.withStroke(linewidth=1.8, foreground="black")])

ax.set_title("Disease Molecular Comorbidity Network\n"
             f"{n} diseases | colored by molecular module | edges = similarity ≥ {edge_thresh}",
             fontsize=13, pad=12)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)

# 图例：模块 → 代表性器官
import collections
mod_org = collections.defaultdict(set)
for c, o in zip(clusters, organs):
    mod_org[c].add(o)
handles = []
for c in sorted(set(clusters)):
    handles.append(plt.Line2D([0], [0], marker="o", color="w",
                              markerfacecolor=cmap((c - 1) % 10),
                              markersize=10, label=f"Module {c}: {', '.join(sorted(mod_org[c]))}"))
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8, frameon=False)

plt.tight_layout()
out = "comorbidity_network.png"
plt.savefig(out, bbox_inches="tight", facecolor="white")
print(f"saved {out}")
print(f"模块数 {k}, 各模块疾病数: {collections.Counter(clusters)}")
import os
print("OUTPUT=" + os.path.abspath(out))
