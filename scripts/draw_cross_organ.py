#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""跨器官共病网络：去掉同器官边，只保留跨器官连线，节点按器官着色。"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from scipy.stats import rankdata
from sklearn.manifold import MDS
import collections

d = np.load("comorbidity_deg/disease_log2FC.npz")
LFC = d["lfc"]; names = d["diseases"]; organs = d["organs"]; labels = d["labels"]
n = len(names)

# rank 相关相似度
Lr = np.apply_along_axis(rankdata, 1, LFC)
Lr = (Lr - Lr.mean(1, keepdims=True)) / (Lr.std(1, keepdims=True) + 1e-9)
S = np.corrcoef(Lr)
np.fill_diagonal(S, 0)

# 跨器官边（去掉同器官）
cross_S = S.copy()
for i in range(n):
    for j in range(n):
        if organs[i] == organs[j]:
            cross_S[i, j] = 0

# 距离（用原始S做布局，让同器官仍然靠拢，但只画跨器官边）
dist = 1 - S
np.fill_diagonal(dist, 0)
mds = MDS(n_components=2, dissimilarity="precomputed", random_state=42)
pos = mds.fit_transform(dist) * 1.6

# 器官配色
uniq_org = sorted(set(organs))
org_cmap = {o: plt.cm.tab20(i % 20) for i, o in enumerate(uniq_org)}
node_colors = [org_cmap[o] for o in organs]

fig, ax = plt.subplots(figsize=(20, 16), dpi=140)

# 跨器官边
thresh = 0.42
for i in range(n):
    for j in range(i + 1, n):
        s = cross_S[i, j]
        if s >= thresh:
            alpha = min(1.0, (s - thresh) / 0.25)
            lw = 0.5 + (s - thresh) * 3.5
            ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]],
                    color="#c0392b", lw=lw, alpha=alpha * 0.75, zorder=1)

# 节点
deg = (cross_S >= thresh).sum(axis=1)
sizes = 280 + deg * 30
ax.scatter(pos[:, 0], pos[:, 1], c=node_colors, s=sizes, edgecolors="black",
           linewidths=1.0, zorder=3, alpha=0.95)

# 标签
for i in range(n):
    ax.annotate(labels[i], (pos[i, 0], pos[i, 1]), fontsize=6.5,
                ha="center", va="center", zorder=4, color="white", fontweight="bold",
                path_effects=[pe.withStroke(linewidth=1.8, foreground="black")])

ax.set_title("Cross-organ Disease Comorbidity Network\n"
             f"only cross-organ edges (similarity ≥ {thresh}) | nodes colored by organ",
             fontsize=14, pad=12)
ax.set_xticks([]); ax.set_yticks([])
for sp in ax.spines.values():
    sp.set_visible(False)

handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=org_cmap[o],
                      markersize=11, label=o) for o in uniq_org]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8.5, frameon=False)

plt.tight_layout()
out = "comorbidity_network_cross_organ.png"
plt.savefig(out, bbox_inches="tight", facecolor="white")
print("saved", out)

# 跨器官共病对清单
pairs = []
for i in range(n):
    for j in range(i + 1, n):
        if organs[i] != organs[j] and cross_S[i, j] >= 0.55:
            pairs.append((cross_S[i, j], labels[i], organs[i], labels[j], organs[j]))
pairs.sort(reverse=True)
print("\n=== 高置信跨器官共病对（相似度≥0.55）===")
for s, a, oa, b, ob in pairs:
    print(f"  {s:.3f}  {a}({oa}) ↔ {b}({ob})")

# 孤立疾病（跨器官连接度=0 且同器官也弱）
print("\n=== 跨器官连接度（有多少跨器官强连接）===")
deg_cross = (cross_S >= 0.55).sum(axis=1)
for i in np.argsort(deg_cross):
    print(f"  {labels[i]:28s} ({organs[i]:14s}) 跨器官强连接 {deg_cross[i]} 条")

import os
print("\nOUTPUT=" + os.path.abspath(out))
