#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""两个共病轴的共享基因 + 通路富集（Enrichr API）。"""
import numpy as np
import urllib.request, urllib.parse, json, time, csv, os

d = np.load("comorbidity_deg/disease_log2FC.npz")
LFC = d["lfc"]; names = list(d["diseases"]); labels = list(d["labels"]); organs = list(d["organs"])
genes = [g for g in open("log2CPM_merged_genes.txt").read().split("\n") if g.strip()]

# 两个轴
AXES = {
    "epithelial_cancer": ["bladder__BLCA", "breast__BRCA", "uterus__Endometrioid",
                          "uterus__Serous", "lung__LUAD", "lung__LUSC"],
    "gi_tract": ["colorectum__CRC", "colorectum__COAD", "colorectum__READ",
                 "colorectum__Adenoma", "colorectum__UC", "colorectum__CD",
                 "stomach__STAD", "stomach__Intestinal_type", "stomach__Diffuse_type",
                 "stomach__Intestinal_metaplasia"],
}

def shared_genes(member_names, frac=0.7):
    idx = [names.index(m) for m in member_names]
    sub = LFC[idx, :]  # n_member x n_gene
    up_frac = (sub > 0.5).mean(axis=0)   # log2FC>0.5 视为上调
    down_frac = (sub < -0.5).mean(axis=0)
    up_genes = [genes[j] for j in range(len(genes)) if up_frac[j] >= frac]
    down_genes = [genes[j] for j in range(len(genes)) if down_frac[j] >= frac]
    # 按平均 log2FC 排序
    mean_lfc = sub.mean(axis=0)
    up_sorted = sorted([(g, mean_lfc[genes.index(g)]) for g in up_genes], key=lambda x: -x[1])
    down_sorted = sorted([(g, mean_lfc[genes.index(g)]) for g in down_genes], key=lambda x: x[1])
    return up_sorted, down_sorted

def enrichr(gene_list, desc=""):
    """Enrichr 富集，返回 {lib: terms} 字典"""
    if not gene_list:
        return {}
    payload = {"list": "\n".join(gene_list), "description": desc}
    req = urllib.request.Request("https://maayanlab.cloud/Enrichr/addList",
                                 data=urllib.parse.urlencode(payload).encode(),
                                 headers={"User-Agent": "Mozilla/5.0"})
    try:
        user_id = json.loads(urllib.request.urlopen(req, timeout=30).read())["userListId"]
    except Exception as e:
        return {"ERROR": [{"Term": str(e)[:80], "Adjusted P-value": "-"}]}
    time.sleep(1)
    results = {}
    for lib in ["GO_Biological_Process_2021", "KEGG_2021_Human"]:
        u = f"https://maayanlab.cloud/Enrichr/enrich?userListId={user_id}&backgroundType={lib}"
        try:
            data = json.loads(urllib.request.urlopen(u, timeout=60).read())
            results[lib] = data.get(lib, [])
        except Exception as e:
            results[lib] = [{"Term": str(e)[:80], "Adjusted P-value": "-"}]
    return results

for ax, members in AXES.items():
    print(f"\n{'='*60}\n轴: {ax} ({len(members)} 个疾病)")
    up, down = shared_genes(members)
    print(f"共享上调基因: {len(up)} 个 | 共享下调基因: {len(down)} 个")
    print(f"top 上调: {', '.join(g for g,_ in up[:15])}")
    print(f"top 下调: {', '.join(g for g,_ in down[:15])}")
    # 富集（上调基因）
    if up:
        print("  Enrichr 富集（上调共享基因）...")
        res = enrichr([g for g,_ in up[:500]], f"{ax}_up")
        for lib, terms in res.items():
            print(f"  [{lib}] top 8:")
            for t in terms[:8]:
                term = t.get("Term",""); p = t.get("Adjusted P-value","")
                print(f"    {p}  {term[:80]}")
    # 保存
    with open(f"comorbidity_deg/{ax}_shared_genes.csv", "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["gene", "direction", "mean_log2FC"])
        for g, v in up:
            w.writerow([g, "up", round(float(v), 4)])
        for g, v in down:
            w.writerow([g, "down", round(float(v), 4)])
    print(f"  saved comorbidity_deg/{ax}_shared_genes.csv")

print("\nDONE")
