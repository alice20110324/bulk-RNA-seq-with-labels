#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""补全精细标签：organ + disease（肾脏病种从 etiology 回填，TCGA 癌种从 dataset 提取）。"""
import glob, os, csv
import pandas as pd
from collections import Counter

md = pd.read_csv("log2CPM_merged_metadata.csv", keep_default_na=False)

# ---- 1) dataset -> organ 映射 ----
ORGAN = {
    "ADPKD": "kidney", "AKI": "kidney",
    "GSE197307": "kidney", "GSE182380": "kidney", "GSE175759": "kidney",
    "GSE273763": "kidney", "GSE166239": "kidney", "GSE141295": "kidney",
    "GSE157293": "kidney", "GSE210098": "kidney",
    "TCGA-KIRC": "kidney", "TCGA-KIRP": "kidney",
    "GSE81089": "lung", "TCGA-LUAD": "lung", "TCGA-LUSC": "lung",
    "GSE183795": "pancreas", "GSE324084": "pancreas",
    "GSE113255": "stomach", "GSE191275": "stomach", "TCGA-STAD": "stomach",
    "GSE154548": "colorectum", "GSE266325": "colorectum", "GSE288517": "colorectum",
    "GSE348945": "colorectum", "TCGA-COAD": "colorectum", "TCGA-READ": "colorectum",
    "GSE281797": "liver", "TCGA-LIHC": "liver",
    "GSE244679": "skin", "GSE284467": "skin", "GSE306437": "skin",
    "GSE261239": "nasal", "GSE338426": "nasal",
    "SMALL_INTESTINE": "small_intestine",
    "TCGA-CESC": "cervix",
    "TCGA-BRCA": "breast",
    "TCGA-BLCA": "bladder",
    "TCGA-THCA": "thyroid",
    "TCGA-PRAD": "prostate",
    "TCGA-HNSC": "head_neck",
    "TCGA-GBM/LGG": "brain",
    "TCGA-UCEC": "uterus",
    "GSE165556": "heart",
}

# ---- 2) 肾脏 etiology 回填：sample -> etiology ----
sample2etiology = {}
for f in ["CKD_glomerulus_labeled.csv", "CKD_tubulointerstitium_labeled.csv",
          "CKD_whole_kidney_labeled.csv", "HN_merged_labeled.csv"]:
    paths = glob.glob("**/" + f, recursive=True)
    if not paths:
        continue
    p = paths[0]
    df = pd.read_csv(p, usecols=["sample", "etiology"], keep_default_na=False)
    for _, row in df.iterrows():
        sample2etiology[row["sample"]] = row["etiology"]

# ---- 3) 生成精细标签 ----
def refine(row):
    ds = row["dataset"]
    label = row["label"]
    organ = ORGAN.get(ds, "unknown")
    # 脑胶质瘤 / 子宫内膜癌 / 心脏：label 已是疾病
    if ds in ("TCGA-GBM/LGG", "TCGA-UCEC", "GSE165556"):
        return organ, label
    # TCGA 癌种
    if ds.startswith("TCGA-"):
        cancer = ds.split("-")[1]
        if ds == "TCGA-CESC":
            return organ, label  # SCC/ADC 保留
        if label == "Tumor":
            return organ, cancer
        else:
            return organ, "Normal"
    # 肾脏 GEO：用 etiology
    if organ == "kidney":
        et = sample2etiology.get(row["sample"])
        if et:
            et = et.replace("hypertensive_nephropathy", "HN")
            return organ, et
        if label in ("ADPKD", "AKI"):
            return organ, label
        if label == "CKD":
            return organ, "CKD_unspecified"
        return organ, label
    # 其他器官：label 规范化
    if label in ("NC", "NC-islet", "Non_allergic"):
        return organ, "Normal"
    if label == "Crohn_disease":
        return organ, "Crohn_disease"
    return organ, label

rows = []
for _, r in md.iterrows():
    organ, disease = refine(r)
    rows.append((r["sample"], r["label"], r["dataset"], r["scale"], organ, disease))

ref = pd.DataFrame(rows, columns=["sample", "raw_label", "dataset", "scale", "organ", "disease"])
ref.to_csv("log2CPM_merged_metadata_refined.csv", index=False, encoding="utf-8-sig")

print("=== 器官分布 ===")
print(ref["organ"].value_counts().to_string())
print("\n=== 疾病分布（各器官 top）===")
for organ, g in ref.groupby("organ"):
    print(f"[{organ}] {g['disease'].value_counts().to_dict()}")

print("\n样本总数:", len(ref))
print("saved log2CPM_merged_metadata_refined.csv")
