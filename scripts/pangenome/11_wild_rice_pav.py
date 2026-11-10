#!/usr/bin/env python3
###############################################################################
# 11_wild_rice_pav.py -- wild vs cultivated rice PAV/CNV comparison
#
# 参考：Guo D. et al. Nature 2025;642:662-671. doi:10.1038/s41586-025-08883-6
# 数据：http://ricepandb.ncgr.ac.cn/ ; code: github.com/dongling-hub/Wild-rice-Pangenome-Project
#
# 输入：
#   --pav CSV: gene_id, sample1, sample2, ...（0/1 presence 或 copy number）
#   --sample-info CSV: sample_id, group（wild/cultivated）
#   --gene-info 可选: gene_id, category（如 disease_resistance）
# 输出：
#   pav_frequency.csv（每基因两组频率）
#   wild_specific_genes.csv（wild ≥ --wild-thr 且 cultivated ≤ --cult-thr）
#   pav_group_summary.csv
#
# 用法：
#   python scripts/pangenome/11_wild_rice_pav.py --pav pav.csv --sample-info samples.csv
#   python scripts/pangenome/11_wild_rice_pav.py --demo --outdir results/pangenome/11_wild_pav_demo
###############################################################################
import argparse, os, sys, datetime
import numpy as np
import pandas as pd

def make_demo(outdir, n_genes=800, n_wild=30, n_cult=30):
    rng = np.random.default_rng(42)
    genes = [f"G{i:04d}" for i in range(n_genes)]
    wild = [f"W{i:02d}" for i in range(n_wild)]
    cult = [f"C{i:02d}" for i in range(n_cult)]
    samples = wild + cult
    X = np.zeros((n_genes, len(samples)), dtype=int)
    # core genes present in both
    X[:300, :] = rng.binomial(1, 0.95, size=(300, len(samples)))
    # dispensable in both
    X[300:500, :] = rng.binomial(1, 0.35, size=(200, len(samples)))
    # wild-specific genes
    X[500:560, :n_wild] = rng.binomial(1, 0.9, size=(60, n_wild))
    X[500:560, n_wild:] = rng.binomial(1, 0.05, size=(60, n_cult))
    # random rest
    X[560:, :] = rng.binomial(1, 0.2, size=(n_genes - 560, len(samples)))
    pav = pd.DataFrame(X, columns=samples); pav.insert(0, "gene_id", genes)
    info = pd.DataFrame({"sample_id": samples, "group": ["wild"] * n_wild + ["cultivated"] * n_cult})
    gene_info = pd.DataFrame({"gene_id": genes, "category": ["core"] * 300 + ["dispensable"] * 200 + ["disease_resistance"] * 60 + ["other"] * (n_genes - 560)})
    pav.to_csv(os.path.join(outdir, "demo_pav.csv"), index=False)
    info.to_csv(os.path.join(outdir, "demo_samples.csv"), index=False)
    gene_info.to_csv(os.path.join(outdir, "demo_genes.csv"), index=False)
    return (os.path.join(outdir, "demo_pav.csv"), os.path.join(outdir, "demo_samples.csv"),
            os.path.join(outdir, "demo_genes.csv"))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pav"); ap.add_argument("--sample-info"); ap.add_argument("--gene-info")
    ap.add_argument("--wild-thr", type=float, default=0.8)
    ap.add_argument("--cult-thr", type=float, default=0.2)
    ap.add_argument("--outdir", default="results/pangenome/11_wild_pav")
    ap.add_argument("--demo", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    if a.demo:
        a.pav, a.sample_info, a.gene_info = make_demo(a.outdir)
    if not a.pav or not a.sample_info: sys.exit("Need --pav and --sample-info, or --demo")
    pav = pd.read_csv(a.pav); info = pd.read_csv(a.sample_info)
    if "gene_id" not in pav.columns or "sample_id" not in info.columns: sys.exit("bad columns")
    d = pav.set_index("gene_id")
    info = info[info.sample_id.isin(d.columns)]
    wild = info.loc[info.group == "wild", "sample_id"].tolist()
    cult = info.loc[info.group == "cultivated", "sample_id"].tolist()
    if not wild or not cult: sys.exit("Need both wild and cultivated groups")
    P = (d > 0).astype(int)
    freq = pd.DataFrame({
        "gene_id": d.index,
        "wild_freq": P[wild].mean(axis=1).values,
        "cult_freq": P[cult].mean(axis=1).values,
        "wild_mean_cn": d[wild].mean(axis=1).values,
        "cult_mean_cn": d[cult].mean(axis=1).values,
    })
    freq["delta_freq"] = freq.wild_freq - freq.cult_freq
    freq["delta_cn"] = freq.wild_mean_cn - freq.cult_mean_cn
    if a.gene_info and os.path.exists(a.gene_info):
        gi = pd.read_csv(a.gene_info)
        if {"gene_id", "category"} <= set(gi.columns):
            freq = freq.merge(gi[["gene_id", "category"]], on="gene_id", how="left")
    freq.to_csv(os.path.join(a.outdir, "pav_frequency.csv"), index=False)
    wild_specific = freq[(freq.wild_freq >= a.wild_thr) & (freq.cult_freq <= a.cult_thr)].copy()
    wild_specific = wild_specific.sort_values("delta_freq", ascending=False)
    wild_specific.to_csv(os.path.join(a.outdir, "wild_specific_genes.csv"), index=False)
    summary = pd.DataFrame({
        "group": ["wild", "cultivated"],
        "n_samples": [len(wild), len(cult)],
        "n_genes_present_mean": [P[wild].sum(axis=0).mean(), P[cult].sum(axis=0).mean()],
    })
    summary.to_csv(os.path.join(a.outdir, "pav_group_summary.csv"), index=False)
    open(os.path.join(a.outdir, "run_info.txt"), "w", encoding="utf-8").write(
        f"date={datetime.datetime.now().isoformat(timespec='seconds')}\n"
        f"genes={len(freq)}\nwild={len(wild)}\ncultivated={len(cult)}\n"
        f"wild_thr={a.wild_thr}\ncult_thr={a.cult_thr}\n"
        "note=presence defined as value>0; CNV columns can hold copy numbers\n")
    print(f"[pav] genes={len(freq)} wild={len(wild)} cultivated={len(cult)}")
    print(f"[pav] wild-specific genes: {len(wild_specific)}")
    if "category" in wild_specific.columns:
        print(wild_specific.category.value_counts().head(5).to_string())
    print(f"[pav] outputs -> {a.outdir}")

if __name__ == "__main__":
    main()
