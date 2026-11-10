#!/usr/bin/env python3
###############################################################################
# 12_impute_gs.py -- low-density genotype imputation interface for GS
#
# 参考：Wang X. et al. Plant Commun 2026. doi:10.1016/j.xplc.2026.101821
# 说明：GS-Impute 官方代码未随包提供；本脚本实现 KNN/mean 基线，
#       并生成 Beagle / GS-Impute 的外部命令计划，不冒充官方模型。
#
# 用法：
#   python scripts/phenomics/12_impute_gs.py --genotype lowdensity.csv --method knn
#   python scripts/phenomics/12_impute_gs.py --demo --outdir results/phenomics/12_impute_demo
###############################################################################
import argparse, os, sys, datetime
import numpy as np
import pandas as pd
from sklearn.impute import KNNImputer

def make_demo(outdir, n=150, m=400, missing=0.2):
    rng = np.random.default_rng(42)
    # LD blocks: 20 SNPs share a latent genotype, plus 10% noise
    blocks = max(1, m // 20)
    base = rng.binomial(2, 0.3, size=(n, blocks)).astype(float)
    G = np.repeat(base, 20, axis=1)[:, :m].astype(float)
    flip = rng.random(G.shape) < 0.1
    G[flip] = rng.binomial(2, 0.3, int(flip.sum()))
    truth = pd.DataFrame(G, columns=[f"snp{j:04d}" for j in range(m)])
    truth.insert(0, "sample_id", [f"S{i:03d}" for i in range(n)])
    mask = rng.random(G.shape) < missing
    G[mask] = np.nan
    low = pd.DataFrame(G, columns=truth.columns[1:])
    low.insert(0, "sample_id", truth["sample_id"])
    low.to_csv(os.path.join(outdir, "demo_lowdensity.csv"), index=False)
    truth.to_csv(os.path.join(outdir, "demo_truth.csv"), index=False)
    return os.path.join(outdir, "demo_lowdensity.csv"), os.path.join(outdir, "demo_truth.csv"), mask

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genotype"); ap.add_argument("--method", choices=["knn", "mean"], default="knn")
    ap.add_argument("--k", type=int, default=5)
    ap.add_argument("--outdir", default="results/phenomics/12_impute")
    ap.add_argument("--demo", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    truth = None; mask = None
    if a.demo:
        a.genotype, truth_path, mask = make_demo(a.outdir)
        truth = pd.read_csv(truth_path).set_index("sample_id")
    if not a.genotype: sys.exit("Need --genotype or --demo")
    df = pd.read_csv(a.genotype); ids = df["sample_id"]
    X = df.drop(columns=["sample_id"]).to_numpy(float)
    miss_rate = float(np.isnan(X).mean())
    if a.method == "mean":
        colmean = np.nanmean(X, 0); inds = np.where(np.isnan(X)); X[inds] = np.take(colmean, inds[1])
    else:
        X = KNNImputer(n_neighbors=a.k).fit_transform(X)
    out = pd.DataFrame(X, columns=df.columns[1:]); out.insert(0, "sample_id", ids)
    out.to_csv(os.path.join(a.outdir, "imputed_genotype.csv"), index=False)
    acc = []
    if truth is not None and mask is not None:
        T = truth.loc[ids].to_numpy(float)
        corr = np.corrcoef(T[mask], X[mask])[0, 1]
        mae = float(np.mean(np.abs(T[mask] - X[mask])))
        acc = [["demo", corr, mae]]
    pd.DataFrame(acc, columns=["dataset", "pearson_r", "mae"]).to_csv(
        os.path.join(a.outdir, "imputation_accuracy.csv"), index=False)
    plan = f'''#!/usr/bin/env bash
# External imputation plan (not executed by this script)
# Beagle 5.4
# java -jar beagle.jar gt={a.genotype} out={a.outdir}/beagle_imputed nthreads=8
# GS-Impute: use official code from the paper; input low-density matrix + reference panel.
'''
    open(os.path.join(a.outdir, "external_plan.sh"), "w").write(plan)
    open(os.path.join(a.outdir, "run_info.txt"), "w", encoding="utf-8").write(
        f"date={datetime.datetime.now().isoformat(timespec='seconds')}\n"
        f"samples={len(df)}\nsnps={X.shape[1]}\nmissing_rate={miss_rate:.3f}\n"
        f"method={a.method}\nnote=KNN/mean baseline; GS-Impute official model not bundled\n")
    print(f"[impute] samples={len(df)} snps={X.shape[1]} missing={miss_rate:.3f} method={a.method}")
    if acc: print(f"[impute] demo r={acc[0][1]:.3f} MAE={acc[0][2]:.3f}")
    print(f"[impute] outputs -> {a.outdir}")

if __name__ == "__main__":
    main()
