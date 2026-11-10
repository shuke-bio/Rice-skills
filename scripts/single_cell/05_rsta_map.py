#!/usr/bin/env python3
###############################################################################
# 05_rsta_map.py -- marker-based mapping to RSTA rice cell types
#
# 参考：Jing Y. et al. Cell 2026. doi:10.1016/j.cell.2026.09.023
#       RSTA: https://db.genomics.cn/stomics/rice
#       code: https://github.com/RiceSpatioTemporalAtlas/RSTA (CC BY)
#
# 说明：本脚本做 RSTA marker 表的标记打分注释；RICE scGPT 需另行安装模型，
#       用 --scgpt-plan 生成可执行计划，不冒充模型推理。
#
# 用法：
#   python scripts/single_cell/05_rsta_map.py --query query.csv --markers rsta_markers.csv
#   python scripts/single_cell/05_rsta_map.py --demo --outdir results/single_cell/05_rsta_demo
###############################################################################
import argparse, os, sys, datetime
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

def make_demo(outdir, n=200, g=800, types=5):
    rng = np.random.default_rng(42)
    names = [f"Type{i}" for i in range(1, types + 1)]
    genes = [f"G{i:04d}" for i in range(g)]
    labels = rng.choice(names, n)
    X = rng.negative_binomial(2, 0.3, size=(n, g)).astype(float)
    marker_rows = []
    for ti, t in enumerate(names):
        idx = range(ti * 30, (ti + 1) * 30)
        for j in idx:
            marker_rows.append([t, genes[j]])
            for i in range(n):
                if labels[i] == t:
                    X[i, j] += rng.integers(20, 60)
    query = pd.DataFrame(X, columns=genes); query.insert(0, "cell_id", [f"C{i:03d}" for i in range(n)])
    markers = pd.DataFrame(marker_rows, columns=["cell_type", "gene"])
    query.to_csv(os.path.join(outdir, "demo_query.csv"), index=False)
    markers.to_csv(os.path.join(outdir, "demo_markers.csv"), index=False)
    truth = pd.DataFrame({"cell_id": query["cell_id"], "cell_type": labels})
    return (os.path.join(outdir, "demo_query.csv"), os.path.join(outdir, "demo_markers.csv"), truth)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--query"); ap.add_argument("--markers")
    ap.add_argument("--min-markers", type=int, default=3)
    ap.add_argument("--scgpt-plan", action="store_true")
    ap.add_argument("--outdir", default="results/single_cell/05_rsta")
    ap.add_argument("--demo", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    truth = None
    if a.demo:
        a.query, a.markers, truth = make_demo(a.outdir)
    if not a.query or not a.markers: sys.exit("Need --query and --markers, or --demo")
    q = pd.read_csv(a.query); mk = pd.read_csv(a.markers)
    if "cell_id" not in q.columns: sys.exit("query needs cell_id")
    if not {"cell_type", "gene"} <= set(mk.columns): sys.exit("markers needs cell_type,gene")
    genes = [c for c in q.columns if c != "cell_id"]
    X = q[genes].to_numpy(float)
    if np.nanmax(X) > 50:
        tot = np.nansum(X, 1, keepdims=True); tot[tot == 0] = 1
        X = np.log1p(X / tot * 1e4)
    # z-score genes
    mu = np.nanmean(X, 0); sd = np.nanstd(X, 0); sd[sd == 0] = 1
    Z = (X - mu) / sd
    gidx = {g: i for i, g in enumerate(genes)}
    scores = {}
    coverage = {}
    for t, sub in mk.groupby("cell_type"):
        gs = [gidx[g] for g in sub["gene"] if g in gidx]
        coverage[t] = len(gs)
        if len(gs) >= a.min_markers:
            scores[t] = np.nanmean(Z[:, gs], axis=1)
    if not scores: sys.exit("No cell type has enough markers in query")
    S = pd.DataFrame(scores); S.insert(0, "cell_id", q["cell_id"])
    labels = S.drop(columns="cell_id").idxmax(axis=1)
    out = pd.DataFrame({"cell_id": q["cell_id"], "rsta_label": labels,
                        "score": S.drop(columns="cell_id").max(axis=1)})
    out.to_csv(os.path.join(a.outdir, "rsta_labels.csv"), index=False)
    S.to_csv(os.path.join(a.outdir, "rsta_scores.csv"), index=False)
    pd.DataFrame({"cell_type": list(coverage), "n_markers_in_query": list(coverage.values())}).to_csv(
        os.path.join(a.outdir, "marker_coverage.csv"), index=False)
    if a.scgpt_plan:
        plan = f'''# RICE scGPT reference mapping plan (optional)
# 1) clone https://github.com/RiceSpatioTemporalAtlas/RSTA
# 2) install scGPT + torch; download RICE scGPT checkpoint from RSTA repo/Zenodo
# 3) run embedding + reference mapping:
#    python 01.Rice-scGPT_model/run_scgpt.py --query {a.query} --model <RICE_scGPT.pt> --out {a.outdir}/scgpt_embedding.csv
# 4) merge scGPT labels with marker-based labels for consensus.
'''
        open(os.path.join(a.outdir, "scgpt_plan.md"), "w", encoding="utf-8").write(plan)
    ari = adjusted_rand_score(truth.set_index("cell_id").loc[out.cell_id, "cell_type"], out.rsta_label) if truth is not None else None
    with open(os.path.join(a.outdir, "run_info.txt"), "w", encoding="utf-8") as f:
        f.write(f"date={datetime.datetime.now().isoformat(timespec='seconds')}\n")
        f.write(f"cells={len(q)}\ngenes={len(genes)}\ncell_types={len(scores)}\n")
        f.write("method=marker mean z-score; not RICE scGPT inference\n")
        if ari is not None: f.write(f"demo_ARI={ari:.3f}\n")
    print(f"[rsta] cells={len(q)} types={len(scores)}")
    if ari is not None: print(f"[rsta] demo ARI vs truth: {ari:.3f}")
    print(f"[rsta] outputs -> {a.outdir}")

if __name__ == "__main__":
    main()
