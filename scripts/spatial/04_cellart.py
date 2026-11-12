#!/usr/bin/env python3
###############################################################################
# 04_cellart.py -- CellART high-resolution spatial segmentation + annotation
#
# 论文：Chen Y. et al. Nat Comput Sci 2026. doi:10.1038/s43588-026-01054-1
# 代码：https://github.com/YangLabHKUST/CellART （MIT；pip install cellart）
#
# 说明：CellART 需 GPU；本脚本封装 Xenium 官方流程（transcripts + nucleus
#       boundaries + scRNA 参考）。VisiumHD/MERFISH 请按官方 tutorial 换预处理器。
#
# 用法：
#   python scripts/spatial/04_cellart.py --transcripts transcripts.parquet \
#       --nucleus nucleus_boundaries.parquet --sc-ref reference.h5ad \
#       --celltype-col celltype --outdir results/spatial/04_cellart --run
#   python scripts/spatial/04_cellart.py --demo --outdir results/spatial/04_cellart_demo
###############################################################################
import argparse, os, sys, datetime

def plan_text(a):
    return f'''# CellART plan (Xenium)
import os
import scanpy as sc
import cellart
from cellart.utils.preprocess import SingleCellPreprocessor, XeniumPreprocessor
from cellart.utils.io import load_list

save_dir = "{a.outdir}/preprocessed"
st = XeniumPreprocessor("{a.transcripts}", "{a.nucleus}", save_dir)
sc_adata = sc.read("{a.sc_ref}")
scp = SingleCellPreprocessor(sc_adata, celltype_col="{a.celltype_col}", save_path=save_dir,
                             st_gene_list=load_list(os.path.join(save_dir, "st_gene_list.txt")))
scp.preprocess()
st.prepare_sst(load_list(os.path.join(save_dir, "filtered_gene_names.txt")))
st.get_nuclei_segmentation()

manager = cellart.ExperimentManager(
    gene_map=os.path.join(save_dir, "gene_map.npy"),
    nuclei_mask=os.path.join(save_dir, "segmentation_mask.npy"),
    basis=os.path.join(save_dir, "basis.npy"),
    gene_names=os.path.join(save_dir, "filtered_gene_names.txt"),
    celltype_names=os.path.join(save_dir, "celltype_names.txt"),
    log_dir="{a.outdir}/results", epochs={a.epochs}, seg_training_epochs=10,
    deconv_warmup_epochs=100, pred_period=50, gpu="{a.gpu}")
dataset = cellart.SSTDataset(manager)
model = cellart.CellARTModel(manager, dataset.gene_map.shape, len(dataset.coords_starts))
model.train_model(dataset)
# outputs: results/epoch_*/cell_deconv.h5ad, results/new_segmentation_mask.npy
'''

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--transcripts"); ap.add_argument("--nucleus"); ap.add_argument("--sc-ref")
    ap.add_argument("--celltype-col", default="celltype")
    ap.add_argument("--outdir", default="results/spatial/04_cellart")
    ap.add_argument("--gpu", default="0"); ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--run", action="store_true"); ap.add_argument("--demo", action="store_true")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    if a.demo:
        a.transcripts, a.nucleus, a.sc_ref = "transcripts.parquet", "nucleus_boundaries.parquet", "reference.h5ad"
    if not a.transcripts or not a.nucleus or not a.sc_ref:
        sys.exit("Need --transcripts --nucleus --sc-ref, or --demo")
    plan = plan_text(a)
    path = os.path.join(a.outdir, "cellart_plan.py")
    open(path, "w", encoding="utf-8").write(plan)
    executed = False
    if a.run and not a.demo:
        try:
            exec(compile(plan, path, "exec"), {"__name__": "__main__"})
            executed = True
        except Exception as e:
            print(f"[cellart] not executed: {e}")
    open(os.path.join(a.outdir, "run_info.txt"), "w", encoding="utf-8").write(
        f"date={datetime.datetime.now().isoformat(timespec='seconds')}\n"
        f"platform=xenium\nrun={a.run}\nexecuted={executed}\n"
        "note=GPU required; CellART weights are installed via pip\n")
    print(f"[cellart] plan -> {path} (executed={executed})")

if __name__ == "__main__":
    main()
