# 2025–2026 水稻方法学更新与落地情况

> 更新日期：2026-11-11（v3.13.0）
> 原则：只收录代码/数据可获取、能落到本仓库脚本的方法；新闻稿不计入。

| 文献 | 期刊/年份 | DOI | 本仓库落地 |
|---|---|---|---|
| Guo D. et al. A pangenome reference of wild and cultivated rice | Nature 2025;642:662–671 | 10.1038/s41586-025-08883-6 | `pangenome/11_wild_rice_pav.py`（野生 vs 栽培 PAV/CNV） |
| Jing Y. et al. A spatiotemporal lifecycle atlas decodes spatial coordination in rice | Cell 2026 | 10.1016/j.cell.2026.09.023 | `single_cell/05_rsta_map.py`（RSTA marker 注释；RICE scGPT 计划） |
| Chen S. et al. A k-mer-based GWAS approach empowering gene mining in polyploids (KMERIA) | Nat Genet 2026;58:1711–1721 | 10.1038/s41588-026-02641-8 | `gwas/15_kmeria.sh`（官方流程封装；`12_kmer_gwas.py` 保留为轻量版） |
| Ravel S. et al. GraTools, a user-friendly tool for exploring and manipulating pangenome variation graphs | BMC Bioinformatics 2026 | 10.1186/s12859-026-06657-z | `pangenome/12_gratools.sh`（core/dispensable、group-specific） |
| Wang X. et al. GS-Impute: a neural network framework for accurate imputation of low-density markers in across-population genomic selection | Plant Communications 2026 | 10.1016/j.xplc.2026.101821 | `phenomics/12_impute_gs.py`（KNN/mean 基线 + 外部流程计划） |

## 资源与代码

- 野生-栽培稻泛基因组：http://ricepandb.ncgr.ac.cn/ ；https://github.com/dongling-hub/Wild-rice-Pangenome-Project
- RSTA：https://db.genomics.cn/stomics/rice ；https://github.com/RiceSpatioTemporalAtlas/RSTA （CC BY）
- KMERIA：https://github.com/Sh1ne111/KMERIA （C/C++，许可使用前核验）
- GraTools：https://forge.ird.fr/diade/gratools （GPLv3，运行时调用）
- GS-Impute 数据：https://doi.org/10.6084/m9.figshare.29648240 （CC BY 4.0）

## 观察清单（未落地）

- **OryzaG3**（bioRxiv 2026，700M 参数水稻泛基因组 DNA 模型）：权重在 HuggingFace，代码库待正式发表，许可未明；暂不进入主线。
- **野生稻微生物组重驯化**（Nat Microbiol 2026，doi:10.1038/s41564-026-02498-x）：需要 16S/宏基因组模块，超出当前 18 模块范围。
