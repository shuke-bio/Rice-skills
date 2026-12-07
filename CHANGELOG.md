# Changelog

All notable changes to Rice-skills are documented here.
Versioning follows [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [3.16.1] — 2026-12-07

### Added
- `bootstrap.sh --use-system` / `bootstrap.ps1 -UseSystem`: reuse existing
  R >= 4.3 and Python >= 3.10, create `.rice-venv`, install requirements,
  and install core R packages via `install/install_r_deps.R`; no Miniforge.
- `--check` reports existing Rscript/Python paths and versions.

## [3.16.0] — 2026-12-07

### Added
- `install/bootstrap.sh` and `install/bootstrap.ps1`: private Miniforge runtime
  installer for users without R/Python/conda; creates the `rice-skills` environment.
- `-Check`/`--check` mode; confirmation before download; no admin rights; no
  permanent PATH changes; writes `runtime/bootstrap_report.json`.
- Installation guide and README quick start document the one-command route.

### Notes
- Analysis scripts never install system software silently; dependency checks only report.

## [3.15.2] — 2026-12-07

### Changed
- Default figure raster export raised from 300 to 600 dpi (PDF/TIFF/PNG).
- `config/nature_palette.json` and all journal presets: `dpi_raster = 600`.
- R `ggsave` path now forwards `dpi` for PNG as well as TIFF.
- Scripts with hard-coded `dpi=300`/`res=300` updated to 600.

## [3.15.1] — 2026-12-07

### Added
- `config/palette_catalog.json`: compact index of 276 third-party palettes
  (colors/ltc/ggpubfigs) and 133 colormaps (CMasher/colorcet), with source/licence metadata.
- `palette_picker.py --list` now reports catalog counts; `--preset <catalog-key>` works in R/Python.
- Plotting guide explains the difference between 8 curated defaults and the full catalog.

## [3.15.0] — 2026-12-07

### Added
- `config/plot_presets.json`: NG/NC/PBJ/PC/NP/JIPB/TPJ/PCE/PP journal specs,
  NPG/Okabe-Ito/Science/Cell/Lancet/JAMA/earthy/grayscale palettes, plot-type defaults.
- `scripts/utils/palette_picker.py`: HTML preview, Tkinter popup colour chooser,
  reference-image palette extraction, and `config/user_palette.json` override.
- R `plot_theme.R`: journal theme is now the default for sourced scripts; default
  discrete scales use the selected palette; style/plot-type/user override support.
- Python `plot_theme.py`: style/plot-type/preset arguments; user palette override;
  improved rcParams.
- `docs/plotting_style_guide.md`: workflow, presets, copyright boundary, checklist.
- Three Python plotting scripts now call `setup_nature_style()`.
- R/Python scripts 136 -> 137; version 3.15.0.

## [3.14.0] — 2026-11-13

### Added
- `gwas/16_genobridge.sh`: GenoBridge prediction-gated GWAS wrapper (Apache-2.0, Linux x86_64).
- `qtl/14_panvar.R`: panvaR GWAS-peak fine-mapping wrapper (preprint; GPL-3.0).
- `spatial/04_cellart.py`: CellART Xenium segmentation + annotation plan/runner (MIT, GPU).
- `single_cell/06_rankmap.R`: RankMap reference mapping wrapper (GPL-3.0, Bioconductor).
- Literature memo extended with the four 2026 methods.
- R/Python scripts 133 -> 136; shell wrappers 25 -> 26; version 3.14.0.

## [3.13.0] — 2026-11-11

### Added
- `gwas/15_kmeria.sh`: official KMERIA wrapper (count→kctm→filter→m2b→asso), polyploid dosage.
- `single_cell/05_rsta_map.py`: RSTA marker scoring (119 cell types) + RICE scGPT plan.
- `pangenome/11_wild_rice_pav.py`: wild vs cultivated rice PAV/CNV comparison.
- `pangenome/12_gratools.sh`: GraTools core/dispensable and group-specific graph stats.
- `phenomics/12_impute_gs.py`: KNN/mean imputation baseline + Beagle/GS-Impute plan.
- `docs/references/literature_2026_update.md`: 2025–2026 method update memo.
- R/Python scripts 130 -> 133; shell wrappers 23 -> 25; version 3.13.0.

> 说明：3.4.0–3.11.0 为开发批次，未单独创建 GitHub Release；对外发布以 v3.12.0 为累积版本。


## [3.12.0] — 2026-10-26

### Added
- `qtl/12_fusion_weights.R`: ridge-based FUSION-like cis-eQTL weights; demo R2=0.37.
- `qtl/13_cim.R`: composite interval mapping with cofactor selection; demo peak at snp040.
- `pangenome/10_phg.sh`: Practical Haplotype Graph plan/runner.
- `epigenomics/05_archr_signac.R`: ArchR/Signac plan generator.
- `design/06_edit_efficiency.py`: heuristic BE/PE guide ranking + BE-Hive/PRIDICT plan.
- `gwas/14_mtag.py`: MTAG input validation + command plan.
- `qtl/07_mr.R`: optional `--presso` (MR-PRESSO if installed, otherwise plan).
- R/Python scripts 125 -> 130; shell wrappers 22 -> 23; version 3.12.0.

## [3.11.0] — 2026-10-26

### Added
- `integration/09_mofa_interpret.R`: factor variance, top loadings, factor-trait correlations.
- `integration/10_diablo_tune.R`: DIABLO tuning plan/runner (mixOmics optional).
- `single_cell/04_scvi_cellchat.py`: scVI runner (if installed) + CellChat R plan.
- `spatial/03_cell2location.py`: cell2location/COMMOT plan generator.
- `variants/07_deepvariant.sh`, `variants/08_phasing.sh`: DeepVariant and WhatsHap/SHAPEIT plans.
- `scripts/plan/01_make_plan.py`: new modules injected into tier steps.
- R/Python scripts 121 -> 125; shell wrappers 20 -> 22; version 3.11.0.

## [3.10.0] — 2026-10-26

### Added
- `metabolomics/10_sirius.sh`: SIRIUS formula/structure plan/runner + GNPS upload guide.
- `metabolomics/11_gemma_mgwas.sh`: GEMMA kinship + AI-REML LMM plan/runner.
- `qtl/11_bsa_ed_sl.py`: BSA ED/SL statistics with window smoothing and Fisher SL.
- `proteomics/07_alphafold.py`: AlphaFold DB query (pLDDT/PDB/PAE), optional PDB download.
- `phenomics/11_multitrait_gs.R`: per-trait GBLUP + GEBV correlation (not joint MTM).
- R/Python scripts 118 -> 121; shell wrappers 18 -> 20; version 3.10.0.

## [3.9.0] — 2026-10-26

### Added
- `transcriptomics/11_batch_timecourse.R`: ComBat (if sva available) + per-gene
  `lm(y ~ group*time)` vs `lm(y ~ group)` F-test; demo.
- `qtl/06_twas.R`: optional `--ld` matrix; denominator now `sqrt(w' R w)` (LD-aware).
- `gwas/13_burden_test.py`: rare-variant gene burden with PCA covariates; demo 5/5 causal.
- `qtl/10_qtl_epistasis.R`: pairwise `g1*g2` interaction scan; demo recovers planted pair.
- R/Python scripts 115 -> 118; version 3.9.0.

## [3.8.0] — 2026-10-26

### Added
- `transcriptomics/00_fastq_counts.sh`: fastp + HISAT2 + featureCounts plan/runner.
- `transcriptomics/10_ssgsea.R`: ssGSEA/GSVA with mean-z fallback.
- `proteomics/06_ptm_ppi.py`: PTM Fisher enrichment + STRING PPI edges/hubs.
- `utils/build_skill_import.py`: generates an importable SKILL.md with description <=1024
  without changing the 1365-character GitHub description.
- `.github/workflows/ci.yml`: release_check + compileall + quick benchmark.
- `docs/new_modules_usage.md`, `docs/runtime_dependencies.md`; NOTICE runtime-tool section.
- `release_check.py` count regex supports English/Chinese; MR reports mean F-statistic.
- R/Python scripts 112 -> 115; shell wrappers 17 -> 18; version 3.8.0.

## [3.7.1] — 2026-10-26

### Changed
- `design/01_sgrna_design.py`: `--genome` delegates to `04_offtarget.py` and merges genome-wide
  off-target counts into the candidate table; without it, a warning states that only local
  in-sequence counts were computed.
- `phenomics/03_gs_gblup.R`: `--method gblup|rrblup|bayesb` (rrBLUP/BGLR required for the latter two).
- `single_cell/01_scanpy_pipeline.py`: `--celltypist-model` and `--doublet` (Scrublet), both optional.
- `spatial/01_spatial_pipeline.py`: `--deconv-sc/--deconv-labels` delegates to NNLS deconvolution.
- `scripts/release_check.py`: verifies README script counts and badge against actual files.

## [3.7.0] — 2026-10-26

### Added
- `design/05_base_prime_edit.py`: CBE/ABE guide design with codon/AA changes and pegRNA PBS/RTT.
- `epigenomics/03_hic_analysis.sh`: Hi-C balance/zoomify/TAD/loops plan-runner.
- `epigenomics/04_scatac.py`: TF-IDF + LSI + KMeans scATAC; demo ARI=1.0.
- `utils/export_workflow.py`: export steps to Nextflow/Snakemake/Dockerfile.
- `utils/benchmark_suite.py`: demo regression suite (quick/all), 3/3 quick passed.
- `utils/hpc_submit.py`: SLURM/PBS submission script generator.
- `integration/08_causal_network.py`: gene-metabolite correlation network with optional MR edges.
- `phenomics/10_temporal_gwas.py`: per-timepoint GWAS + growth-rate GWAS; demo recovers time-dependent causal SNP.
- R/Python scripts 105 -> 112; shell wrappers 15 -> 17; version 3.7.0.
- `pangenome/09_graph_visualize.sh`: odgi build/sort/viz for pangenome graphs.

## [3.6.0] — 2026-10-26

### Added
- `single_cell/02_integration_annotation.py`: HVG/PCA/batch centering (Harmony if available),
  KMeans, marker-based annotation; demo ARI=1.0.
- `single_cell/03_cell_communication.py`: ligand-receptor scoring with label permutation and BH;
  demo recovers CLV3->CLV1 Meristem->Vascular.
- `spatial/02_deconvolution.py`: NNLS deconvolution against scRNA type signatures; demo r≈0.97.
- `variants/06_sv_cnv.sh`: Sniffles2/cuteSV/Delly SV/CNV plan/runner.
- `popgen/08_selection_scan.sh`: selscan iHS/CLR + norm + Dsuite plan/runner.
- `metabolomics/09_annotate.py`: merge SIRIUS and GNPS annotations with score filters.
- `transcriptomics/09_dtu.py`: isoform-level DTU via chi-square + BH; demo recovers G2.
- R/Python scripts 100 -> 105; shell wrappers 13 -> 15; version 3.6.0.

## [3.5.0] — 2026-10-26

### Added
- `transcriptomics/08_tf_prioritize.py`: PURE-like TF ranking from co-expression,
  motif hits and ChIP/DAP evidence; demo recovers 3/3 true regulators in top 3.
- `variants/05_consensus_call.sh`: bcftools + FreeBayes + GATK consensus calling
  (`bcftools isec -n=2`), plan-first with `--run`.
- `qtl/08_finemap_susie.R`: fine-mapping with SuSiE when `susieR` is installed,
  approximate Wakefield ABF fallback otherwise; 95% credible set output.
- R/Python scripts 98 -> 100; shell wrappers 12 -> 13; version 3.5.0.

## [3.4.2] — 2026-10-26

### Added
- `pangenome/07_t2t_qc.sh`: built-in assembly stats (contigs, total, N50, GC, gaps) plus
  optional BUSCO / Merqury / RepeatMasker / Liftoff execution (`--run-tools`).
- `pangenome/08_graph_genotype.sh`: graph genotyping plan/runner for vg Giraffe
  (autoindex -> giraffe -> pack -> call) and PanGenie; PHG noted as alternative.
- `phenomics/09_dl_gs.py`: DL-GS baseline with Ridge, ElasticNet, MLP and optional 1D CNN;
  same-fold comparison (r/MSE/MAE) and CV predictions.
- Script count 97 -> 100 (98 R/Python + 2 shell); version 3.4.2.

## [3.4.1] — 2026-10-26

### Added
- `metabolomics/08_mgwas.R`: metabolite GWAS (PCA + VanRaden kinship + eigen-transformed
  MLM) and mQTL mode (marker regression + LOD); demo has 3 planted metabolite-SNP pairs.
- `gwas/12_kmer_gwas.py`: k-mer dosage GWAS (KMERIA-style): quantile dosage, PCA,
  kinship, eigen-transformed MLM, BH correction, significant k-mers mapped back to FASTA.
- Script count 95 -> 97; version 3.4.1.

## [3.4.0] — 2026-10-26

### Added
- `design/04_offtarget.py`: genome-wide SpCas9 off-target search (both strands, NGG PAM,
  mismatch positions, risk tiers). Built-in scanner for <= 50 Mb; larger genomes must use
  Cas-OFFinder/CRISPOR. Demo plants on-target + 1/2-mismatch sites.
- `qtl/06_twas.R`: weighted-sum TWAS (FUSION-like) from eQTL weights + GWAS summary;
  BH adjustment, demo recovers the causal gene.
- `qtl/07_mr.R`: two-sample MR with allele harmonization, IVW (fixed/random), MR-Egger,
  weighted median, heterogeneity Q; demo recovers a 0.35 causal effect.
- Script count 91 -> 95 (includes `scripts/release_check.py`); version 3.4.0.

## [3.3.13] — 2026-10-23

### Changed
- Patch release to align the GitHub/Zenodo snapshot with `main`: the SKILL.md
  description is the original 1203-character version (full trigger coverage), not the
  temporary 922-character variant shipped in the v3.3.12 release snapshot.

## [3.3.12] — 2026-10-23

### Added
- `scripts/release_check.py`: zero-dependency release audit — skill name format,
  description length (warns above 1024), version consistency across SKILL/CITATION/README/
  npm package + lock, ZIP tag link, CHANGELOG section, and required trigger keywords.
### Changed
- Restored the original 1203-character SKILL.md description in full (it had been
  temporarily trimmed to 404); trigger coverage is unchanged. `release_check.py` now
  warns above the 1024-character platform guideline instead of failing.

## [3.3.11] — 2026-10-23

### Added
- `npx rice-skills install --project`: installs the skill into
  `./.workbuddy/skills/Rice-skills` for project-level discovery.
- `--write-agents`: creates a project `AGENTS.md` that binds rice analyses to the
  installed skill (analysis + figure plan first, dependency check before install),
  so users do not have to name the skill. Existing `AGENTS.md` is never overwritten.
- `templates/AGENTS.md`: copyable project convention template.
- This release also re-archives the repository on Zenodo with the corrected author
  (Fu, Liang) and the DOI badge present in the snapshot.

## [3.3.10] — 2026-10-23

### Added
- `.zenodo.json`: Zenodo metadata (title, description, creators, MIT licence, keywords,
  related identifier) so every GitHub release is archived with a DOI.
- This release exists to trigger the first Zenodo archive after enabling the repository.

## [3.3.9] — 2026-10-23

### Added
- **npm installer** (`npm/`): `npx rice-skills install` downloads the pinned GitHub tag,
  extracts it (top folder stripped), verifies `SKILL.md`, and prints next steps.
  Supports `--dir`, `--ref`, `--force`, `--from` (offline/CI) and `check`.
  The npm package contains only the installer (~4 kB), not the analysis repository.
  npm download counts provide the install metric GitHub does not expose.
- GitHub Actions workflow `.github/workflows/npm-publish.yml` publishes the installer on
  release when `NPM_TOKEN` is configured.

## [3.3.8] — 2026-10-23

### Fixed
- README (both languages) module map said 89 scripts; corrected to 91.
- Removed overstatements after a capability audit:
  - RNA-seq starts from a count matrix; alignment/quantification (HISAT2/Salmon/featureCounts)
    runs as external tools (there is no bundled FASTQ→counts pipeline).
  - “batch correction” → batch-aware modelling (batch as a covariate); “time-series DE”
    → time-course contrasts via the design.
  - PPI networks are not bundled; TF–target networks are, with PPI via external STRING import.
  - O2PLS is an O2PLS-style PLS approximation, not a native O2PLS implementation.
  - sgRNA off-target statistics are in-sequence only; genome-wide search needs external tools.
  - Literature sources: Semantic Scholar / medRxiv are secondary leads, not automated sources;
    Scopus / ScienceDirect require local `pybliometrics` configuration.

## [3.3.7] — 2026-10-23

### Fixed
- **GWAS rMVP engine now honours `--model`** (`GLM` / `MLM` / `FarmCPU`, default
  `FarmCPU`); previously the model was hardcoded to FarmCPU, so GLM/MLM were
  effectively unavailable unless GAPIT was installed. Invalid combinations now fail
  with an explicit hint (CMLM/SUPER/MLMM/Blink require `--engine gapit`).
- `docs/genomics_usage.md`: added an engine × model table and examples.
- `SKILL.md` description: clarified that sgRNA off-target statistics are
  in-sequence only, and that genome-wide off-target search requires external tools.

## [3.3.6] — 2026-10-23

### Changed
- **Default figure formats switched to PDF / TIFF / PNG** (was PDF / SVG / TIFF):
  shared helpers `scripts/utils/plot_theme.R` / `plot_theme.py`, `config/nature_palette.json`,
  19 plotting scripts with inline save loops, plus docs and SKILL wording.
  PNG is written at 300 dpi; SVG is no longer emitted by default (still supported when
  requested explicitly via the R helper's `formats` argument).
- Restored TIFF/PNG completeness in `design/03_qpcr_analysis.py` and
  `qtl/05_bsa_scan.py` (previously PDF/PNG only).

## [3.3.5] — 2026-10-23

### Added
- **Plan & figure approval gate** — every tier now carries a figure plan (name, type,
  85/170 mm, 300 dpi, PDF+SVG+TIFF, generating script); `scripts/plan/05_run_plan.py`
  prints the confirmation sheet and refuses to execute until the user approves
  (`--approve` writes `approval.json` with a plan hash; `--execute` verifies it,
  runs the dependency preflight, then executes demo-capable scripts and skips the rest
  with an explicit reason).
- `docs/decision/figure_plan.md`: confirmation sheet contents, figure standards and
  approval/execution records.

## [3.3.4] — 2026-10-23

### Added
- **Dependency preflight with consent gating** — `scripts/plan/04_check_deps.py` scans the
  scripts referenced by a plan (or given directly), checks Python imports, R packages and
  external tools, and reports what is missing with exact install commands.
  Default is check-only; installation requires `--install --yes` (non-interactive refusal
  exits with code 2), re-checks afterwards and logs to `results/deps/install.log`.
  System tools (PLINK/BLAST/TRF/Snakemake/…) are never auto-installed.
- `docs/decision/dependencies.md`: flow, safety boundaries, what is/isn't installed,
  detection rules and FAQ.

## [3.3.3] — 2026-10-21

### Added
- **Scenario cards for the remaining high-frequency designs**: single-cell & spatial,
  metabolome, QTL/BSA, phenomics/GS, pangenome, epigenome and proteome; each card lists
  prerequisites, three tiers, failure modes and whitelist-only sources.
- `scripts/plan/02_check_data.py`: pre-analysis health check (missingness, library size,
  constant features, PCA outliers, batch×group confounding, multi-omics overlap);
  `--demo` plants four defect classes and asserts they are detected.
- `docs/decision/router.md` + `template.json`: intent-to-question routing and a ready
  data contract.
- `docs/decision/cards/`: 22 machine-readable method cards, validated by
  `scripts/plan/03_validate_cards.py` (required fields, script existence, journal whitelist,
  DOI format); includes ELMERF, AnnoSINE, Chloro-Count, GBLUP, AMMI/GGE,
  FastBiCmrMLM and the Oryza pangenome workflow.
- `docs/decision/en/`: English versions of all 10 scenario cards, same structure and
  whitelist-only citation policy.

### Added
- **Decision layer for analysis planning** — `scripts/plan/01_make_plan.py` turns a
  10-field data contract (JSON) into blockers + three tiers (minimal / standard /
  advanced), each mapped to real scripts with method citations; `--demo` covers four
  scenarios (RNA-seq n=3, RNA-seq n=1 guardrail, GWAS 300 accessions, multi-omics n=60).
- `docs/decision/`: data contract, scenario cards for bulk RNA-seq, GWAS and
  transcriptome×metabolome integration; citation policy restricted to the A1–A3
  journal whitelist (non-whitelisted method papers are named as tools only).

## [3.3.2] — 2026-10-19

### Added
- **Literature-driven method landings (S/A1/A2/A3/B grading)** — five new wrappers plus a
  full distilled index covering 70 screened papers (2022–2026):
  - `scripts/pangenome/05_oryza_pangenome_pipeline.sh` — genus-scale Oryza pan-genome
    Snakemake stage runner (MIT upstream, not vendored)
  - `scripts/pangenome/06_annosine.sh` — SINE annotation (AnnoSINE, MIT; needs blastn/TRF/node)
  - `scripts/phenomics/06_menet_gs.py` — multi-environment genomic prediction (MeNet;
    academic-use licence, runtime only)
  - `scripts/phenomics/07_elmerf_salt.py` — rice seedling salt-stress RGB phenotyping
    (ELMERF, Apache-2.0)
  - `scripts/phenomics/08_chlorocount.py` — chloroplast/bundle-sheath quantification
    (Chloro-Count, BSD-3-Clause)
  - All five expose `--demo`: demo fixture + dependency report; heavy upstream
    dependencies (torch/mmseg/blastn/TRF/snakemake/weights) yield an explicit SKIP with
    install commands instead of a silent failure.
- `docs/references/literature_methods_2022_2026.md` — distilled index of 70 screened
  papers graded S (6) / A1 (4) / A2 (39) / A3 (5) / B (16), with inputs/outputs, licence
  status and landing route for each.

## [3.3.1] — 2026-10-19

### Added
- **3VmrMLM-family GWAS scripts (three new wrappers)** — closing the multi-locus /
  interaction / binary-trait / multi-parent gaps left by the single-locus engines
  in `03_association.R`:
  - `scripts/gwas/09_multilocus_qtn.R` — multi-locus QTN / QTN×environment (QEI) /
    marker-pair epistasis (QQI) via IIIVmrMLM (CRAN) or Fast3VmrMLM (big-data);
    accepts PLINK prefixes or dosage CSV; `--demo` self-test in all three modes
    (measured 15 s / 22 s / ~6 min on 200 x 400 simulated data).
  - `scripts/gwas/10_case_control_qtn.R` — binary / case-control traits via
    FastBiCmrMLM mixed logistic model (algorithm auto-selected by sample size;
    Linux/WSL only — non-Linux hosts get an explicit SKIP with the alternative path).
  - `scripts/gwas/11_multiparent_qtl.R` — MAGIC / NAM / ROAM multi-parent QTL via
    mppQTL (two-stage multi-locus model); `--demo` simulated 4-way MAGIC self-test
    (150 lines x 240 markers, ~32 s).
  - `scripts/utils/vmrml_utils.R` — shared helpers: PLINK binary writer (verified
    round-trip + independent decoder), demo-data generators, engine result
    normalisation, runtime-install guidance.
- **Four distilled method notes** (`docs/references/`): `3vmrmlm_multilocus_qtn.md`
  (model, engines, Hap/NCII/mQTL modules, mppQTL section, install guide, citations),
  `fastbicmrmlm_case_control.md`, `qei_environment_interaction.md`,
  `epistasis_qqi.md`. Papers cited by DOI; no text copied.
- `docs/genomics_usage.md` v3.3 section with runnable examples; `tools_navigation.md`
  §2 now lists IIIVmrMLM / Fast3VmrMLM / FastBiCmrMLM / mppQTL with verified
  license status (GPL-3 / no LICENSE file — runtime install only, never vendored);
  SKILL.md module table, description and trigger words updated.

### Notes
- Measured on R 4.6.0 / Windows (2026-10-19): IIIVmrMLM and mppQTL load and run;
  Fast3VmrMLM's R 4.3-built DLL fails to load on R 4.6 (auto-fallback to
  IIIVmrMLM); FastBiCmrMLM has no Windows build (Linux/WSL only).

## [3.3.0] — 2026-10-19

### Added
- **Publication color-palette component (colors)** — vendored
  `third_party/colors/` from **lcpmgh/colors** (v4.0, commit `36b2cc6`,
  MIT, Copyright (c) 2025 Liang Chen; LICENSE原文已核验): Shiny 配色推荐器
  + 229 套论文插图配色（`@palettes.csv`：知乎顶刊精选 177 + ggsci/grDevices/
  RColorBrewer 52，2–51 色/套）。上游 `articles/`（知乎抓取的第三方文章）
  与 `oldversion/` **明确剔除**（MIT 不覆盖），详见 `third_party/colors/NOTICE.md`。
- **Scientific continuous-colormap component (colormaps)** — vendored
  `third_party/colormaps/@colormaps.csv` (**133 张科学连续色图 hex 数据**):
  CMasher 53 张（BSD-3-Clause, © 2019-2021 Ellert van der Velden,
  `1313e/CMasher`, 默认分支 `master`）+ colorcet 80 张（CC BY 4.0,
  © Peter Kovesi, `holoviz/colorcet`）。两上游均活跃
  （末次提交 2026-10-09 / 2026-10-12），LICENSE 原文已核验。字段
  `c_sour/c_name/c_type/n_stops/colors`（`;` 分隔 hex），类型分布
  sequential 78 / diverging 31 / cyclic 19 / rainbow 5；附快速选型表与
  R/Python 取用代码（`third_party/colormaps/README.md`）。**剔除决策**
  （2026-10-18 收录准则：末次提交 ≤ 约 1 年）：crameri / cmocean / scico /
  viridis 长期停更（2023–2024）**不入包**，仅在
  `third_party/colormaps/NOTICE.md` 的「调研后未收录的上游」表留档并附
  运行时安装命令。
- **Discrete palette data components (ltc + ggpubfigs)** — vendored
  `third_party/ltc/@palettes.csv`（**32 套**自然风调色板，MIT,
  `loukesio/ltc-color-palettes`, © 2021 ltc authors，末次提交 2026-08-30）与
  `third_party/ggpubfigs/@palettes.csv`（**15 套**色盲友好出版配色，MIT,
  `JLSteenwyk/ggpubfigs`, © 2020 Jacob L. Steenwyk，末次提交 2026-05-12）。
  二者均由上游源码（R 列表）转录为 hex 数据，LICENSE 原文已核验，
  各附 LICENSE + NOTICE + README。
- `docs/references/plot_color_palettes.md` — 蒸馏方法笔记（自有语言）：配色三类型
  （离散/连续/发散）、NPG/Lancet/NEJM/JAMA/JCO/AAAS 期刊 palette hex 直取、
  六条选色原则（≤8 组、避红绿相邻、灰度可辨、全文一致等）、ggplot2
  `scale_color_manual()` 取用代码、本地 Shiny 运行与安装命令；
  **§8 连续色图五类型方法论**（sequential/diverging/cyclic/rainbow/special
  判定：cyclic=首尾色距 < 0.05、diverging=U/∩型亮度剖面，其余为 sequential；
  上游官方分类交叉校验）+ colormaps 组件选型与 R/Python 取用代码。
- SKILL.md §4/§5.1、docs/tools_navigation.md §0/§6/§7 挂载 colors 配色速查入口；
  `third_party/NOTICE.md` 总索引、README 双语同步四个配色组件
  （colors / colormaps / ltc / ggpubfigs）规模与收录准则。
- **Read-based SV detection route (module 11 · pangenome)** —
  `scripts/pangenome/02_sv_detect.sh --mode read-based` wraps **HitSV**
  (Li G et al., *Nat Biotechnol* 2026, doi:10.1038/s41587-026-03332-9): pure
  short-read (`--seq srs`), pure long-read (`--seq lrs`, `--platform
  HIFI|ONT_Q20|ERR_PRONE|ASM`) and hybrid (`--seq hybrid`) calling + genotyping,
  outputs a genotyped VCF that feeds `03_pav_analysis.R` / `04_pan_gwas.R`.
  Ships a `--demo` end-to-end self-test (300 kb reference, simulated
  ~10× 10 kb HiFi-like reads carrying a known 500 bp DEL + 1 kb INS,
  DEL-overlap verification). **HitSV is GPL-3.0 and deliberately NOT bundled** —
  the script prints runtime-install instructions (GitHub Releases static
  binary) and records the provenance in `run_info.txt`, keeping the MIT
  licensing model of this repo intact.
- `docs/references/hitsv_sv_calling.md` — distilled method note (own wording,
  no paper text/figures copied): SV-detection route decision guide
  (assembly / graph / SRS / LRS / hybrid / ultra-low-depth), HitSV method
  essentials (repeat- & signature-density-aware breakpoint recognition,
  haplotype-resolved local assembly), rice-relevant preset guidance
  (`-P asm10` intraspecies default), integration paths, reporting checklist,
  and references (paper, tool repo, CC BY 4.0 preprint, call-result repos).
- **GAPIT multi-model support (module 7 · GWAS)** — `scripts/gwas/03_association.R`
  gains `--model` (engine `gapit` only): GLM / MLM / CMLM / SUPER / MLMM /
  FarmCPU / Blink, case-insensitive with canonical normalization; default MLM
  keeps existing behavior; the chosen model is recorded in the engine label,
  `qc_summary.txt` and `run_info.txt`. Additions are distilled method notes only
  — **no GAPIT source bundled** (GPL-2.0+ verified via DESCRIPTION 2026-10;
  runtime install `remotes::install_github("jiabowang/GAPIT")`, instructions
  printed by the script).
- `docs/references/gapit_gwas_formats.md` — distilled method note (own wording,
  no third-party tutorial text or source copied): GAPIT input formats
  (Y/GD/GM/K/CV; Numeric vs HapMap vs PLINK vs VCF), VCF→HapMap preprocessing
  (vcftools + TASSEL route), the seven-model decision table (GLM/MLM/CMLM/
  SUPER/MLMM/FarmCPU/Blink with complexity and use-case guidance), output-file
  interpretation, and citation list (GAPIT v1–v4, FarmCPU, BLINK, SUPER, P3D,
  cBLUP/sBLUP papers).

### Changed
- **Literature source coverage documented** — both READMEs and SKILL.md §5.3 now state
  exactly which databases the literature-search chain covers: T1 APIs PubMed
  (E-utilities/MeSH), CrossRef, arXiv; T2 Semantic Scholar / bioRxiv / medRxiv /
  OpenAlex; last-resort Google Scholar / Web of Science / Scopus / CNKI (institutional
  access or manual, flagged as unstable). Full-text download stays on lawful channels
  only (publisher APIs / OA·PMC·Unpaywall / CNKI sessions; no Sci-Hub-style routes).
- **Colormap stop-count claims corrected** — `@colormaps.csv` stop counts are transcribed
  verbatim from upstream `_hex.txt` files (116 maps at 256 stops, cmasher cyclic/diverging
  at 510–511, cmasher `neutral` at 2560); README/NOTICE/method-note wording updated to
  match (no resampling). A known upstream hex typo in `colors/@palettes.csv`
  (`#T3ABCF`, palette id 123) is now documented in `third_party/colors/NOTICE.md`
  instead of being silently kept.
- **Public-facing wording sweep** — bundled demo data is now called
  "示例数据 / 演示数据" everywhere in README (both languages), SKILL.md,
  CITATION.cff, CONTRIBUTING.md and docs/ (previously used "simulated data" wording).
  The demo data itself is unchanged (still program-generated placeholders,
  seed=42, never for biological conclusions); only the shop-window wording
  changed so first-time visitors do not read the package as fake-data-only.
- **`third_party/nature-skills/` upgraded to the author's latest release** — 22 skills
  (was 9), now under Apache-2.0 (repo-level LICENSE, upstream
  [Yuan1z0825/nature-skills](https://github.com/Yuan1z0825/nature-skills) commit
  `7c1cdd2`); demo `assets/` and the off-topic `nature-social-science` skill excluded
  (full provenance in `third_party/nature-skills/NOTICE.md`). New capabilities:
  paper full-text download, structured paper cards / x-ray deep reading, reference
  cross-verification, statistical-reporting review, pre-submission reviewer
  simulation, literature monitoring pipelines, paper translation, proposals,
  patent drafts, experiment logs.
- **Two-tier skill routing (SKILL.md §5)** — **default route (automatic, no user
  instruction needed)**: CNS-grade plotting (§5.1, 40 skills routed by chart type)
  plus result interpretation & summary (§5.2). **On-demand (loaded only when the
  user explicitly asks — never force-routed)**: literature search/download/reading
  (§5.3), manuscript writing / polishing / submission (§5.4), presentation
  conversion (§5.5). §5.6 documents that live web query depends on the host
  agent's tools rather than third_party skills. SKILL.md §3 now shows the default
  chain and the on-demand chain separately.
- Curated third-party skill count 528 → 541; `docs/skill_routing.md` and both
  READMEs (capability lists, prompt tables, license notes) updated accordingly.

## [3.2.0] — 2026-10-15

### Added
- **Bayesian colocalization** (`scripts/qtl/03_coloc_bayesian.R`) — self-implemented
  coloc.abf (approximate Bayes factors, H0–H4 posteriors, per-SNP shared-causal
  posterior), zero extra dependencies.
- **2D-GWAS** (`scripts/gwas/08_2d_association.R`) — pairwise trait-conditioned
  association for epistasis-like background effects.
- **GRN inference** (`scripts/integration/07_grn_boost.py`) — GRNBoost2-style TF
  regulatory network via scikit-learn.
- **Power & sample-size analysis** (`scripts/phenomics/05_power_analysis.R`) —
  t-test / GWAS (non-central χ²) / GS training-population sizing; cross-checked
  against R's `power.test`.
- **UniProt mapping automation** (`scripts/proteomics/04_uniprot_mapping.py`) —
  proteome UP000059680 → protein→gene map, cache + offline fallbacks.
- **InterProScan domain enrichment** (`scripts/proteomics/05_interpro_domains.py`).
- **miRNA target prediction** (`scripts/evolution/02_mirna_targets.py`) —
  psRNATarget-style seed/pairing scoring, dependency-free.
- **motif→TF matching** (`scripts/tf/02_motif_tf_match.py`) — MEME PWM libraries,
  log-odds matching, TF ranking.
- **QTL/BSA interval SNP extraction** (`scripts/qtl/04_qtl_region_snps.py`) —
  two-parent genotype/ΔAF comparison, promoter/UTR/exon/intron gene-region
  annotation, region VCF + 3-sheet Excel output.
- **Genome-wide BSA / QTL-seq scan** (`scripts/qtl/05_bsa_scan.py`) —
  ΔSNP-index + G′ sliding windows with simulation-based confidence lines,
  candidate-region merging, genome-wide two-track figure; completes the
  BSA chain upstream of 04.
- Tool navigation (`docs/tools_navigation.md`), promoter/TF usage guide
  (`docs/tf_promoter_usage.md`), v3.2 smoke tests in `tests/test_pipeline.sh`.
- `docs/skill_routing.md` — 528 curated skills routed to analysis modules.
- Bilingual README (English + Chinese), cover image, workflow prompt tables.
- CITATION.cff, CONTRIBUTING.md, this changelog.

## [3.1.0] — 2026-10

### Added
- Haplotype EM analysis (`07_haplotype.R`), GWAS×QTL colocalization screen
  (`02_colocalization.R`), GBLUP genomic selection with CV (`03_gs_gblup.R`),
  AMMI/GGE biplots (`04_ammi_gge.R`), XP-EHH selection scans (`07_xpehh.R`),
  KA/KS evolution (`01_ka_ks.py`), promoter k-mer enrichment (`01_promoter_kmer.py`).
- Small-RNA / splicing playbook; molecular lab protocols; PlantCV workflow note.

## [3.0.0] — 2026-09

### Added
- Full-omics expansion: variant calling, pangenome, QTL (eQTL/mQTL/pQTL),
  proteomics, epigenomics (WGBS/ATAC/ChIP), phenomics (BLUP/spectral/GS/AMMI),
  single-cell (Scanpy), spatial (Squidpy + RSTA/scGPT integration guide),
  rice database resource map.

## [2.1.0] — 2026-08

### Added
- primer & CRISPR target design module; Meta-GWAS; lab protocol companions.

## [2.0.0] — 2026-07

### Added
- Genomics expansion: variant detection chain (BWA→GATK→SnpEff), GWAS pipeline
  (PLINK QC → rMVP/GAPIT/GLM → Manhattan/QQ → loci), population genetics
  (PCA/structure, LD decay, Fst/π, ADMIXTURE, phylogeny).

## [1.0.0] — 2026-06

### Added
- Initial release: rice transcriptome + metabolome + integration pipelines
  (QC → DE → enrichment → WGCNA; OPLS-DA → pathway → biomarker; MOFA/DIABLO),
  dual R/Python backends, shared Nature-style figure specification, simulated
  demo data and end-to-end self-tests.

## [Unreleased]

### Added
- **qPCR relative quantification** (`scripts/design/03_qpcr_analysis.py`) —
  2^-ddCt from long-format Ct tables (technical-replicate averaging, calibrator
  group = 1), per-gene bar plots with SD, all-gene grid, and optional
  qPCR↔RNA-seq Pearson/Spearman cross-check with scatter.
