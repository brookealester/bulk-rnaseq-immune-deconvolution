# Bulk RNA-seq two-group pipeline: DESeq2, GO, gene-set GSEA, and immune deconvolution

A config-driven R pipeline for a two-group bulk RNA-seq comparison (e.g. control vs. treated).
It was written for mouse whole-blood leukocyte RNA-seq but the first four steps work for any
tissue. You describe your data, samples, and thresholds in one YAML file. 

Built by Brooke A. Lester for a mouse whole-blood leukocyte RNA-seq study. (Data is unpublished, results  
here are derived from public GEO data).

## Example output (public demo data, GSE75246 microglia, LPS vs. saline)

| Sample QC (group-blind PCA) | Differential expression |
|---|---|
| ![QC PCA of all samples](docs/figures/QC_PCA.png) | ![Volcano plot](docs/figures/volcano_microglia.png) |
| **GO circle, top non-redundant terms** | **GO enrichment, every tested term ranked** |
| ![GO circle](docs/figures/GO_circle_microglia.png) | ![Ranked GO terms](docs/figures/GO_ranked_microglia.png) |

GO circle: outer ring = DEGs in each term (red = up, blue = down in LPS); inner bars = z-score,
the overall direction of the term's genes.

++*Note: the bundled demo uses FACS-sorted cells, so it shows the QC, DESeq2 and GO steps. A demo of*++  
++*the immune deconvolution step is in progress.*++

| Step | Script | What it does |
|---|---|---|
| 01 | `R/01_clean_qc.R` | Removes genes by regex (mitochondrial, predicted models, …); writes cleaned tables; group-blind PCA and sample-distance heatmap for outlier screening |
| 02 | `R/02_deseq2_volcano.R` | DESeq2 per sample set, shrunken fold changes (apeglm by default), DEG calls, volcano plot (y = −log10 adjusted p), count-outlier table, DEG overlap between sample sets |
| 03 | `R/03_go_enrichment.R` | GO over-representation for all / up / down DEGs; GO circle (term names + IDs); plot of every tested term ranked by p, in the style of Kerr et al. 2025 *J Neuroinflammation* Fig. 2E |
| 03b | `R/03b_geneset_gsea.R` | Your own gene sets: per-gene panel plot, rank-based GSEA, optional genome-wide GO GSEA filtered by keywords |
| 04 | `R/04_deconvolution.R` | **Mouse only.** mMCP-counter and/or seqImmuCC cell-type estimates, Wilcoxon tests, power, PERMANOVA, four figures, a table of which genes each method uses, and correlation of chosen genes of interest with every cell-type estimate |

## Quick start

**Try it first on the bundled public dataset.** GSE75246 (Srinivasan et al. 2016, *Nat Commun*)
covers mouse microglia and astrocytes after peripheral LPS vs. saline. See
`example_data/README.md` for the expected results.

```bash
Rscript run_pipeline.R config/example_GSE75246.yaml      # about 20 min; results in results_GSE75246/
```

**Then on your own data:**

```bash
# 1. Copy the template and edit it for your data
cp config/config_template.yaml config/my_config.yaml

# 2. Run everything (missing R/Bioconductor packages install automatically on first run)
Rscript run_pipeline.R config/my_config.yaml

# ...or only some steps (each step reads the previous step's saved outputs)
Rscript run_pipeline.R config/my_config.yaml 02 03
Rscript R/03_go_enrichment.R config/my_config.yaml
```

Requires R ≥ 4.1. Tested with R 4.6.1, DESeq2 1.52, apeglm 1.34, clusterProfiler 4.20,
org.Mm.eg.db 3.23, GOplot 1.0.2, mMCPcounter (GitHub cit-bioinfo/mMCP-counter), and immunedeconv
(GitHub omnideconv/immunedeconv).

## What you need

**A counts table** (`.xlsx`, `.csv` or `.tsv`) with one row per gene, containing:

* a gene ID column (e.g. Ensembl);
* a gene symbol column (GO, gene sets and deconvolution all match on symbols);
* one **raw integer count** column per sample, all named with the same pattern, e.g.
`S1_raw`, `S2_raw` → `raw_count_column: "{sample}_raw"`;
* optionally, normalized-count columns. If you don't have them, they are computed with DESeq2
size factors.

**A config file.** `config/config_template.yaml` explains every option. The main ones:

| Setting | Meaning |
|---|---|
| `groups.reference` / `groups.comparison` | Group names. Positive log2FC = higher in `comparison`. |
| `samples` | Each sample id and its group |
| `sample_sets` | One or more subsets to analyse, each defined by which samples to `exclude`. Results for every set are written side by side, so sensitivity analyses (with and without a suspected outlier) need no code changes. |
| `gene_filters.patterns` | Regexes for genes to drop before analysis |
| `deseq2.*` | Low-count filter, padj cutoff, fold-change cutoff, shrinkage method, genes to always label |
| `go.orgdb` | Annotation package: `org.Mm.eg.db` (mouse), `org.Hs.eg.db` (human), … |
| `geneset_gsea.genesets_file` | CSV with columns `set,gene` (see `config/genesets_STING_IFN_microglia.csv`) |
| `deconvolution.attribution_genes` | Genes whose expression you want correlated with every cell-type estimate |

Worked example: `config/example_GSE75246.yaml` runs on the public data in `example_data/`.
Anyone can run it.

## Outputs

All under `output_dir`, one sub-folder per sample set:

```
results/
├── 01_cleaning/   cleaned_counts_*.csv, cleaning_report.txt, <set>/, qc/
├── 02_deg/        <set>/Volcano_padj_*.png|pdf, DEG_list_in_volcano_*, DESeq2_full_results_*, dds_*.rds
│                  DEG_summary_all_sample_sets.csv, DEG_overlap_between_sample_sets.xlsx, Cooks_outlier_genes_per_sample.csv
├── 03_go/         <set>/GOCircle_top_terms_*, GO_KerrStyle_*, GO_enrichment_significant_terms_*.xlsx
├── 03b_geneset_gsea/  <set>/01_gene_panel/, 02_gsea/
└── 04_deconvolution/  00_marker_reference/, <set>/<method>/ (estimates, stats, figures, attribution_<gene>/)
```

## Methods in brief

* **DESeq2** with `design = ~ group`, genes with fewer than `min_total_count` reads dropped, Wald
test, BH adjustment (`alpha = padj_cutoff` for independent filtering), and fold changes
shrunk with apeglm. Shrinkage affects only fold changes, never p-values. A DEG needs
padj < cutoff **and** |log2FC| > log2(fold_change_cutoff).
* **GO:** `clusterProfiler::enrichGO` (hypergeometric test). The background is the genes
DESeq2 tested, not the whole genome. Redundant terms are collapsed with `simplify()` for the
GO circle. The odds ratio in the ranked plot is computed from each term's 2×2 table.
* **GSEA:** genes ranked by the DESeq2 Wald statistic. `clusterProfiler::GSEA` for custom sets,
`gseGO` for the genome-wide scan.
* **Deconvolution:**
  * mMCP-counter gives arbitrary-unit marker scores. Compare samples within a cell type, not
  cell types with each other. Several mouse cell types rest on a **single marker gene**; see
  the marker reference table.
  * seqImmuCC uses its LLSR algorithm and gives proportions summing to 100%. Its SVR option
  needs a CIBERSORT licence and isn't used.
  * Group comparisons use Wilcoxon rank-sum per cell type with BH correction, and PERMANOVA on
  the whole profile.

## Limits to know about

* **Small groups:** rank tests can't go below p ≈ 0.08 at 3 vs. 3, 0.05 at 4 vs. 3, or 0.03 at
4 vs. 4, however clean the separation. The power table reports this floor.
* **Attribution is correlational.** With few samples split into two groups, everything that
differs between groups correlates with everything else that does. Treat a strong
gene-vs-cell-type correlation as a lead to confirm with flow cytometry or sorted / single-cell
data, not as proof of cellular source.
* **Deconvolution is mouse-only and immune-focused.** Platelets, red cells and other unmodelled
cells aren't represented.
* The defaults in `gene_filters` are mouse-specific. Change them for other species.

## Citation

If you use this pipeline, please cite the underlying methods: DESeq2 (Love et al. 2014), apeglm
(Zhu et al. 2019), clusterProfiler (Wu et al. 2021), GOplot (Walter et al. 2015), mMCP-counter
(Petitprez et al. 2020) and seqImmuCC (Chen et al. 2018).
