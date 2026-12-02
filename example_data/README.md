# Example dataset: GSE75246 (LPS vs. saline, sorted mouse brain cells)

A public test dataset for the pipeline, so it can be tried without your own data.

**Source:** Srinivasan K, Friedman BA, Larson JL, et al. (2016). Untangling the brain's
neuroinflammatory and neurodegenerative transcriptional responses. *Nature Communications*
7:11295. doi:[10.1038/ncomms11295](https://doi.org/10.1038/ncomms11295). Open access, CC BY 4.0.
Data: GEO [GSE75246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75246).
If you use these data, cite the paper.

**Design:** adult C57BL/6 mice were given LPS or saline i.p. 24 h later the brains were
dissociated and microglia, astrocytes and neurons were FACS-sorted and RNA-sequenced (Illumina
HiSeq; NuGEN Ovation low-input library, not polyA-selected). n = 4–5 mice per group per cell type.

## Files

| File | Contents |
|---|---|
| `prepare_GSE75246.R` | Downloads the 28 GEO sample files and builds the two tables below. Re-run it to regenerate them from GEO. |
| `GSE75246_counts.csv` | 28,059 genes × 28 samples. `Gene_ID` (Entrez), `Gene_Name` (symbol from org.Mm.eg.db; blank for about 2,400 retired IDs), and one `<sample>_count` column per sample holding the **raw uniquely-aligned read counts** from GEO |
| `GSE75246_sample_info.csv` | Sample id, GEO accession, cell type, treatment, and the original GEO title |

Sample ids follow `<cell type>_<treatment>_<n>`: `MG` = microglia, `AS` = astrocytes, `NE` = neurons.

## Run it

```bash
Rscript run_pipeline.R config/example_GSE75246.yaml
```

`config/example_GSE75246.yaml` analyses **microglia (5 v 5)** and **astrocytes (4 v 4)** as two
sample sets from the same table. Each set keeps one cell type by excluding the other's samples.
Neurons are in the table but not in the config. Results go to `results_GSE75246/`. A full run
takes about 20 minutes on a laptop, most of it GO enrichment and GSEA.

## Expected results (use these to check your installation)

| Check | Microglia | Astrocytes |
|---|---|---|
| Genes kept after filtering (both sets) | 21,936 of 28,059 | same |
| DEGs (padj < 0.05, ≥ 1.5-fold) | **3,513** (1,708 up, 1,805 down) | **2,796** (1,430 up, 1,366 down) |
| Cxcl10 (interferon-induced) | log2FC +4.6, padj 2×10⁻⁴ | log2FC +8.3, padj 3×10⁻¹⁰² |
| Lcn2 (astrocyte LPS marker) | no padj (low count) | log2FC +8.1, padj 2×10⁻⁵⁹ |
| Type I IFN / ISG gene set (GSEA) | **NES +2.47**, padj 3×10⁻⁸ | **NES +2.61**, padj 4×10⁻¹⁰ |
| Microglia homeostatic markers (GSEA) | **NES −2.07**, padj 6×10⁻⁵ | ns |
| Interferon/innate GO terms (genome-wide GSEA) | 46, all with positive NES | 66, all with positive NES |

**What these show:**
* **QC:** the sample PCA (`01_cleaning/qc/`) separates cell type on PC1 (86%) and LPS vs. saline
  on PC2. MG_LPS_2 is the least shifted LPS microglia sample.
* **Microglia:** LPS switches off homeostatic genes. P2ry12, Gpr34 and Siglech are among the
  most significant decreases, as the paper reports. Interferon and chemokine genes rise
  (Ccl5, Ifi204, Cd300lf).
* **Astrocytes:** the top GO terms are antiviral and interferon responses (*response to virus*,
  *defense response to virus*, *response to type II interferon*).
* **Deconvolution:** step 04 runs and produces every output, but **its results aren't
  meaningful here.** mMCP-counter and seqImmuCC model blood and immune-tissue mixtures, not
  sorted brain cells. Correlations such as "Cxcl10 tracks Vessels / Mast cells" only reflect the
  LPS effect running through every estimate. Use step 04 on blood, spleen or other immune tissue.

## Note on library type

These libraries were made from total RNA without polyA selection or rRNA depletion, with a
low-input kit. That suits a software test. Don't compare absolute expression levels with
polyA-selected data.
