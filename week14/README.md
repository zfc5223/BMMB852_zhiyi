# Sample structure and gene selection in the MRSA RNA-seq data

The count matrix contains 2,928 genes from six *S. aureus* USA300 libraries, three untreated (NT) and three treated with sodium propionate (NaP). The clearest separation among samples followed the treatment labels. NT3 differed from the other controls along a second axis. [Original study](https://pubmed.ncbi.nlm.nih.gov/36620009/)

## Sample variation and the course PCA

![PCA of the six libraries](results/pca.png)

I retained 2,514 genes with at least 1 CPM in three or more samples and ran PCA on TMM-normalized log₂ CPM. I centered each gene and kept its variance on the log-expression scale. Scaling every gene to unit variance would give a weakly varying gene the same initial weight as one with a large, consistent response.

PC1 separated the groups and explained 73.2% of the variance. PC2 explained 11.2% and separated NT3 from NT1 and NT2. In the full expression matrix, the largest within-group Euclidean distance was 33.0 and the smallest between-group distance was 54.9. Even with its PC2 displacement, NT3 remained closer to the other controls than to any treated sample. [Sample scores and library totals](results/sample_scores.csv)

The course PCA used DESeq2 variance stabilization and the 500 most variable genes. It recovered the same treatment split and NT3 displacement, with 87% of variance on PC1 and 6% on PC2. The percentages have different denominators because the transformations and gene sets both changed. The reproducible observation is the arrangement of the samples. [Course PCA](results/course/pca.pdf)

## Heatmaps selected by variance and differential expression

Blue (royalblue) marks NT and red (red2) marks NaP in the PCA and sample annotations. Within the heatmaps, blue and red encode below- and above-average expression for each gene. Both panels use the same six libraries, log₂ CPM values, row z-scores, color limits and complete-linkage clustering with Euclidean distance. The choice of rows changes the interpretation.

**Highest variance across samples.** These 30 genes were selected without group labels. Total variance includes both the difference between group means and variation among replicates. Here the columns clustered by treatment, with higher mean expression in NT for 26 genes and in NaP for four. A difference driven mainly by one library would appear as an isolated column within a row. The main blocks in this panel extend across all three replicates. [Plotted genes and values](results/heatmap_rows.csv)

![Thirty genes with the largest variance in normalized log expression](results/heatmap.png)

**Strongest evidence for the treatment contrast.** I fit an edgeR quasi-likelihood model on the same 2,514 genes and selected the 30 smallest *p*-values among genes with BH FDR < 0.05. This retains genes whose treatment effect is large relative to its uncertainty. The two lists shared 22 genes. The smallest absolute log₂ fold change was 2.55 in the DE panel and 3.53 in the variance panel. Of the 30 DE rows, 27 were higher in NT and three in NaP. [Selection membership, effects and FDR](results/selection_comparison.csv)

![Thirty genes selected by the NaP versus NT quasi-likelihood test](results/de_heatmap.png)

Row scaling gives every selected gene unit variance during clustering. It makes agreement among replicates visible, but the same shade can represent different fold changes in two genes. The DE panel is useful for inspecting the replicates behind a fitted contrast. Using its separation as independent support for that contrast would reuse the group labels that selected the rows. The course heatmap serves a different purpose. It displays all 973 rows with reported FDR ≤ 0.05 and keeps samples in design order. Its blocks summarize the breadth of the fitted response. Only a panel that clusters columns can show whether the sample order emerges from the expression data. [Course heatmap](results/course/heatmap.pdf)

## Scope of the result

The group difference is consistent across the six libraries and persists under both PCA preprocessing choices. That supports proceeding with the treatment comparison. With three replicates per group and no batch variable in the design, the plots cannot separate a treatment effect from a technical effect aligned with treatment. NT3’s position warrants checking sample preparation and sequencing QC. Its distances to the other controls give no clear reason to exclude it.

## Reproduce

From this directory, with R and the packages below available, run:

```bash
make all
```

The Makefile downloads either missing course CSV into `data/`. `make plots` runs the new analysis with edgeR, ComplexHeatmap and circlize. `make course` runs the bundled course scripts with DESeq2, edgeR, optparse, ggplot2, tibble, dplyr and gplots. If the packages live in separate environments, use `make all RSCRIPT=/path/to/analysis/Rscript COURSE_R=/path/to/course/Rscript`. The course comparison used R 4.5.3, DESeq2 1.50.2, edgeR 4.8.2 and gplots 3.3.0. The scripts come from the course stats environment; the local copies require optparse up front and fix the seed for heatmap jitter. [Analysis package versions](results/session.txt)
