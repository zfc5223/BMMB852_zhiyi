# Dexamethasone response in human airway smooth muscle

The course count matrix contains eight libraries from four donor cell lines, each measured under control (Ctrl) and dexamethasone (Dex) conditions. The paired comparison identified changes in genes associated with mesenchymal development and inflammatory signaling. Their estimated direction and statistical support depended on how each gene set was tested. [Study and sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

## Paired differential expression

I used edgeR to filter low counts with `filterByExpr`, apply TMM normalization and fit a quasi-likelihood model with `~ celltype + group`. The design column `celltype` identifies the donor line. Including it gives each line its own baseline and estimates the Dex effect from the four within-line comparisons. Of 78,733 input Ensembl gene IDs, 13,688 passed filtering. At BH FDR < 0.05, 1,519 were higher and 1,168 lower in Dex.

CRISPLD2 provides a check against the original study. Its raw counts increased in each matched pair (89→678, 97→623, 82→273 and 85→624). The normalized model estimated a 6.2-fold increase (log₂ fold change 2.63, FDR 7.3 × 10⁻⁸). The third pair had a smaller response, a detail hidden by the pooled effect estimate. [Original CRISPLD2 finding](https://pubmed.ncbi.nlm.nih.gov/24926665/) · [Gene-level results](results/differential_expression.csv.gz)

## Hallmark enrichment

The enrichment background contained 13,686 unique tested symbols. Where multiple Ensembl IDs mapped to one symbol, I retained the ID with the highest average log CPM. Genes outside Hallmark remained in the background because they also had a chance to enter the DE list. All three methods used the same 50 Hallmark sets and a size range of 15–500 tested members.

| Method | Analysis choice | Result at BH FDR < 0.05 |
|---|---|---|
| Directional ORA | A one-sided hypergeometric test on each up and down list. The expected overlap depends on list size, tested set size and background size. Moving the DE cutoff changes list membership. | 41 of 100 set–direction tests |
| Preranked GSEA | Rank all tested symbols by sign(log₂ fold change) × √F. A weighted running sum captures accumulation near either end, including coordinated changes below the DE cutoff. Gene-set permutations do not preserve within-sample gene correlations. Seed 15. | 13 of 50 sets |
| CAMERA | Use voom precision weights and the paired design to compare each set with the remaining genes. An assumed within-set correlation of 0.01 inflates the variance of the set statistic to account for coexpression. | 0 of 50 sets, minimum FDR 0.094 |

BH adjustment covered both directions together for ORA and all 50 sets separately for each of the other methods. The three counts cannot rank the methods by accuracy. CAMERA changes both the gene-level model and the treatment of correlation, so this comparison cannot attribute the difference in discoveries to correlation alone. [ORA overlaps](results/ora.csv) · [GSEA leading edges](results/gsea.csv) · [CAMERA results](results/camera.csv)

![Five strongest directional ORA results in each Dex list](results/enrichment.png)

Red (red2) denotes higher expression in Dex and blue (royalblue) denotes lower expression. The bar lengths summarize adjusted *p*-values. The overlaps give the magnitude. The **EMT** set contained 57 downregulated genes versus 16 expected and 51 upregulated genes versus 21 expected, out of 187 tested members. The **TNFα signaling via NF-κB** set contained 51 upregulated genes versus 17 expected out of 156. Splitting the DE lists preserves opposing responses within a set that would disappear in a single pathway average.

![Running enrichment scores for TNF signaling and EMT across the paired Dex contrast](results/ranked_enrichment.png)

The TNF curve reached its largest excursion at the Dex-high end of the ranking (NES 1.73, FDR 0.0032). The EMT curve had a peak at that end too, but the Dex-low trough was slightly deeper (NES −1.53, FDR 0.0078). The negative EMT score therefore summarizes an asymmetric, two-sided response. CAMERA also placed TNF in the up direction, with FDR 0.146. These results identify treatment-associated changes in gene expression. Direct NF-κB activity and a change in cell state would require separate measurements.

## Gene-set overlap and GO hierarchy

![Jaccard overlap among the 13 GSEA discoveries](results/pathway_overlap.png)

The white-to-blue scale shows Jaccard overlap from 0 to 0.10. Grey marks self-comparisons. The side strip gives the GSEA direction in Dex (red for up, royal blue for down). Among the 13 Hallmark GSEA discoveries, hypoxia and mTORC1 signaling had the largest membership overlap, at 9.35% of their combined tested symbols. Their NES signs were opposite. The branches use average linkage on 1 − Jaccard, calculated from all tested members. They describe shared annotation. Leading-edge overlap or correlated expression across donors would require different comparisons. [Pairwise overlaps](results/hallmark_jaccard.csv)

### GO hierarchy of the downregulated genes

The GO Biological Process analysis used the same directional ORA, symbol background and size limits as the Hallmark analysis. I tested 3,321 terms in each direction and adjusted across all 6,642 tests. Mesenchyme development had the lowest adjusted *p*-value in the Dex-down list (49 of 212 tested members, BH q = 3.25 × 10⁻⁸). [Enrichment results and contributing genes](results/go_bp_ora.csv.gz)

![QuickGO ancestor chart showing the part-of relationship between mesenchymal cell differentiation and mesenchyme development](results/quickgo_mesenchyme.png)

**Figure. GO hierarchy for two terms enriched after dexamethasone treatment.** The terms were selected from the paired Dex–control analysis of four human airway smooth muscle donor lines. The diagram comes from EMBL-EBI QuickGO. Its blue *part of* arrow links mesenchymal cell differentiation (GO:0048762) to mesenchyme development (GO:0060485). In our enrichment results, all 42 downregulated genes assigned to the child term were among the 49 hits for its parent. The child term gives a more specific description of the same expression signal. [QuickGO chart](https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/GO%3A0048762/chart?relations=is_a,part_of) · [Local hierarchy with gene counts and FDR](results/go_parents.png)

## Reproduce

From this directory run `make all` with R, edgeR, limma, fgsea, ggplot2, ComplexHeatmap, circlize, jsonlite, AnnotationDbi and GO.db available. To select an R environment, use `make all RSCRIPT=/path/to/Rscript`. The Makefile retrieves missing course CSVs, verifies the two MSigDB 2024.1 gene-set downloads by checksum, and retrieves the QuickGO figure if missing. [MSigDB release](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/) · [Analysis package versions](results/session.txt)
