# Evaluating simulated RNA-seq differential expression

I simulated counts for 10,000 genes in two groups (A and B, three samples each), analyzed the counts with edgeR and DESeq2, and compared their FDR < 0.05 calls with the known `status` labels.

The simulator uses [PROPER](https://bioconductor.org/packages/PROPER/) to generate negative-binomial gene counts. It samples baseline expression and dispersion parameters from the Bottomly mouse dataset. PROPER designates 5% of genes for a change and draws their log fold changes from a normal distribution (mean 0, SD 1.5). The script scales baseline expression toward one million counts per sample; the six observed totals were 0.97–1.03 million.

## Run

From `week13/`, with Pixi and the course `~/edu/stats` environment available:

```bash
make all
```

The Makefile runs copies of the course [simulator](https://data.biostarhandbook.com/rscript/simulate_counts.2026.r), [edgeR](https://data.biostarhandbook.com/rscript/edger.2026.r), and [DESeq2](https://data.biostarhandbook.com/rscript/deseq2.2026.r) scripts in `src/`, followed by my [evaluation script](src/evaluate.py). I removed automatic package installation from the course scripts. If your stats environment is elsewhere, use `make all STATS_ENV=/path/to/stats`.

Defaults are `SEED=84`, `GENES=10000`, `REPS=3` per group, `DISPERSION=low` (Bottomly), `LIBRARY_SIZE=1` million counts per sample, `MIN_COUNT=10` total counts across the six samples, and `FDR=0.05`. The contrast is B versus A. To change a parameter and recompute, use `make -B all SEED=85`, replacing `SEED` as needed. Generated CSVs, logs, and per-gene calls are in ignored `results/`; [summary.tsv](results/summary.tsv) is included in the repository. My run used R 4.5.3, PROPER 1.42.0, edgeR 4.8.2, and DESeq2 1.50.2.

## Results

PROPER designated 500 genes for a change. The exported `status` column labels only the 163 with at least one nonzero count as `changed`; the other 337 had zero counts in every sample and are labeled `unchanged`. I used this exported label as the ground truth. Of the 163 changed genes, 132 passed the simulator's count filter. DESeq2 retained 2,804 genes using the same total-count threshold; edgeR retained 2,201 with its `filterByExpr()` rule.

| Method | Scope | TP | FP | TN | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| edgeR | Tested genes | 46 | 4 | 2,097 | 54 | 0.920 | 0.460 | 0.613 |
| DESeq2 | Tested genes | 57 | 18 | 2,654 | 75 | 0.760 | 0.432 | 0.551 |
| edgeR | All genes | 46 | 4 | 9,833 | 117 | 0.920 | 0.282 | 0.432 |
| DESeq2 | All genes | 57 | 18 | 9,819 | 106 | 0.760 | 0.350 | 0.479 |

The **tested-gene** rows use genes with an FDR value. In the **all-gene** rows, I also count filtered-out changed genes as FN and filtered-out unchanged genes as TN. The tested sets differ between methods.

All 50 edgeR positives were also called by DESeq2. DESeq2 called 25 more genes: 11 TP and 14 FP. Across all 10,000 genes, DESeq2 had higher recall and F1, while edgeR had higher precision. On their respective tested sets, edgeR had higher F1. I calculated precision = TP/(TP+FP), recall = TP/(TP+FN), and F1 = 2TP/(2TP+FP+FN). The scores apply to this simulation run.

Two misclassified genes illustrate the results:

| Gene | Truth / call | Raw counts A1–A3 / B1–B3 | Why it was called this way |
|---|---|---|---|
| `GENE-7570` | Unchanged; FP in both | 302, 326, 372 / 821, 944, 712 | The observed groups are well separated even though the simulated truth is unchanged. edgeR FDR = 0.008012; DESeq2 FDR = 3.467e-07. |
| `GENE-4246` | Changed; FN in both | 17, 14, 18 / 6, 2, 5 | The direction differs, but counts are low and neither adjusted p-value crosses 0.05 (edgeR 0.0797; DESeq2 0.0869). |

Rerunning the simulator with seed 84 produced byte-identical count and design CSVs. Changing the seed changes the simulated data and may change the scores.
