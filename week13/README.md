# Evaluating simulated RNA-seq differential expression

I simulated 10,000 gene counts with a known changed/unchanged label, then ran edgeR and DESeq2 on the same six samples (three A, three B). At FDR < 0.05, I compared each method's calls with the simulation truth.

## Run

From `week13/`, with Pixi and the course `~/edu/stats` environment available:

```bash
make all
```

The Makefile runs the [course simulator](https://data.biostarhandbook.com/rscript/simulate_counts.2026.r), [edgeR script](https://data.biostarhandbook.com/rscript/edger.2026.r), and [DESeq2 script](https://data.biostarhandbook.com/rscript/deseq2.2026.r) stored in `src/`, followed by my [evaluation script](src/evaluate.py). I removed the course scripts' automatic package installation so they use the existing environment. No files from earlier weeks are needed. If the stats environment is elsewhere, use `make all STATS_ENV=/path/to/stats`.

Defaults are `SEED=84`, `GENES=10000`, `REPS=3` per group, `DISPERSION=low`, `LIBRARY_SIZE=1` million reads per sample, `MIN_COUNT=10`, and `FDR=0.05`. The contrast is B versus A. To change parameters, run `make -B all SEED=85` (or change another Makefile variable). Generated CSVs, logs, and per-gene calls are in ignored `results/`; the small [summary.tsv](results/summary.tsv) is included in the repository. My run used R 4.5.3, PROPER 1.42.0, edgeR 4.8.2, and DESeq2 1.50.2.

## Results

With seed 84, 163 genes were truly changed; 132 passed the simulator's count filter. edgeR tested 2,201 genes, and DESeq2 tested 2,804. Their filters differ: the simulator and DESeq2 require at least 10 total counts, while edgeR uses `filterByExpr()`. A gene absent from a method's result was not tested and cannot be a significant call.

| Method | Scope | TP | FP | TN | FN | Precision | Recall | F1 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| edgeR | Tested genes | 46 | 4 | 2,097 | 54 | 0.920 | 0.460 | 0.613 |
| DESeq2 | Tested genes | 57 | 18 | 2,654 | 75 | 0.760 | 0.432 | 0.551 |
| edgeR | All genes | 46 | 4 | 9,833 | 117 | 0.920 | 0.282 | 0.432 |
| DESeq2 | All genes | 57 | 18 | 9,819 | 106 | 0.760 | 0.350 | 0.479 |

The **tested-gene** rows follow the instructor's FDR definitions; untested genes have no FDR. The **all-gene** rows evaluate the full pipeline by counting untested changed genes as missed (FN) and untested unchanged genes as uncalled (TN). The tested sets differ between methods, so their tested-gene scores are not directly matched-gene comparisons.

The methods did not make identical calls. All 50 edgeR positives were also DESeq2 positives; DESeq2 called 25 additional genes (11 TP and 14 FP). Over all 10,000 genes, DESeq2 recovered more changes and had a higher F1; edgeR had higher precision. On their different tested subsets, edgeR had the higher F1. I used precision = TP/(TP+FP), recall = TP/(TP+FN), and F1 = 2TP/(2TP+FP+FN). F1 is more useful here than plain accuracy because most genes are unchanged. These findings describe this seed and simulation setting.

Two mistakes show why the truth labels and observed counts can disagree:

| Gene | Truth / call | Raw counts A1–A3 / B1–B3 | Why it was called this way |
|---|---|---|---|
| `GENE-7570` | Unchanged; FP in both | 302, 326, 372 / 821, 944, 712 | The observed groups are well separated even though the simulated truth is unchanged. edgeR FDR = 0.008; DESeq2 FDR is reported as 0 after rounding. |
| `GENE-4246` | Changed; FN in both | 17, 14, 18 / 6, 2, 5 | The direction differs, but counts are low and neither adjusted p-value crosses 0.05 (edgeR 0.0797; DESeq2 0.0869). |

Rerunning the simulator with seed 84 produced byte-identical count and design CSVs. Changing the seed changes the simulated data and may change the scores.
