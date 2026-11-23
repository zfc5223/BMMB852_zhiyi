STATS_ENV ?= $(HOME)/edu/stats
SEED ?= 84
GENES ?= 10000
REPS ?= 3
DISPERSION ?= low
LIBRARY_SIZE ?= 1
MIN_COUNT ?= 10
FDR ?= 0.05
R = pixi run -m $(STATS_ENV) Rscript

.DEFAULT_GOAL := all
.DELETE_ON_ERROR:

all: results/summary.tsv

results/simulated_counts.csv results/simulated_design.csv &: src/simulate_counts.r
	mkdir -p results
	$(R) $< -o results/simulated_counts.csv -d results/simulated_design.csv -s $(SEED) -n $(GENES) -r $(REPS) -e $(DISPERSION) -l $(LIBRARY_SIZE) -m $(MIN_COUNT) > results/simulation.log 2>&1

results/edger.csv: results/simulated_counts.csv results/simulated_design.csv src/edger.r
	$(R) src/edger.r -c $< -d results/simulated_design.csv -o $@ -m $(MIN_COUNT) -p $(FDR) > results/edger.log 2>&1

results/deseq2.csv: results/simulated_counts.csv results/simulated_design.csv src/deseq2.r
	$(R) src/deseq2.r -c $< -d results/simulated_design.csv -o $@ -m $(MIN_COUNT) -p $(FDR) > results/deseq2.log 2>&1

results/summary.tsv: results/simulated_counts.csv results/edger.csv results/deseq2.csv src/evaluate.py
	python3 src/evaluate.py --counts results/simulated_counts.csv --edger results/edger.csv --deseq2 results/deseq2.csv --fdr $(FDR) --out results

.PHONY: all
