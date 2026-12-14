RSCRIPT ?= Rscript
COURSE_R ?= $(RSCRIPT)
DESIGN = data/design.mrsa.2026.csv
COUNTS = data/gene_counts.mrsa.2026.csv
.PHONY: all plots course
all: plots course

plots: $(DESIGN) $(COUNTS)
	mkdir -p results
	$(RSCRIPT) src/plots.R $(DESIGN) $(COUNTS)

course: $(DESIGN) $(COUNTS)
	mkdir -p results/course
	$(COURSE_R) src/course/plot_pca.r -d $(DESIGN) -c $(COUNTS) -o results/course/pca.pdf
	$(COURSE_R) src/course/edger.r -d $(DESIGN) -c $(COUNTS) -o results/course/de.csv
	$(COURSE_R) src/course/plot_heatmap.r -d $(DESIGN) -c results/course/de.csv -o results/course/heatmap.pdf

data/%.csv:
	mkdir -p data
	curl -fLsS --retry 2 https://data.biostarhandbook.com/data/$*.csv -o $@.tmp && mv $@.tmp $@
