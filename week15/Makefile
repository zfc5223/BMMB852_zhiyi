RSCRIPT ?= Rscript
DESIGN = data/design.airway.2026.csv
COUNTS = data/gene_counts.airway.2026.csv
GMT = data/h.all.v2024.1.Hs.symbols.gmt
GO = data/c5.go.bp.v2024.1.Hs.json
.PHONY: all
all: $(DESIGN) $(COUNTS) $(GMT) $(GO) results/quickgo_mesenchyme.png
	mkdir -p results
	$(RSCRIPT) src/enrichment.R $(DESIGN) $(COUNTS) $(GMT) $(GO)

data/%.csv:
	mkdir -p data
	curl -fLsS --retry 2 https://data.biostarhandbook.com/data/$*.csv -o $@.tmp && mv $@.tmp $@

$(GMT):
	mkdir -p data
	curl -fLsS --retry 2 https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/$(notdir $(GMT)) -o $@.tmp
	echo "ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772  $@.tmp" | sha256sum -c -
	mv $@.tmp $@

$(GO):
	mkdir -p data
	curl -fLsS --retry 2 https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/$(notdir $(GO)) -o $@.tmp
	echo "05912c64b81dfb5ed55d94bb09e3cd6dcca293464f3c5338d53320d810e24ec3  $@.tmp" | sha256sum -c -
	mv $@.tmp $@

results/quickgo_mesenchyme.png:
	mkdir -p results
	curl -fLsS --retry 2 -H 'Accept: image/png' 'https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/GO%3A0048762/chart?relations=is_a,part_of' -o $@.tmp
	mv $@.tmp $@
