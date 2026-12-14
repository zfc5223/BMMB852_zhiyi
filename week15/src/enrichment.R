suppressPackageStartupMessages({
  library(edgeR)
  library(fgsea)
})
args <- commandArgs(TRUE)
design <- read.csv(args[1])
genes <- read.csv(args[2], check.names = FALSE)
stopifnot(!anyDuplicated(design$sample), !anyDuplicated(genes$id),
          setequal(design$sample, setdiff(names(genes), c("id", "name"))))
design$group <- factor(design$group, levels = c("Ctrl", "Dex"))
stopifnot(!anyNA(design), all(table(design$celltype, design$group) == 1))
model <- model.matrix(~ celltype + group, design)
coef <- match("groupDex", colnames(model))
counts <- as.matrix(genes[, design$sample])
rownames(counts) <- genes$id
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))
y <- DGEList(counts)
keep <- filterByExpr(y, design = model)
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, model)
test <- glmQLFTest(glmQLFit(y, model), coef = coef)
de <- topTags(test, n = Inf, sort.by = "none")$table
de$id <- rownames(de)
de$symbol <- genes$name[match(de$id, genes$id)]
write.csv(de, gzfile("results/differential_expression.csv.gz"), row.names = FALSE)

# Keep the most highly expressed ID for each symbol, before applying any DE cutoff.
symbols <- de[order(-de$logCPM, de$id), ]
symbols <- subset(symbols, !is.na(symbol) & symbol != "" & symbol != "-")
symbols <- symbols[!duplicated(symbols$symbol), ]
sets <- gmtPathways(args[3])
sets <- lapply(sets, intersect, symbols$symbol)
sets <- sets[lengths(sets) >= 15 & lengths(sets) <= 500]
stopifnot(length(sets) > 0)
hits <- subset(symbols, FDR < 0.05)
lists <- list(Up = hits$symbol[hits$logFC > 0], Down = hits$symbol[hits$logFC < 0])
directional_ora <- function(sets, lists, universe_size) {
  ora <- do.call(rbind, lapply(names(lists), function(direction) {
    selected <- lists[[direction]]
    overlaps <- lapply(sets, intersect, selected)
    size <- lengths(sets)
    k <- lengths(overlaps)
    data.frame(pathway = names(sets), direction, size, overlap = k,
               selected = length(selected), background = universe_size,
               expected = size * length(selected) / universe_size,
               p = phyper(k - 1, size, universe_size - size, length(selected),
                          lower.tail = FALSE),
               genes = vapply(overlaps, paste, collapse = "|", FUN.VALUE = character(1)))
  }))
  ora$FDR <- p.adjust(ora$p, "BH")
  ora[order(ora$FDR, ora$p), ]
}
ora <- directional_ora(sets, lists, nrow(symbols))
write.csv(ora, "results/ora.csv", row.names = FALSE)

ranks <- setNames(sign(symbols$logFC) * sqrt(symbols$F), symbols$symbol)
set.seed(15)
gsea <- as.data.frame(fgseaMultilevel(sets, sort(ranks, decreasing = TRUE),
                                      eps = 0, nproc = 1))
gsea$leadingEdge <- vapply(gsea$leadingEdge, paste, collapse = "|", FUN.VALUE = character(1))
gsea <- gsea[order(gsea$padj), ]
write.csv(gsea, "results/gsea.csv", row.names = FALSE)

# Use the same symbol universe for CAMERA and carry over full-library normalization.
v <- voom(y, model, plot = FALSE)
v <- v[match(symbols$id, rownames(v)), ]
index <- lapply(sets, match, table = symbols$symbol)
cam <- camera(v, index, model, contrast = coef, inter.gene.cor = 0.01)
write.csv(data.frame(pathway = rownames(cam), cam), "results/camera.csv", row.names = FALSE)

# Plot directional ORA, including terms in both directions when they qualify.
png("results/enrichment.png", 1200, 660, res = 120)
axis_max <- max(-log10(ora$FDR), -log10(0.05)) * 1.05
par(mfrow = c(1, 2), mar = c(4, 12, 2, 1))
for (direction in names(lists)) {
  best <- head(ora[ora$direction == direction & ora$FDR < 0.05, ], 5)
  if (!nrow(best)) {
    plot.new()
    title(paste(direction, "in Dex: no enriched sets"))
    next
  }
  best <- best[rev(seq_len(nrow(best))), ]
  labels <- tolower(gsub("_", " ", sub("^HALLMARK_", "", best$pathway)))
  barplot(-log10(best$FDR), names.arg = labels, horiz = TRUE, xlim = c(0, axis_max), las = 1, cex.names = 0.76,
          col = if (direction == "Up") "red2" else "royalblue", border = NA,
          xlab = expression(-log[10]("BH-adjusted p")), main = paste(direction, "in Dex"))
  abline(v = -log10(0.05), lty = 3)
}
dev.off()
source("src/pathway_figures.R")
writeLines(capture.output(sessionInfo()), "results/session.txt")
cat("Tested IDs:", nrow(de), "up/down:", sum(de$FDR < .05 & de$logFC > 0),
    sum(de$FDR < .05 & de$logFC < 0), "\nBackground symbols:", nrow(symbols),
    "up/down:", lengths(lists), "\nTested sets:", length(sets), "\n")
