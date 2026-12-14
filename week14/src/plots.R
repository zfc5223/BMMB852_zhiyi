suppressPackageStartupMessages({
  library(edgeR)
  library(ComplexHeatmap)
})
args <- commandArgs(TRUE)
design <- read.csv(args[1])
genes <- read.csv(args[2], check.names = FALSE)
stopifnot(!anyDuplicated(design$sample), !anyDuplicated(genes$id),
          setequal(design$sample, setdiff(names(genes), c("id", "name"))))
group_colors <- c(NT = "royalblue", NaP = "red2")
stopifnot(all(design$group %in% names(group_colors)))
design$color <- unname(group_colors[design$group])
counts <- as.matrix(genes[, design$sample])
rownames(counts) <- genes$id
stopifnot(all(is.finite(counts)), all(counts >= 0), all(counts == floor(counts)))
y <- DGEList(counts)
keep <- rowSums(cpm(y) >= 1) >= 3
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
expr <- cpm(y, log = TRUE, prior.count = 2)
variance <- apply(expr, 1, var)
pca <- prcomp(t(expr), scale. = FALSE)
pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
scores <- pca$x[, 1:2]
write.csv(data.frame(design, library_reads = colSums(counts), scores),
          "results/sample_scores.csv", row.names = FALSE)
png("results/pca.png", 980, 760, res = 125)
plot(scores, pch = 19, col = design$color, cex = 1.6, asp = 1,
     xlab = sprintf("PC1 (%.1f%%)", pct[1]), ylab = sprintf("PC2 (%.1f%%)", pct[2]),
     xlim = extendrange(scores[, 1], f = 0.2), ylim = extendrange(scores[, 2], f = 0.2))
legend("bottomright", names(group_colors), col = group_colors, pch = 19, bty = "n")
text(scores, design$sample, col = design$color, pos = ifelse(scores[, 1] < 0, 2, 4), cex = 0.88)
dev.off()

ids <- names(head(sort(variance[variance > 0], decreasing = TRUE), 30))
ha <- HeatmapAnnotation(group = design$group,
                        col = list(group = group_colors))
plot_set <- function(ids, title, stem) {
  z <- t(scale(t(expr[ids, ])))
  labels <- genes$name[match(ids, genes$id)]
  labels[is.na(labels) | labels == ""] <- ids[is.na(labels) | labels == ""]
  png(paste0(stem, ".png"), 1100, 1100, res = 135)
  draw(Heatmap(z, name = "Row z", row_labels = labels, top_annotation = ha,
               column_title = title, column_names_rot = 0,
               col = circlize::colorRamp2(c(-2, 0, 2), c("royalblue", "white", "red2"))))
  dev.off()
  write.csv(data.frame(id = ids, name = labels, logCPM_variance = variance[ids], z),
            paste0(stem, "_rows.csv"), row.names = FALSE)
}
plot_set(ids, "30 most variable genes", "results/heatmap")

# Fit the treatment contrast on the same retained genes and libraries.
model <- model.matrix(~ group, data.frame(group = factor(design$group, levels = c("NT", "NaP"))))
fit <- glmQLFit(estimateDisp(y, model), model)
de <- topTags(glmQLFTest(fit, coef = 2), n = Inf)$table
de_ids <- head(rownames(de)[de$FDR < 0.05], 30)
stopifnot(length(de_ids) == 30)
plot_set(de_ids, "30 strongest DE genes by quasi-likelihood test", "results/de_heatmap")
comparison <- union(ids, de_ids)
write.csv(data.frame(id = comparison, top_variance = comparison %in% ids,
                     top_DE = comparison %in% de_ids, de[comparison, c("logFC", "FDR")]),
          "results/selection_comparison.csv", row.names = FALSE)
d <- as.matrix(dist(t(expr)))
same <- outer(design$group, design$group, "==")
cat("Retained", nrow(expr), "genes; PC variance", round(pct[1:2], 2),
    "\nWithin-group distance range", range(d[upper.tri(d) & same]),
    "\nBetween-group distance range", range(d[upper.tri(d) & !same]), "\n")
writeLines(capture.output(sessionInfo()), "results/session.txt")
