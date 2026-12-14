# Called from enrichment.R after fitting the paired contrast.
short_name <- function(x) tolower(gsub("_", " ", sub("^HALLMARK_", "", x)))
sig <- gsea$pathway[gsea$padj < 0.05]
if (length(sig) >= 2) {
  members <- sets[sig]
  sim <- outer(members, members, Vectorize(function(a, b)
    length(intersect(a, b)) / length(union(a, b))))
  dimnames(sim) <- list(sig, sig)
  write.csv(sim, "results/hallmark_jaccard.csv")
  tree <- hclust(as.dist(1 - sim), method = "average")
  direction <- ifelse(gsea$NES[match(sig, gsea$pathway)] > 0, "Up", "Down")
  annotation <- ComplexHeatmap::rowAnnotation(
    Direction = direction, col = list(Direction = c(Up = "red2", Down = "royalblue")),
    show_annotation_name = FALSE)
  titles <- short_name(sig)
  diag(sim) <- NA_real_
  png("results/pathway_overlap.png", 1450, 910, res = 125)
  ComplexHeatmap::draw(ComplexHeatmap::Heatmap(sim, name = "Jaccard", row_labels = titles,
    left_annotation = annotation, cluster_rows = tree, cluster_columns = tree, show_column_names = FALSE,
    column_title = "Shared membership among GSEA discoveries",
    na_col = "grey85", row_names_max_width = grid::unit(9, "cm"),
    col = circlize::colorRamp2(c(0, 0.05, 0.10), c("white", "#aac6fa", "royalblue"))))
  dev.off()
}

examples <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
png("results/ranked_enrichment.png", 1400, 600, res = 130)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
for (i in seq_along(examples)) {
  id <- examples[i]
  pd <- fgsea::plotEnrichmentData(sets[[id]], ranks)
  curve_color <- if (gsea$NES[match(id, gsea$pathway)] > 0) "red2" else "royalblue"
  plot <- ggplot2::ggplot(pd$curve, ggplot2::aes(rank, ES)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_hline(yintercept = c(pd$posES, pd$negES), colour = "grey60", linetype = 2) +
    ggplot2::geom_segment(data = pd$ticks, inherit.aes = FALSE,
                          ggplot2::aes(x = rank, xend = rank),
                          y = -pd$spreadES / 16, yend = pd$spreadES / 16, linewidth = 0.2) +
    ggplot2::geom_line(colour = curve_color, linewidth = 0.9) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = short_name(id), x = "Genes ranked from higher to lower in Dex",
                  y = "Running enrichment score")
  print(plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = i))
}
dev.off()

# GO adds parent-child relationships to the membership comparison above.
go <- jsonlite::fromJSON(args[4], simplifyVector = FALSE)
bp <- lapply(go, function(term) intersect(unlist(term$geneSymbols), symbols$symbol))
names(bp) <- vapply(go, function(term) term$exactSource, character(1))
stopifnot(!anyDuplicated(names(bp)))
bp <- bp[lengths(bp) >= 15 & lengths(bp) <= 500]
bp_ora <- directional_ora(bp, lists, nrow(symbols))
names(bp_ora)[1] <- "go_id"
go_terms <- AnnotationDbi::Term(GO.db::GOTERM)
bp_ora$term <- unname(go_terms[bp_ora$go_id])
write.csv(bp_ora, gzfile("results/go_bp_ora.csv.gz"), row.names = FALSE)

# Show the best downregulated term and each immediate parent with a known label.
down <- subset(bp_ora, direction == "Down" & FDR < 0.05 & !is.na(term))
if (nrow(down)) {
  child <- down$go_id[1]
  parents <- GO.db::GOBPPARENTS[[child]]
  parents <- parents[!is.na(go_terms[parents])]
  direction_rows <- subset(bp_ora, direction == "Down")
  annotate <- function(id) {
    i <- match(id, direction_rows$go_id)
    label <- paste(strwrap(go_terms[[id]], width = 29), collapse = "\n")
    details <- if (is.na(i)) "outside tested collection" else
      sprintf("%d / %d members down\nBH q = %.2g", direction_rows$overlap[i],
              direction_rows$size[i], direction_rows$FDR[i])
    paste(label, id, details, sep = "\n")
  }
  if (length(parents)) {
    children <- GO.db::GOBPCHILDREN[[child]]
    children <- children[children %in% down$go_id]
    png("results/go_parents.png", max(1150, length(parents) * 340, length(children) * 340), 830, res = 120)
    par(mar = c(1, 1, 3, 1))
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    title("Where does the strongest downregulated GO term sit?")
    x <- (seq_along(parents) - 0.5) / length(parents)
    arrows(0.5, 0.61, x, 0.76, length = 0.09, col = "grey40")
    text((0.5 + x)/2, 0.69, sub("^isa$", "is a", names(parents)), pos = 4, cex = 0.8)
    text(x, 0.87, vapply(parents, annotate, character(1)), cex = 0.86)
    text(0.5, 0.50, annotate(child), col = "royalblue", font = 2)
    if (length(children)) {
      cx <- (seq_along(children) - 0.5) / length(children)
      arrows(cx, 0.23, 0.5, 0.39, length = 0.09, col = "grey40")
      text((0.5 + cx)/2, 0.30, sub("^isa$", "is a", names(children)), pos = 4, cex = 0.8)
      text(cx, 0.12, vapply(children, annotate, character(1)), cex = 0.82)
    }
    dev.off()
  }
}
