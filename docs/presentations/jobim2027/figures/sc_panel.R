# Single-cell figure: rustar-aligner and alevin-fry each against Cell Ranger 10.0.0 on 10x pbmc_1k_v3 (full human genome).
# A: UMIs per cell (rustar-aligner GeneFull vs Cell Ranger). B, C: UMIs per gene summed over shared cells.
# Usage: Rscript sc_panel.R <rustar GeneFull dir> <alevin-fry 10x-like dir> <cellranger outs> <out dir>
suppressPackageStartupMessages({ library(Matrix); library(ggplot2); library(cowplot) })
a <- commandArgs(TRUE); RS <- a[1]; AF <- a[2]; CR <- a[3]; OD <- a[4]
W <- as.numeric(Sys.getenv("FIG_W", "19.97")); H <- as.numeric(Sys.getenv("FIG_H", "6.2"))
GREY <- "#7A746E"; RUST <- "#C8371F"; BLUE <- "#1A73A8"; INK <- "#1D1A18"; MUTED <- "#5E5852"

mtx <- function(dir, gz) {
  f <- function(n) file.path(dir, if (gz) paste0(n, ".gz") else n)
  m <- readMM(f("matrix.mtx"))
  rownames(m) <- read.delim(f("features.tsv"), header = FALSE)$V1
  colnames(m) <- sub("-1$", "", read.delim(f("barcodes.tsv"), header = FALSE)$V1)
  as(m, "CsparseMatrix")
}
cr <- mtx(file.path(CR, "filtered_feature_bc_matrix"), TRUE)
pair <- function(m) {
  cells <- intersect(colnames(m), colnames(cr)); genes <- intersect(rownames(m), rownames(cr))
  list(cell = data.frame(x = colSums(cr[genes, cells]), y = colSums(m[genes, cells])),
       gene = data.frame(x = rowSums(cr[genes, cells]) + 1, y = rowSums(m[genes, cells]) + 1), n = length(cells))
}
rs <- pair(mtx(file.path(RS, "filtered"), FALSE)); af <- pair(mtx(file.path(AF, "filtered"), FALSE))
r <- function(d) cor(log10(d$x), log10(d$y))

th <- theme_cowplot(font_size = 20, font_family = "Arial") +
  theme(plot.title = element_text(size = 21, face = "bold"), plot.subtitle = element_text(size = 16, colour = MUTED),
        axis.title = element_text(size = 18), plot.margin = margin(6, 18, 6, 6))
panel <- function(d, colour, alpha, title, sub, yl) {
  ggplot(d, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.7, linetype = "22") +
    geom_point(colour = colour, alpha = alpha, size = 1.6, stroke = 0) +
    annotate("text", x = 0, y = Inf, hjust = 0, vjust = 1.3, size = 6.5, colour = INK, family = "Arial",
             label = sprintf("r = %.3f\nn = %s", r(d), format(nrow(d), big.mark = ","))) +
    scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) + scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    coord_equal(clip = "off") + labs(title = title, subtitle = sub, x = "Cell Ranger 10.0.0", y = yl) + th
}
pA <- panel(rs$cell, RUST, 0.7, "UMIs per cell", sprintf("%s cells called by both", format(rs$n, big.mark = ",")), "rustar-aligner")
pB <- panel(rs$gene, RUST, 0.3, "UMIs per gene", "summed over shared cells, +1", "rustar-aligner")
pC <- panel(af$gene, BLUE, 0.3, "UMIs per gene", "alevin-fry, same cells", "alevin-fry")
p <- plot_grid(pA, pB, pC, nrow = 1, labels = c("A", "B", "C"), label_size = 24, label_fontfamily = "Arial", align = "h")
ggsave(file.path(OD, "sc.png"), p, width = W, height = H, dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(OD, "sc.svg"), p, width = W, height = H, device = svglite::svglite, bg = "white")
s <- data.frame(rs_cells_shared = rs$n, r_cell = r(rs$cell), r_gene_rustar = r(rs$gene), r_gene_af = r(af$gene))
write.csv(s, file.path(OD, "sc.csv"), row.names = FALSE); print(s)
