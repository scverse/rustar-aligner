# Hero figure: real chr21 alignments over CCT8, read with Bioconductor and drawn with ggplot2 + ggtranscript.
# STAR's reads stack upward (grey); rustar-aligner's reads hang downward as a reflection (rust).
# Every primary alignment lying entirely inside the window is drawn; nothing is sampled.
# Usage: Rscript hero_mirror.R <dir with star.bam, rustar.bam> <gtf> <out dir>
suppressPackageStartupMessages({
  library(GenomicAlignments); library(Rsamtools); library(rtracklayer)
  library(ggplot2); library(cowplot); library(ggtranscript)
})
a <- commandArgs(TRUE); HD <- a[1]; GTF <- a[2]; OD <- a[3]
W <- as.numeric(Sys.getenv("FIG_W", "19")); H <- as.numeric(Sys.getenv("FIG_H", "8.4")); K <- W / 19
X0 <- 29055700; X1 <- 29074000; TX <- "ENST00000286788"
GREY <- "#7A746E"; RUST <- "#C8371F"; INK <- "#1D1A18"
win <- GRanges("chr21", IRanges(X0, X1))

reads <- function(bam) {
  flag <- scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE, isSupplementaryAlignment = FALSE)
  ga <- readGAlignments(bam, param = ScanBamParam(which = win, flag = flag, what = "qname"))
  ga <- ga[start(ga) >= X0 & end(ga) <= X1]          # drop reads that jump in from outside the window
  ga <- ga[order(start(ga), end(ga), mcols(ga)$qname)] # same order for both tools, whatever their write order
  row <- disjointBins(resize(granges(ga), width(ga) + 40))  # IGV-style pile-up, 40 bp between reads
  blk <- grglist(ga); jn <- junctions(ga)
  list(n = length(ga), depth = max(row), key = paste(mcols(ga)$qname, start(ga), cigar(ga)),
       seg = data.frame(x = start(unlist(blk)), xend = end(unlist(blk)), row = rep(row, lengths(blk))),
       gap = data.frame(x = start(unlist(jn)), xend = end(unlist(jn)), row = rep(row, lengths(jn))))
}
st <- reads(file.path(HD, "star.bam")); ru <- reads(file.path(HD, "rustar.bam"))
stopifnot(identical(sort(st$key), sort(ru$key)))  # the mirror is only drawn if the two sets really match
D <- max(st$depth, ru$depth); g0 <- 0.16 * D
lift <- function(d, s) transform(d, y = s * (g0 + row))

gtf <- import(GTF); gtf <- gtf[!is.na(gtf$transcript_id) & startsWith(gtf$transcript_id, TX)]
ex <- as.data.frame(gtf[gtf$type == "exon"]); cds <- as.data.frame(gtf[gtf$type == "CDS"])
ex$y <- 0; cds$y <- 0

# Three ggplot panels stacked with cowplot: STAR reads (up), gene model + genomic axis, rustar reads (down, mirrored).
FS <- 22 * K / 1.6
XS <- scale_x_continuous(limits = c(X0, X1), expand = c(0, 0), labels = function(v) sprintf("%.3f Mb", v / 1e6))
reads_panel <- function(r, colour, flip, label) {
  ggplot(r$seg) +
    geom_segment(data = r$gap, aes(x = x, xend = xend, y = row, yend = row), colour = colour, linewidth = 0.12 * K, alpha = 0.6) +
    geom_segment(aes(x = x, xend = xend, y = row, yend = row), colour = colour, linewidth = 0.55 * K, lineend = "butt") +
    annotate("text", x = X1, y = D * 0.94, label = label, hjust = 1, vjust = if (flip) 0 else 1, size = 10 * K, fontface = "bold", colour = colour, family = "Arial") +
    XS + scale_y_continuous(limits = c(0.5, D + 0.5), expand = c(0, 0), trans = if (flip) "reverse" else "identity") +
    theme_cowplot(font_size = FS, font_family = "Arial") +
    theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0, 0, 0, 0))
}
p_star <- reads_panel(st, GREY, FALSE, sprintf("STAR 2.7.11b  ·  %s reads", format(st$n, big.mark = ",")))
p_rust <- reads_panel(ru, RUST, TRUE, sprintf("rustar-aligner  ·  %s reads", format(ru$n, big.mark = ",")))
p_gene <- ggplot(ex, aes(xstart = start, xend = end, y = y)) +
  geom_intron(data = to_intron(ex, "transcript_id"), aes(strand = strand), linewidth = 0.8 * K, colour = INK,
              arrow.min.intron.length = 1200, arrow = grid::arrow(length = grid::unit(0.18 * K, "cm"))) +
  geom_range(height = 0.35, fill = INK, colour = NA) +
  geom_range(data = cds, height = 0.7, fill = INK, colour = NA) +
  annotate("label", x = 29057300, y = 0, label = "CCT8", size = 9 * K, fontface = "bold.italic", colour = INK,
           fill = "white", border.colour = NA, label.padding = grid::unit(0.3, "lines"), family = "Arial") +
  XS + scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
  labs(x = "chr21 (GRCh38)") +
  theme_cowplot(font_size = FS, font_family = "Arial") +
  theme(axis.line.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(),
        axis.line.x = element_line(colour = "#5E5852"), axis.ticks.x = element_line(colour = "#5E5852"),
        axis.text.x = element_text(colour = "#5E5852"), axis.title.x = element_text(colour = "#5E5852", margin = margin(t = 4)),
        plot.margin = margin(6, 0, 6, 0))
p <- plot_grid(p_star, p_gene, p_rust, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.55, 1))
ggsave(file.path(OD, "hero.png"), p, width = W, height = H, dpi = 400, device = ragg::agg_png, bg = "transparent")
cat(sprintf("STAR %d reads, rustar %d reads (identical sets), max depth %d rows\n", st$n, ru$n, D))
