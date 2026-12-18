# Benchmark figure for the JOBIM 2027 poster: ggplot2 + cowplot.
# Inputs (CSV, written from the runs): bench.csv (tool,run,rep,wall_s,rss_kb), index.csv (tool,genome,wall_s,rss_kb),
# parity.csv (config,identical,total). Output: bench.png (600 dpi) and bench.svg at the poster column's physical size.
suppressPackageStartupMessages({ library(ggplot2); library(cowplot); library(scales) })
args <- commandArgs(TRUE); dir <- if (length(args)) args[1] else "."
W <- as.numeric(Sys.getenv("FIG_W", "9.6")); H <- as.numeric(Sys.getenv("FIG_H", "12"))

COL <- c("STAR 2.7.11b" = "#7A746E", "rustar-aligner" = "#C8371F")
lab_tool <- function(t) factor(ifelse(t == "star", "STAR 2.7.11b", "rustar-aligner"), levels = names(COL))
th <- theme_cowplot(font_size = 22, font_family = "Arial") +
  theme(legend.position = "none", plot.title = element_text(size = 24, face = "bold", hjust = 0),
        panel.grid.major.x = element_line(colour = "#E4DDD5", linewidth = 0.4),
        axis.title.y = element_blank(), plot.margin = margin(8, 14, 8, 4))

b <- read.csv(file.path(dir, "bench.csv"))
b$tool <- lab_tool(b$tool); b$rss_gb <- b$rss_kb * 1024 / 1e9  # rss_kb is KiB; GB = 10^9 bytes
runs <- c(index = "Genome index\u2020", align = "Alignment", quant = "+ gene & transcript\ncounts", wasp = "+ WASP", chim = "+ fusions",
          sorted = "Sorted BAM", solo = "Single-cell\n(STARsolo)")
b <- b[b$run %in% names(runs), ]
b$run <- factor(runs[b$run], levels = rev(runs))
med <- aggregate(cbind(wall_s, rss_gb) ~ tool + run, b, median)
ratio <- merge(subset(med, tool == "STAR 2.7.11b"), subset(med, tool == "rustar-aligner"), by = "run")
ratio$speed <- ratio$wall_s.x / ratio$wall_s.y; ratio$mem <- ratio$rss_gb.x / ratio$rss_gb.y
pd <- position_dodge(width = 0.8)

bars <- function(y, title, fmt, xlab, rtxt) {
  ggplot(med, aes(x = run, y = .data[[y]], fill = tool)) +
    geom_col(position = pd, width = 0.75) +
    geom_point(data = b, aes(group = tool), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8, seed = 1),
               size = 2.2, shape = 21, fill = "white", colour = "#1D1A18", stroke = 0.8) +
    geom_text(data = ratio, aes(x = run, y = Inf, label = rtxt(ratio)), inherit.aes = FALSE, hjust = 1.02, lineheight = 0.85,
              size = 5.6, fontface = "bold", colour = "#1D1A18", family = "Arial") +
    scale_fill_manual(values = COL) + scale_y_continuous(expand = expansion(mult = c(0, 0.62)), breaks = function(l) pretty(c(0, l[2] / 1.62), 3)) +
    coord_flip(clip = "off") + labs(title = title, subtitle = "right: rustar-aligner vs STAR", y = xlab) + th + theme(plot.subtitle = element_text(size = 16, colour = "#5E5852"))
}
pA <- bars("wall_s", "Wall time", function(v) sprintf("%.0f s", v), "seconds  (bars: median; dots: runs)",
           function(r) paste0(ifelse(abs(r$speed - 1) < 0.05, "same", ifelse(r$speed >= 1, sprintf("%.1f× faster", r$speed), sprintf("%.1f× slower", 1 / r$speed))),
                              sprintf("\n%.0f vs %.0f s", r$wall_s.y, r$wall_s.x)))
pB <- bars("rss_gb", "Peak resident memory", function(v) sprintf("%.0f GB", v), "GB",
           function(r) paste0(ifelse(r$mem >= 1.05, sprintf("%.1f× less", r$mem), ifelse(r$mem <= 0.95, sprintf("%.1f× more", 1 / r$mem), "same")),
                              sprintf("\n%.0f vs %.0f GB", r$rss_gb.y, r$rss_gb.x)))

legend <- get_legend(pA + theme(legend.position = "bottom", legend.title = element_blank(),
                                legend.text = element_text(size = 22)) + guides(fill = guide_legend(override.aes = list(size = 0))))
fig <- plot_grid(pA, pB, ncol = 1, labels = c("A", "B"), label_size = 28, label_fontfamily = "Arial", align = "v")
fig <- plot_grid(fig, legend, ncol = 1, rel_heights = c(1, 0.06))
ggsave(file.path(dir, "bench.png"), fig, width = W, height = H, dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(dir, "bench.svg"), fig, width = W, height = H, device = svglite::svglite, bg = "white")
write.csv(ratio[, c("run", "wall_s.x", "wall_s.y", "speed", "rss_gb.x", "rss_gb.y", "mem")], file.path(dir, "ratios.csv"), row.names = FALSE)
cat("ok\n"); print(ratio[, c("run", "speed", "mem")])
