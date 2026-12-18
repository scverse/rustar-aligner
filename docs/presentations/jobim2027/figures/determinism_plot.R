# Determinism figure (ggplot2 + cowplot): output of each run vs the same tool at 1 thread.
suppressPackageStartupMessages({ library(ggplot2); library(cowplot) })
args <- commandArgs(TRUE); dir <- if (length(args)) args[1] else "."
W <- as.numeric(Sys.getenv("FIG_W", "9.6")); H <- as.numeric(Sys.getenv("FIG_H", "6.2"))
d <- read.csv(file.path(dir, "determinism.csv"), stringsAsFactors = FALSE)
d <- d[!is.na(d$byte_identical) & d$byte_identical != "NA", ]
d$state <- ifelse(d$byte_identical == "TRUE", "Byte-identical",
           ifelse(d$same_records == "TRUE", "Same records, other order",
           ifelse(as.numeric(d$primary_differs) > 0, "Other primary alignment", "Records differ")))
lev <- c("Byte-identical", "Same records, other order", "Other primary alignment", "Records differ")
d$state <- factor(d$state, levels = lev)
d$run <- factor(ifelse(d$rep == 2, paste0(d$threads, " (run 2)"), as.character(d$threads)),
                levels = c("1", "4", "8", "16", "16 (run 2)"))
d$row <- factor(paste0(ifelse(d$tool == "star", "STAR", "rustar-aligner"), "  ", ifelse(grepl("Transcriptome", d$file), "transcriptome BAM", "genome SAM")))
d$row <- factor(d$row, levels = rev(sort(levels(d$row))))
d$lab <- ifelse(d$state == "Other primary alignment", format(as.numeric(d$primary_differs), big.mark = ","), "")
FILL <- c("Byte-identical" = "#2E7D4F", "Same records, other order" = "#F29A2E",
          "Other primary alignment" = "#C8371F", "Records differ" = "#5E5852")
p <- ggplot(d, aes(run, row, fill = state)) +
  geom_tile(colour = "white", linewidth = 2.5) +
  geom_text(aes(label = lab), colour = "white", size = 6, fontface = "bold", family = "Arial") +
  scale_fill_manual(values = FILL, drop = TRUE, name = NULL) + guides(fill = guide_legend(nrow = 2)) +
  scale_x_discrete(position = "top") +
  labs(x = "threads", y = NULL) +
  theme_cowplot(font_size = 22, font_family = "Arial") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.position = "bottom",
        legend.text = element_text(size = 17), legend.key.size = unit(0.7, "cm"),
        axis.title.x.top = element_text(size = 19, colour = "#5E5852", margin = margin(b = 8)))
ggsave(file.path(dir, "determinism.png"), p, width = W, height = H, dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(file.path(dir, "determinism.svg"), p, width = W, height = H, device = svglite::svglite, bg = "white")
print(table(d$row, d$state))
