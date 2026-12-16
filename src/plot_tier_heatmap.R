#!/usr/bin/env Rscript
# Categorical decay-tier heatmap (ggplot2), called by module_overlap.py.
#
# Usage:
#   Rscript plot_tier_heatmap.R <data.tsv> <legend.tsv> <out.pdf> <title> <xlabel> <ylabel> <legend title> [line label]
#
# data.tsv   : long format, one row per cell: row, col, code, self, row_order, col_order
#              (row_order 1 = top row, col_order 1 = leftmost column; self = 1 draws a
#              diagonal line across the cell: the module's own query / hub gene)
# legend.tsv : code, label, color -- legend order; every code listed is shown in the
#              legend even when it does not occur in the data
# Writes out.pdf (text stays editable in Illustrator) and out.png.

suppressPackageStartupMessages(library(ggplot2))

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 7) stop("usage: plot_tier_heatmap.R data.tsv legend.tsv out.pdf title xlabel ylabel legend_title")
data_f <- a[1]; legend_f <- a[2]; out_pdf <- a[3]
title <- a[4]; xlab <- a[5]; ylab <- a[6]; ltitle <- a[7]
xlabel_self <- if (length(a) >= 8) a[8] else "module's own gene"

# read everything as text; "NA" is a real cell code here, not a missing value
rd <- function(f) read.delim(f, colClasses = "character", quote = "", comment.char = "",
                             na.strings = character(0), check.names = FALSE)
d <- rd(data_f)
lg <- rd(legend_f)

row_lv <- unique(d$row[order(as.integer(d$row_order))])
col_lv <- unique(d$col[order(as.integer(d$col_order))])
d$row <- factor(d$row, levels = rev(row_lv))   # first row at the top
d$col <- factor(d$col, levels = col_lv)
d$code <- factor(d$code, levels = lg$code)
if (is.null(d$self)) d$self <- "0"

# one diagonal line (bottom-left to top-right) across own-gene cells, inset a little
x_in <- 0.38
own <- d[d$self == "1", ]
own$x <- as.integer(own$col); own$y <- as.integer(own$row)
cross <- data.frame(x = own$x - x_in, xend = own$x + x_in, y = own$y - x_in, yend = own$y + x_in)
cross$what <- rep(xlabel_self, nrow(cross))

# legend key: a white square with one diagonal line, like the cells
draw_key_cross <- function(data, params, size) {
  grid::grobTree(
    grid::rectGrob(gp = grid::gpar(col = "grey50", fill = "white", lwd = 0.8)),
    grid::segmentsGrob(x0 = 0.15, y0 = 0.15, x1 = 0.85, y1 = 0.85,
                       gp = grid::gpar(col = "black", lwd = (data$linewidth %||% 0.45) * .pt)))
}

p <- ggplot(d, aes(x = col, y = row, fill = code)) +
  geom_tile(colour = "grey80", linewidth = 0.3, show.legend = c(fill = TRUE, linetype = FALSE)) +
  scale_fill_manual(values = setNames(lg$color, lg$code),
                    labels = setNames(lg$label, lg$code),
                    breaks = lg$code, limits = lg$code, drop = FALSE, name = ltitle,
                    guide = guide_legend(order = 1)) +
  {if (nrow(cross) > 0)
     geom_segment(data = cross, aes(x = x, xend = xend, y = y, yend = yend, linetype = what),
                  inherit.aes = FALSE, colour = "black", linewidth = 0.45,
                  key_glyph = draw_key_cross)} +
  scale_linetype_manual(values = setNames("solid", xlabel_self), name = NULL,
                        guide = guide_legend(order = 2)) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  coord_fixed() +
  labs(title = title, x = xlab, y = ylab) +
  theme_minimal(base_size = 9) +
  theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        legend.key = element_rect(colour = "grey50", linewidth = 0.3),
        legend.key.size = unit(0.35, "cm"),
        plot.title = element_text(hjust = 0.5, size = 10))

# size the page to the matrix plus its labels (inches)
cell <- 0.2
w <- 1.5 + cell * length(col_lv) + 0.065 * max(nchar(row_lv), 1) +
  0.065 * max(nchar(c(lg$label, ltitle)), 1)
h <- 1.2 + cell * length(row_lv) + 0.065 * max(nchar(col_lv), 1)
w <- max(w, 4); h <- max(h, 2.5)

ggsave(out_pdf, p, width = w, height = h, units = "in", limitsize = FALSE)
ggsave(sub("\\.pdf$", ".png", out_pdf), p, width = w, height = h, units = "in",
       dpi = 200, limitsize = FALSE, bg = "white")
cat(sprintf("  wrote %s (+ .png) [ggplot2]\n", out_pdf))
