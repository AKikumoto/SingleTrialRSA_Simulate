# basic_theme.R, a subset: the functions of the lab's basic_theme.R that this repository's scripts call,
# copied verbatim with the comments above each, on 2026-12-06 from CFDLab_projects/resources/lib_R/basic_theme.R
# (md5 28c63fe87e9fe4b5e4891f8b716589e1). That file is the parent: fix it there and copy again, never edit here.
# configs/paths.R reads this folder only where the lab's lib_R is not found.
# Functions: theme_bwL
# Packages they call: ggplot2

# theme_bwL: the lab's ggplot theme, carrying the numbers of the lab's figure style sheet
# (CFDLab_wiki reference/lab_figure_style.md, The Numbers; PI, 2026-12-01): axis titles 1.25 times
# the text, every other word at the text size. Legends and facet strips stay hidden as before, so
# panels label in place; a project's theme.R shows them again
#   base_size: the text size in pt, 7 in a paper, 8 in a grant
#   base_family: the font family
theme_bwL <- function(base_size = 7, base_family = "Helvetica") {
  # the axes and ticks, 0.75 pt in the PDF: a ggplot2 linewidth of X / .pt draws 0.75 X pt (its
  # unit is 1/96 inch, not a point), so a width of X pt is written X * 96 / 72 / .pt
  lw <- 0.75 * 96 / 72 / ggplot2::.pt
  th <- theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(colour = "black"),
      axis.title = element_text(size = base_size * 1.25),
      axis.text = element_text(size = base_size, colour = "black"),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      strip.text = element_blank(),
      plot.title = element_text(size = base_size, hjust = 0),
      plot.tag = element_text(size = base_size + 2, face = "bold"),
      axis.line = element_line(linewidth = lw, colour = "black"),
      axis.ticks = element_line(linewidth = lw, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(4, 4, 4, 4, "pt"),
      legend.key = element_blank(),
      legend.position = "none",
      strip.background = element_blank())
  # points 1.5 times what theme_bw gives at this text size (PI, 2026-12-01): from ggplot2 4.0 the
  # theme sets the default point size, base_size / 11 * 1.5, so 7 pt text made the points small
  if (utils::packageVersion("ggplot2") >= "4.0.0") {
    th <- th + theme(geom = element_geom(pointsize = 1.5 * base_size / 11 * 1.5))
  }
  th
}
