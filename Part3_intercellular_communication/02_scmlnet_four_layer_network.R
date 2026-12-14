#!/usr/bin/env Rscript
library(grid)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
paths <- read.delim(file.path(root, "results", "Figure_Paths.tsv"), check.names = FALSE)

panels <- list(
  C2_Tex = list("A", "Epi05-C2 → CD8 Tex", "HLA-A / HLA-E → CD8A / CD8B",
                "CellChat LR with a recipient coexpression extension"),
  SPP1_Epi03 = list("B", "SPP1⁺ macrophage → Epi03", "SPP1 → CD44 or ITGAV / ITGB1",
                    "ITGAV and ITGB1 are shown separately in the intracellular network"),
  Epi03_Endo = list("C", "Epi03 → endothelium", "LAMC1 → ITGA6 / ITGB1",
                    "ITGA6 and ITGB1 are shown separately in the intracellular network"),
  C1_CAF02 = list("D", "Epi05-C1 → CAF_MP02", "TGFB1 → TGFBR1 / TGFBR2",
                  "Receiver is a CAF program stratum. Main screen: 0/4 complete networks"),
  TGFB1_C1 = list("E", "Microenvironment → Epi05-C1", "TGFB1 → TGFBR1 / TGFBR2",
                   "Each path uses expression in the indicated sender and C1 recipient")
)

layer_names <- c("Ligand", "Receptor", "TF", "Target gene")
layer_fills <- c("#F5EFF8", "#EAF3F9", "#EAF4F0", "#FBF1E8")
layer_inks <- c("#6B407E", "#225C7C", "#246651", "#854E25")
edge_type <- c(scmlnet_main = "solid", prior_positive_kendall = "dashed",
               hla_positive_kendall = "dotted")
group_name <- c("Macro_C1QC" = "C1QC⁺ TAM", "Macro_SPP1" = "SPP1⁺ TAM",
                "APLN+ Endothelial" = "APLN⁺ endo.", "SELE+ Endothelial" = "SELE⁺ endo.",
                "SEMA3G+ Endothelial" = "SEMA3G⁺ endo.", "Fibroblast" = "Fibroblast",
                "NK" = "NK cells", "CD8_Tex" = "CD8 Tex", "CAF_MP02" = "CAF_MP02")

label <- function(value, x, y, size = 9, ink = "#213343", bold = FALSE, just = "centre") {
  grid.text(value, x, y, just = just, gp = gpar(
    fontfamily = "Arial", fontsize = size, col = ink, fontface = if (bold) "bold" else "plain"))
}

draw_panel <- function(axis) {
  d <- paths[paths$axis == axis, ]
  p <- panels[[axis]]
  label(p[[1]], .005, .965, 13, bold = TRUE, just = "left")
  label(p[[2]], .049, .965, 13, bold = TRUE, just = "left")
  label(p[[3]], .049, .893, 9.5, bold = TRUE, just = "left")
  label(p[[4]], .049, .833, 8, ink = "#4E5C6B", just = "left")

  left <- .19
  width <- .80 / nrow(d)
  x <- left + (seq_len(nrow(d)) - .5) * width
  y <- c(.64, .49, .34, .19)
  if (axis %in% c("Epi03_Endo", "TGFB1_C1")) {
    for (group in unique(d$tme_state)) {
      i <- which(d$tme_state == group)
      label(group_name[[group]], mean(x[i]), .755, 8, bold = TRUE)
      grid.lines(unit(c(min(x[i]) - .42 * width, max(x[i]) + .42 * width), "npc"),
                 unit(c(.718, .718), "npc"), gp = gpar(col = "#AEBCC7", lwd = .7))
    }
  }
  for (k in seq_along(y)) {
    grid.roundrect(.5, y[k], .982, .105, r = unit(1.3, "mm"),
                   gp = gpar(fill = layer_fills[k], col = NA))
    label(layer_names[k], .023, y[k], 8, layer_inks[k], TRUE, "left")
  }
  for (i in seq_len(nrow(d))) {
    for (k in seq_len(3)) {
      grid.segments(x[i], y[k] - .034, x[i], y[k + 1] + .036,
                    arrow = arrow(length = unit(1.45, "mm"), type = "closed"),
                    gp = gpar(col = "#526777", fill = "#526777", lwd = 1.05,
                              lty = edge_type[[d$rule[i]]]))
    }
    for (k in seq_along(y)) {
      grid.roundrect(x[i], y[k], min(.125, width * .94), .066,
                     r = unit(1.25, "mm"),
                     gp = gpar(fill = "white", col = layer_inks[k], lwd = .75))
      label(d[[c("ligand", "receptor", "tf", "target")[k]]][i], x[i], y[k], 8.6,
            layer_inks[k], TRUE)
    }
    label(sprintf("%s/%s  |  %s/%s", d$high_n[i], d$high_eligible[i],
                  d$ref_n[i], d$ref_eligible[i]), x[i], .078, 7.5)
  }
  label("High | Ref.", .023, .078, 7.5, ink = "#4E5C6B", bold = TRUE, just = "left")
}

legend <- function() {
  names <- c("scMLnet-derived main screen", "Database prior + Kendall",
             "CellChat HLA + Kendall extension")
  for (i in seq_along(names)) {
    start <- (i - 1) * .329 + .006
    grid.segments(start, .66, start + .025, .66,
                  gp = gpar(col = "#526777", lwd = 1.4, lty = edge_type[i]))
    label(names[i], start + .034, .66, 8, just = "left")
  }
  label("Fractions show sample units with the full path / eligible units for each epithelial group.",
        .006, .25, 8, ink = "#4E5C6B", just = "left")
}

draw_single <- function(axis) {
  pushViewport(viewport(x = .5, y = .55, width = .94, height = .85))
  draw_panel(axis)
  popViewport()
  pushViewport(viewport(x = .5, y = .071, width = .94, height = .12))
  legend()
  popViewport()
}

draw_combined <- function() {
  label("Directed epithelial–microenvironment signaling networks",
        .036, .967, 18, bold = TRUE, just = "left")
  label("BLCA  |  Representative ligand–receptor–TF–target paths",
        .036, .934, 10, ink = "#4E5C6B", just = "left")
  positions <- list(c(.267, .773), c(.746, .773), c(.267, .496), c(.746, .496), c(.38, .219))
  for (i in seq_along(panels)) {
    xy <- positions[[i]]
    pushViewport(viewport(x = xy[1], y = xy[2], width = if (i == 5) .69 else .455, height = .251))
    draw_panel(names(panels)[i])
    popViewport()
  }
  pushViewport(viewport(x = .5, y = .048, width = .93, height = .065))
  legend()
  popViewport()
}

save_figure <- function(name, width, height, draw, ...) {
  base <- file.path(root, "figures", name)
  devices <- list(pdf = function(path) cairo_pdf(path, width, height, bg = "white"),
                  svg = function(path) svglite::svglite(path, width, height, bg = "white"),
                  png = function(path) ragg::agg_png(path, width, height, units = "in",
                                                     res = 600, background = "white"))
  for (ext in names(devices)) {
    devices[[ext]](paste0(base, ".", ext))
    grid.newpage()
    draw(...)
    dev.off()
  }
}

for (axis in names(panels)) {
  save_figure(paste(panels[[axis]][[1]], axis, sep = "_"), 8.7, 4, draw_single, axis)
}
save_figure("BLCA_Four_Layer_Networks", 15.5, 11.4, draw_combined)
