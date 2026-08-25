# ================================================================
# Shared plotting house style for the thesis: one validated palette,
# one theme, thesis-size and poster-size variants. Source this file
# at the top of any script that produces a figure, so the same
# estimator/quantity always gets the same color everywhere, and
# thesis vs poster figures only differ by one argument.
# ================================================================
library(ggplot2)

# Categorical palette matching the ggplot2-default hue family already
# used in several existing plots (kstar_d_plot, kstar_plot_N, etc. in
# ID_K_adaptive.R: ABID/ABIDE/RABID/"local FCI" hardcoded there). Kept
# those 4 exact hex values for consistency across the whole thesis, and
# extended with 2 more roles (Wasserstein, FCI global) picked from the
# same HCL family and validated (scripts/validate_palette.js, light
# mode, ALL CHECKS PASS) -- the ABIDE/local-FCI gap is a known CVD-bad
# zone (green/olive), so the 2 new colors sit in the other arc instead
# (purple/magenta, between RABID and ABID).
id_palette <- c(
  coral   = "#F8766D",  # ABID
  olive   = "#B79F00",  # ABIDE
  purple  = "#C77CFF",  # Wasserstein
  teal    = "#00BFC4",  # FCI (local)
  blue    = "#619CFF",  # RABID
  pink    = "#FF64B0"   # FCI (global)
)

# Fixed role -> color, so the same estimator/quantity keeps the same
# color in every figure across the thesis. Add new roles at the end;
# never reuse a slot for a different meaning.
id_colors <- c(
  "Wasserstein"            = "#E76BF3",
  "Wasserstein (geodesic)" = "#89029b",
  "ABID"         = "#F8766D",
  "ABIDE"        = "#A3A500",
  "FCI (global)" = "#05ab71",
  "FCI (local)"  = "#00BFC4",
  "RABID"        ="#619CFF",
  "Mean ID"      = unname(id_palette["purple"]),
  "Ground Truth" = "black"
)

# "Wasserstein (geodesic)" shares the purple hue with "Wasserstein" --
# no 7th CVD-safe hue fits the free gap in the wheel (validated, every
# candidate in the green zone fails CVD separation against olive/teal).
# Same estimator family -> same color, distinguished via linetype
# (secondary encoding) instead of a new hue.
id_linetypes <- c(
  "Wasserstein"            = "solid",
  "Wasserstein (geodesic)" = "solid",
  "ABID"                   = "solid",
  "ABIDE"                  = "solid",
  "FCI (global)"           = "solid",
  "FCI (local)"            = "solid",
  "RABID"                  = "solid",
  "Mean ID"                = "solid",
  "Ground Truth"           = "dashed"
)
# all keys identical to id_colors (same breaks/labels) so ggplot merges
# color+linetype into a single legend instead of splitting them
id_scale_linetype <- function(...) scale_linetype_manual(values = id_linetypes, ...)

# Ground-truth / reference lines (true d, y=x, etc.) are kept OUT of
# id_colors on purpose -- they are not a data series, and sharing the
# vivid palette with real estimates makes them compete for attention.
id_ref_color <- "grey20"

id_scale_color <- function(...) scale_color_manual(values = id_colors, ...)

# One theme, two contexts: "thesis" sized for an A4 figure, "poster"
# sized to read from ~2m.
theme_id <- function(context = c("thesis", "poster")) {
  context <- match.arg(context)
  base_size <- if (context == "poster") 24 else 14
  theme_bw(base_size = base_size) +
    theme(
      aspect.ratio = 1,
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

# Line/point/errorbar sizes for the same context. ggplot themes can't
# set geom aesthetics, so pass these into the geoms explicitly:
#   sz <- id_sizes("thesis"); geom_line(linewidth = sz$line)
id_sizes <- function(context = c("thesis", "poster")) {
  context <- match.arg(context)
  if (context == "poster") {
    list(line = 1.6, point = 3.5, errorbar = 1.2, ref_line = 1)
  } else {
    list(line = 0.8, point = 1.8, errorbar = 0.6, ref_line = 0.6)
  }
}
