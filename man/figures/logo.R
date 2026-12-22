# Reproducible hex-sticker logo for the CLDRana package
#
# The frog artwork is drawn with plain ggplot2 shapes (ellipses/polygons),
# so no external image assets or image-generation services are required.
# Requires: hexSticker, sysfonts, showtext, ggplot2.
# Install with:
#   install.packages(c("sysfonts", "showtext", "hexSticker"))
#
# Run from the package root:
#   Rscript -e 'source("man/figures/logo.R")'

library(hexSticker)
library(ggplot2)

fig_dir <- file.path("man", "figures")

# ---------------------------------------------------------------- frog art ----

# Helper: points on the outline of an (optionally rotated) ellipse
ellipse_pts <- function(cx, cy, rx, ry, rot = 0, n = 120) {
  t <- seq(0, 2 * pi, length.out = n)
  x <- rx * cos(t)
  y <- ry * sin(t)
  if (rot != 0) {
    xr <- x * cos(rot) - y * sin(rot)
    yr <- x * sin(rot) + y * cos(rot)
    x <- xr
    y <- yr
  }
  data.frame(x = cx + x, y = cy + y)
}

# Helper: circle polygon
circle_pts <- function(cx, cy, r, n = 120) ellipse_pts(cx, cy, r, r, n = n)

# Palette
green_body   <- "#6ab04c"
green_dark   <- "#2d5016"
green_legs   <- "#578f38"
green_belly  <- "#d9ecc2"
green_spot   <- "#4c8a2f"

parts <- list()
add   <- function(df, fill, grp) {
  df$fill <- fill
  df$grp  <- grp
  parts[[length(parts) + 1L]] <<- df
}

i <- 0
P <- function(...) { i <<- i + 1; as.character(i) }

# back legs
add(ellipse_pts(23, 36, 10, 15, rot = 0.45), green_legs, P())
add(ellipse_pts(77, 36, 10, 15, rot = -0.45), green_legs, P())
# feet
add(ellipse_pts(21, 23, 10, 5, rot = 0.15), green_legs, P())
add(ellipse_pts(79, 23, 10, 5, rot = -0.15), green_legs, P())
# body
add(ellipse_pts(50, 45, 27, 26), green_body, P())
# belly
add(ellipse_pts(50, 32, 16, 12), green_belly, P())
# spots
add(circle_pts(30, 46, 3.0), green_spot, P())
add(circle_pts(70, 46, 3.0), green_spot, P())
add(circle_pts(30, 36, 2.4), green_spot, P())
add(circle_pts(70, 36, 2.4), green_spot, P())
# eye bulges
add(circle_pts(36, 69, 11), green_body, P())
add(circle_pts(64, 69, 11), green_body, P())
# eyeballs
add(circle_pts(36, 69, 8), "#ffffff", P())
add(circle_pts(64, 69, 8), "#ffffff", P())
# pupils (slightly inward for a friendly look)
add(circle_pts(38.5, 70, 4.4), green_dark, P())
add(circle_pts(61.5, 70, 4.4), green_dark, P())
# eye highlights
add(circle_pts(36.5, 72.2, 1.6), "#ffffff", P())
add(circle_pts(59.5, 72.2, 1.6), "#ffffff", P())

polys <- do.call(rbind, parts)

# Smile: a quadratic-Bezier arc drawn as a clean stroke (geom_curve is
# unreliable at this scale)
t <- seq(0, 1, length.out = 60)
mouth <- data.frame(
  x = (1 - t)^2 * 38 + 2 * (1 - t) * t * 50 + t^2 * 62,
  y = (1 - t)^2 * 53 + 2 * (1 - t) * t * 47 + t^2 * 53
)

frog_art <- ggplot() +
  geom_polygon(
    data = polys,
    aes(x = x, y = y, group = grp, fill = fill),
    color = green_dark, linewidth = 0.9
  ) +
  # smile
  geom_path(
    data = mouth, aes(x = x, y = y),
    color = green_dark, linewidth = 2, lineend = "round"
  ) +
  # nostrils
  geom_point(aes(x = 46, y = 58), size = 1.5, color = green_dark) +
  geom_point(aes(x = 54, y = 58), size = 1.5, color = green_dark) +
  scale_fill_identity() +
  coord_fixed(xlim = c(8, 92), ylim = c(14, 84), expand = FALSE) +
  theme_void() +
  theme(
    panel.background = element_blank(),
    plot.background  = element_blank(),
    legend.position  = "none"
  )

# Save the frog artwork itself (transparent background) as frog.png
ggsave(
  file.path(fig_dir, "frog.png"), frog_art,
  width = 3, height = 3, units = "in", dpi = 300, bg = NA
)

# ------------------------------------------------------------------ sticker ----

sticker(
  subplot    = frog_art,
  package    = "CLDRana",
  s_x        = 1.0,        # frog position (npc)
  s_y        = 1.10,
  s_width    = 0.92,
  s_height   = 0.92,
  p_x        = 1.0,        # package-name position (npc)
  p_y        = 0.62,
  p_size     = 20,
  p_color    = "#ffffff",
  p_family   = "sans",
  p_fontsize = 12,
  h_fill     = "#7fb069",  # hexagon background: medium green
  h_color    = "#2d5016",  # hexagon border: dark green
  h_size     = 1.2,
  url        = "",
  filename   = file.path(fig_dir, "logo.png")
)

cat("Wrote:", file.path(fig_dir, "frog.png"), "and",
    file.path(fig_dir, "logo.png"), "\n")
