# =============================================================================
# Sticker motif for TweedSpot (sibling of the Tweedieverse sticker).
# The five Tweedie family members (Normal, Poisson, compound Poisson-gamma,
# Gamma, inverse Gaussian) arc over a spatial spot array: a 10x Visium-style
# tissue with a spatially variable gene's expression hotspots.
# Needs motifs_tw.R (for .dist_icon and TW_MEMBERS).
# =============================================================================
library(ggplot2)

TS_GOLD <- "#F4B942"

.mini_pattern <- function(x, y, type) {
  switch(type,
    gradient = ((x + 1) / 2)^2,
    layer    = exp(-((x * 0.8 + y * 0.6) - 0.1)^2 / 0.08),
    hotspot  = exp(-((x - 0.15)^2 + (y - 0.1)^2) / 0.12),
    ring     = exp(-(sqrt(x^2 + y^2) - 0.55)^2 / 0.03),
    twin     = exp(-((x + 0.4)^2 + (y + 0.3)^2) / 0.06) + exp(-((x - 0.45)^2 + (y - 0.35)^2) / 0.06))
}

# tissue spot lattice centred at (cx, cy), half-width r; values from a pattern
.tissue <- function(cx, cy, r, n, type = "twin", col = TS_GOLD, spot = 1.2,
                    base = "#2B5675", alpha = 1) {
  g <- expand.grid(i = -n:n, j = -n:n)
  d <- data.frame(x = g$i + 0.5 * (g$j %% 2), y = g$j * sqrt(3) / 2)
  th <- atan2(d$y, d$x)
  d <- d[sqrt(d$x^2 + d$y^2) <= n * (1 + 0.06 * sin(3 * th + 0.6)), ]
  u <- d$x / n; v <- d$y / n
  val <- .mini_pattern(u, v, type); val <- (val - min(val)) / (max(val) - min(val))
  ramp <- grDevices::colorRampPalette(c(base, col))(100)
  d$fill <- ramp[pmax(1, round(val * 99) + 1)]
  d$x <- cx + d$x / n * r; d$y <- cy + d$y / n * r
  geom_point(data = d, aes(x, y), colour = d$fill, shape = 16, size = spot, alpha = alpha)
}

# The spectrum arcs over a tissue: the five Tweedie family members sit above
#     a spot array, and each links down to the spatial map they model
motif_spectrum_over_tissue <- function(m = TW_MEMBERS) {
  n <- nrow(m); ang <- seq(162, 18, length.out = n) * pi / 180
  R <- 2.55; cx <- cos(ang) * R; cy <- sin(ang) * R * 0.75 + 0.15
  tis <- c(0, -0.6); tr <- 1.3
  links <- data.frame(x = cx, y = cy - 0.38, xend = tis[1] + (cx / 2.55) * 0.9,
                      yend = tis[2] + 0.55)
  p <- ggplot() +
    geom_segment(data = links, aes(x = x, y = y, xend = xend, yend = yend),
                 colour = "white", alpha = 0.35, linewidth = 0.4, linetype = "22") +
    .tissue(tis[1], tis[2], tr, 6, "twin", spot = 1.0)
  for (i in seq_len(n)) p <- p + .dist_icon(m$name[i], cx[i], cy[i], w = 1.0, h = 0.66,
                                            col = m$col[i])
  p + coord_fixed(xlim = c(-3.0, 3.0), ylim = c(-1.95, 2.55), expand = FALSE) +
    theme_void() + hexSticker::theme_transparent()
}
