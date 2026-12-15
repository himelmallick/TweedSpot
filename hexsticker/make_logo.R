# =============================================================================
# TweedSpot hex logo: the Tweedie family (as on the Tweedieverse sticker) arcing
# over a spatial spot array.
#   Run from the package root (RStudio project):  source("hexsticker/make_logo.R")
# Requirements: install.packages(c("hexSticker", "showtext", "ggplot2", "usethis", "pkgdown"))
# =============================================================================
source("hexsticker/make_hexsticker.R")
source("hexsticker/motifs_tw.R")   # Tweedie distribution icons (shared with Tweedieverse)
source("hexsticker/motifs_ts.R")

make_pkg_sticker(
  package  = "TweedSpot",
  subplot  = motif_spectrum_over_tissue(),
  s_width  = 1.4, s_height = 1.02, s_y = 0.78,
  filename = "hexsticker/logo.png"
)

# install it as the package / website logo and refresh the browser-tab icons
usethis::use_logo("hexsticker/logo.png", retina = TRUE)
pkgdown::build_favicons(overwrite = TRUE)
