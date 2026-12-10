#' TweedSpot: Self-Adaptive Spatial Tweedie Models for Spatially Variable Gene
#' Detection
#'
#' TweedSpot detects spatially variable genes, and more generally spatially
#' variable features, in spatial omics data. Each feature is fitted with a
#' generalized additive model with a smooth spatial surface, a size-factor
#' offset, and a Tweedie family whose variance power is learned from that
#' feature's own data. Data are supplied and returned as a
#' [SpatialExperiment::SpatialExperiment].
#'
#' @section Workflow:
#' 1. [filter_features()] removes features with too little signal to model,
#'    features the spatial smooth cannot support, and low-quality locations.
#' 2. [tweedspot()] fits one spatial Tweedie GAM per feature and stores the
#'    test statistic, p-value, adjusted p-value, effective degrees of freedom,
#'    deviance explained, and Tweedie power in `rowData()`. With `group`, it
#'    tests each feature within each cell type or domain.
#' 3. [get_tweedspot_results()] returns the results as a data frame, and
#'    [top_spatial_genes()] returns the top-ranked features.
#' 4. [plot_feature()] shows the observed signal, fitted surface, and spatial
#'    effect of one feature; [plot_top_features()] compares the spatial effects
#'    of the top features.
#'
#' For a worked example, see the package vignette:
#' `vignette("TweedSpot", package = "TweedSpot")`.
#'
#' @importFrom S4Vectors DataFrame
#' @importFrom scran computeSumFactors
#' @importFrom MatrixGenerics rowSums colSums rowMeans colMeans
#' @name TweedSpot-package
"_PACKAGE"

utils::globalVariables(c("value", "x", "y"))
