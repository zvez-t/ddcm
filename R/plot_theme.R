# Internal plotting theme shared by S3 methods.
# Vignettes use inst/vignettes/_plot_theme.R with matching palette values.

.ddcm_col <- function() {
  structure(
    list(
      primary   = "#4878A8",
      secondary = "#C44E52",
      tertiary  = "#55A868",
      quaternary = "#DD8452",
      empirical = "#C44E52",
      model     = "#2D6A9F",
      keep      = "#4C72B0",
      grid      = "#E8E8E8",
      obs       = "#7A7A7A",
      smoother  = "#2A9D6B",
      actions   = c("#7B3F8A", "#2A9D6B", "#DD8452", "#4878A8", "#C44E52"),
      vintage   = c("#C44E52", "#F4A261", "#8ECAE6", "#2D6A9F")
    ),
    class = "ddcm_col"
  )
}

.ddcm_par_bump <- function(mfrow = NULL,
                           mar = c(4.2, 4.2, 2.8, 1.2),
                           ...) {
  old <- graphics::par(no.readonly = TRUE)
  graphics::par(
    mar = mar,
    las = 1L,
    bty = "n",
    cex.lab = 0.95,
    cex.axis = 0.9,
    cex.main = 1.0,
    ...
  )
  if (!is.null(mfrow)) graphics::par(mfrow = mfrow)
  invisible(old)
}

.ddcm_heatmap_pal <- function(n = 50L, style = c("blue", "green", "grey")) {
  style <- match.arg(style)
  switch(
    style,
    blue  = grDevices::hcl.colors(n, palette = "Blues", rev = FALSE),
    green = grDevices::hcl.colors(n, palette = "Greens", rev = FALSE),
    grey  = grDevices::gray.colors(n, start = 0.98, end = 0.15)
  )
}

.ddcm_panel_grid <- function(h = NULL, v = NULL) {
  col <- .ddcm_col()$grid
  if (!is.null(h)) graphics::abline(h = h, col = col, lty = 2L)
  if (!is.null(v)) graphics::abline(v = v, col = col, lty = 2L)
  invisible(NULL)
}
