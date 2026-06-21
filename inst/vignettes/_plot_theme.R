# Shared plot helpers for ddcm vignettes.
# Palette values align with R/plot_theme.R (.ddcm_col()).
# Loaded from each vignette setup chunk via:
#   source(system.file("vignettes", "_plot_theme.R", package = "ddcm"))

if (!exists(".vgn_theme_loaded", envir = .GlobalEnv)) {
  assign(".vgn_theme_loaded", TRUE, envir = .GlobalEnv)

  .vgn_col <- list(
    empirical = "#C44E52",
    model     = "#2D6A9F",
    keep      = "#4C72B0",
    upgrade   = "#C44E52",
    baseline  = "#2D6A9F",
    cf        = "#C44E52",
    primary   = "#4878A8",
    secondary = "#C44E52",
    obs       = "#7A7A7A",
    smoother  = "#2A9D6B",
    grid      = "#E8E8E8",
    actions3  = c("#7B3F8A", "#2A9D6B", "#DD8452", "#4878A8", "#C44E52"),
    vintage4  = c("#C44E52", "#F4A261", "#8ECAE6", "#2D6A9F")
  )

  vgn_par <- function(mfrow = NULL, mar = c(4.2, 4.2, 2.8, 1.2), ...) {
    old <- graphics::par(no.readonly = TRUE)
    graphics::par(
      mar = mar, las = 1L, bty = "n",
      cex.lab = 0.95, cex.axis = 0.9, cex.main = 1.0,
      ...
    )
    if (!is.null(mfrow)) graphics::par(mfrow = mfrow)
    invisible(old)
  }

  vgn_par_done <- function(old) {
    if (!is.null(old)) graphics::par(old)
    invisible(NULL)
  }

  vgn_heatmap_pal <- function(n = 50L, style = c("blue", "green", "grey")) {
    style <- match.arg(style)
    switch(
      style,
      blue  = grDevices::hcl.colors(n, palette = "Blues", rev = FALSE),
      green = grDevices::hcl.colors(n, palette = "Greens", rev = FALSE),
      grey  = grDevices::gray.colors(n, start = 0.98, end = 0.15)
    )
  }

  vgn_grid_y <- function(at = c(0.25, 0.5, 0.75)) {
    graphics::abline(h = at, col = .vgn_col$grid, lty = 2L)
    invisible(NULL)
  }

  vgn_bar_counts <- function(counts, labels, col = NULL, main, xlab = "", ylab = "",
                             border = NA, ...) {
    if (is.null(col)) {
      col <- grDevices::colorRampPalette(c(.vgn_col$keep, .vgn_col$empirical))(
        max(length(counts), 2L)
      )
    }
    graphics::barplot(
      counts, names.arg = labels, col = col, border = border,
      main = main, xlab = xlab, ylab = ylab, ...
    )
  }

  vgn_series_points <- function(x, y, main, xlab, ylab, col = .vgn_col$empirical,
                                ylim = NULL, ref_h = NULL, ...) {
    if (is.null(ylim)) ylim <- range(y, na.rm = TRUE)
    graphics::plot(
      x, y, type = "b", pch = 16, lwd = 1.5, col = col,
      main = main, xlab = xlab, ylab = ylab, ylim = ylim,
      ...
    )
    if (!is.null(ref_h)) graphics::abline(h = ref_h, col = .vgn_col$grid, lty = 2L)
    invisible(NULL)
  }

  vgn_compare_mat <- function(x, mat, labels, cols = NULL, pch = NULL,
                              main, xlab, ylab, ylim = NULL, legend_pos = "topright") {
    if (is.null(cols)) cols <- c(.vgn_col$empirical, .vgn_col$model)
    if (is.null(pch)) pch <- c(16, 17)
    if (is.null(ylim)) ylim <- range(mat, na.rm = TRUE)
    graphics::matplot(
      x, mat, type = "b", pch = pch, lty = 1L, lwd = 1.8, col = cols,
      main = main, xlab = xlab, ylab = ylab, ylim = ylim
    )
    graphics::legend(
      legend_pos, legend = labels, col = cols, pch = pch,
      lty = 1L, lwd = 1.8, bty = "n", cex = 0.9
    )
    invisible(NULL)
  }

  vgn_heatmap <- function(z, main, xlab, ylab, style = "blue", n = 50L, ...) {
    S <- nrow(z)
    pal <- vgn_heatmap_pal(n, style)
    graphics::image(
      x = seq_len(S), y = seq_len(S), z = t(z),
      zlim = c(0, max(z, 1e-9)),
      col = pal, xlab = xlab, ylab = ylab, main = main, ...
    )
    invisible(NULL)
  }

  vgn_cf_barplot <- function(ccp_mat, state_labels, action_labels,
                             titles, cols = NULL, beside = TRUE) {
    if (is.null(cols)) cols <- c(.vgn_col$baseline, .vgn_col$cf)
    op <- vgn_par(mfrow = c(1, length(titles)), mar = c(4.2, 4.2, 2.8, 1.2))
    on.exit(vgn_par_done(op), add = TRUE)
    for (i in seq_along(titles)) {
      graphics::barplot(
        t(ccp_mat[[i]]),
        beside = beside,
        names.arg = state_labels,
        col = if (beside) cols else cols[seq_len(nrow(ccp_mat[[i]]))],
        main = titles[i],
        xlab = "State", ylab = "Probability",
        ylim = c(0, 1), border = NA
      )
      if (beside && length(action_labels) > 1L) {
        graphics::legend(
          "topright", legend = action_labels,
          fill = cols[seq_len(length(action_labels))], bty = "n", cex = 0.85
        )
      }
    }
    invisible(NULL)
  }

  vgn_state_paths <- function(periods, paths, legend, cols, lty, lwd = 2,
                               main, xlab = "Period", ylab = "State",
                               ylim = NULL) {
    if (is.null(ylim)) ylim <- range(unlist(paths), na.rm = TRUE)
    op <- vgn_par(mar = c(4.2, 4.2, 2.8, 1.2))
    on.exit(vgn_par_done(op), add = TRUE)
    graphics::plot(
      periods, paths[[1L]], type = "l", lwd = lwd[1L], lty = lty[1L],
      col = cols[1L], main = main, xlab = xlab, ylab = ylab, ylim = ylim
    )
    if (length(paths) > 1L) {
      for (i in 2:length(paths)) {
        graphics::lines(
          periods, paths[[i]], lty = lty[i], lwd = lwd[i], col = cols[i]
        )
      }
    }
    graphics::legend(
      "topright", legend = legend, col = cols, lty = lty, lwd = lwd,
      bty = "n", cex = 0.9
    )
    invisible(NULL)
  }

  vgn_belief_image <- function(belief_mat, map_path, obs_path = NULL,
                                periods, main, ylab = "State") {
    op <- vgn_par(mar = c(4.2, 4.2, 2.8, 1.2))
    on.exit(vgn_par_done(op), add = TRUE)
    graphics::image(
      x = periods, y = seq_len(nrow(belief_mat)),
      z = t(belief_mat),
      col = grDevices::hcl.colors(20L, "Blues", rev = TRUE),
      xlab = "Period", ylab = ylab, main = main
    )
    graphics::lines(periods, map_path, col = .vgn_col$secondary, lty = 2L, lwd = 2.5)
    if (!is.null(obs_path)) {
      graphics::lines(periods, obs_path, col = .vgn_col$obs, lty = 3L, lwd = 1.5)
    }
    graphics::legend(
      "topright",
      legend = c("MAP path", if (!is.null(obs_path)) "Observed" else NULL),
      col = c(.vgn_col$secondary, if (!is.null(obs_path)) .vgn_col$obs else NULL),
      lty = c(2L, if (!is.null(obs_path)) 3L else NULL),
      lwd = c(2.5, if (!is.null(obs_path)) 1.5 else NULL),
      bty = "n", cex = 0.85
    )
    invisible(NULL)
  }
}
