## plot.R -- plot.inla.check: overview and detail plots.
#' @importFrom grDevices devAskNewPage
#' @importFrom graphics abline axis legend lines mtext par plot.new points
#'   polygon rect segments title
NULL

## ---- component type classification -----------------------------------------

.ordered_models <- c("rw1", "rw2", "crw2", "ar1", "ar", "ou", "seasonal")

.comp_type <- function(ci) ci$type %||% "graph"

## ---- per-node max log10 BF (same logic as inla.check.nodes) -------------------------

.node_log10bf <- function(blocks, tab, comp_start, comp_len) {
  comp_idx <- seq.int(comp_start, length.out = comp_len)
  out <- rep(NA_real_, comp_len)
  bf <- exp(tab$logBF)
  for (i in seq_along(blocks)) {
    V <- blocks[[i]]
    hit <- V[V >= comp_start & V <= comp_start + comp_len - 1L]
    pos <- hit - comp_start + 1L
    val <- log10(bf[i])
    out[pos] <- pmax(out[pos], val, na.rm = TRUE)
  }
  out
}

## ---- strip drawing (one component) -----------------------------------------

.draw_strip <- function(ci, tab, blocks, flag_bf, rho2_floor,
                        xlim = NULL, show_legend = FALSE) {
  type <- .comp_type(ci)
  bidx <- ci$block_idx
  if (!length(bidx)) {
    plot.new(); return(invisible())
  }
  id_vals <- if (!is.null(ci$id)) ci$id else seq_len(ci$length)
  if (is.null(xlim)) xlim <- range(id_vals)

  bf <- exp(tab$logBF[bidx])
  log10bf <- log10(bf)
  rho2 <- tab$rho2_mode[bidx]
  clusters <- tab$cluster[bidx]
  informed <- rho2 >= rho2_floor
  log10_flag <- log10(flag_bf)
  ylim <- range(c(0, log10_flag, log10bf[is.finite(log10bf)]), na.rm = TRUE)
  ylim[2] <- ylim[2] + diff(ylim) * 0.08

  col_informed <- "black"
  col_weak <- grDevices::grey(0.75)
  col_flag_pt <- grDevices::rgb(0.85, 0.35, 0.2)
  col_flag_shade <- grDevices::rgb(0.85, 0.35, 0.2, 0.15)

  if (type == "ordered") {
    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = expression(log[10](BF)),
         axes = FALSE, frame.plot = FALSE)
    axis(1, at = pretty(xlim)); axis(2, las = 1)
    abline(h = log10_flag, lty = 2, col = grDevices::grey(0.5))
    ## Shade flagged clusters
    cl_ids <- unique(clusters[!is.na(clusters)])
    for (cid in cl_ids) {
      cmask <- which(!is.na(clusters) & clusters == cid)
      cl_lo <- min(id_vals[ci$block_lo[cmask]])
      cl_hi <- max(id_vals[ci$block_hi[cmask]])
      rect(cl_lo, ylim[1], cl_hi, ylim[2], col = col_flag_shade, border = NA)
    }
    ## Draw segments
    for (j in seq_along(bidx)) {
      lo <- id_vals[ci$block_lo[j]]; hi <- id_vals[ci$block_hi[j]]
      col <- if (!informed[j]) col_weak
             else if (!is.na(clusters[j])) col_flag_pt
             else col_informed
      segments(lo, log10bf[j], hi, log10bf[j], lwd = 3, lend = 1, col = col)
    }
  } else if (type == "iid") {
    ## One point per node: max log10(BF) over its informed blocks
    node_bf <- .node_log10bf(blocks[bidx], tab[bidx, , drop = FALSE],
                             ci$start, ci$length)
    node_rho2 <- rep(NA_real_, ci$length)
    for (j in seq_along(bidx)) {
      pos <- ci$block_positions[[j]]
      node_rho2[pos] <- pmax(node_rho2[pos], rho2[j], na.rm = TRUE)
    }
    node_cluster <- rep(NA_integer_, ci$length)
    for (j in seq_along(bidx)) {
      if (!is.na(clusters[j])) {
        pos <- ci$block_positions[[j]]
        node_cluster[pos] <- clusters[j]
      }
    }
    has_val <- !is.na(node_bf)
    xv <- id_vals[has_val]; yv <- node_bf[has_val]
    nr <- node_rho2[has_val]; nc <- node_cluster[has_val]
    ylim <- range(c(0, log10_flag, yv[is.finite(yv)]), na.rm = TRUE)
    ylim[2] <- ylim[2] + diff(ylim) * 0.08
    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = expression(log[10](BF)),
         axes = FALSE, frame.plot = FALSE)
    axis(1, at = pretty(xlim)); axis(2, las = 1)
    abline(h = log10_flag, lty = 2, col = grDevices::grey(0.5))
    col_vec <- ifelse(is.na(nr) | nr < rho2_floor, col_weak,
                      ifelse(!is.na(nc), col_flag_pt, col_informed))
    points(xv, yv, pch = 16, cex = 0.6, col = col_vec)
  } else {
    ## Graph / spatial: per-node points
    node_bf <- .node_log10bf(blocks[bidx], tab[bidx, , drop = FALSE],
                             ci$start, ci$length)
    node_rho2 <- rep(NA_real_, ci$length)
    for (j in seq_along(bidx)) {
      pos <- ci$block_positions[[j]]
      node_rho2[pos] <- pmax(node_rho2[pos], rho2[j], na.rm = TRUE)
    }
    node_cluster <- rep(NA_integer_, ci$length)
    for (j in seq_along(bidx)) {
      if (!is.na(clusters[j])) {
        pos <- ci$block_positions[[j]]
        node_cluster[pos] <- clusters[j]
      }
    }
    has_val <- !is.na(node_bf)
    xv <- id_vals[has_val]; yv <- node_bf[has_val]
    nr <- node_rho2[has_val]; nc <- node_cluster[has_val]
    ylim <- range(c(0, log10_flag, yv[is.finite(yv)]), na.rm = TRUE)
    ylim[2] <- ylim[2] + diff(ylim) * 0.08
    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = expression(log[10](BF)),
         axes = FALSE, frame.plot = FALSE)
    axis(1, at = pretty(xlim)); axis(2, las = 1)
    abline(h = log10_flag, lty = 2, col = grDevices::grey(0.5))
    col_vec <- ifelse(is.na(nr) | nr < rho2_floor, col_weak,
                      ifelse(!is.na(nc), col_flag_pt, col_informed))
    points(xv, yv, pch = 16, cex = 0.6, col = col_vec)
    mtext("index order is not spatial; map inla.check.nodes(res) for the spatial picture",
          side = 1, line = 2.5, cex = 0.65, adj = 0, col = grDevices::grey(0.4))
  }

  mtext(ci$tag, side = 1, line = if (type == "graph") 3.8 else 2.5,
        cex = 0.8, font = 2)

  if (show_legend) {
    legend("topright", bty = "n", cex = 0.65,
           legend = c("informed", "weakly informed",
                      bquote(BF == .(flag_bf)), "flagged cluster"),
           lty = c(1, 1, 2, NA), lwd = c(2, 2, 1, NA),
           pch = c(NA, NA, NA, 15),
           col = c(col_informed, col_weak, grDevices::grey(0.5), col_flag_shade),
           pt.cex = c(NA, NA, NA, 2))
  }
}

## ---- posterior panel (detail view) ------------------------------------------

.draw_posterior <- function(ci, xlim = NULL, flag_bf = 10, rho2_floor = 0.1,
                            tab = NULL, blocks = NULL) {
  if (is.null(ci$mean)) { plot.new(); return(invisible()) }
  id_vals <- ci$id
  if (is.null(xlim)) xlim <- range(id_vals)
  in_range <- id_vals >= xlim[1] & id_vals <= xlim[2]
  xv <- id_vals[in_range]
  mn <- ci$mean[in_range]; lo <- ci$lower[in_range]; hi <- ci$upper[in_range]
  ylim <- range(c(lo, hi), na.rm = TRUE)
  type <- .comp_type(ci)

  col_flag_shade <- grDevices::rgb(0.85, 0.35, 0.2, 0.15)
  col_flag_pt <- grDevices::rgb(0.85, 0.35, 0.2)

  if (type == "ordered") {
    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = "posterior",
         axes = FALSE, frame.plot = FALSE)
    axis(1, at = pretty(xlim)); axis(2, las = 1)
    ## 95% band
    polygon(c(xv, rev(xv)), c(lo, rev(hi)),
            col = grDevices::grey(0.85), border = NA)
    lines(xv, mn, lwd = 1.5)
    ## Shade flagged clusters
    if (!is.null(tab)) {
      bidx <- ci$block_idx
      clusters <- tab$cluster[bidx]
      cl_ids <- unique(clusters[!is.na(clusters)])
      for (cid in cl_ids) {
        cmask <- which(!is.na(clusters) & clusters == cid)
        cl_lo <- min(id_vals[ci$block_lo[cmask]])
        cl_hi <- max(id_vals[ci$block_hi[cmask]])
        rect(cl_lo, ylim[1], cl_hi, ylim[2], col = col_flag_shade, border = NA)
      }
    }
  } else {
    ## iid or graph: points with error bars
    plot(NULL, xlim = xlim, ylim = ylim, xlab = "", ylab = "posterior",
         axes = FALSE, frame.plot = FALSE)
    axis(1, at = pretty(xlim)); axis(2, las = 1)
    ## Colour flagged nodes
    col_vec <- rep("black", length(xv))
    if (!is.null(tab) && !is.null(blocks)) {
      bidx <- ci$block_idx
      node_cluster <- rep(NA_integer_, ci$length)
      for (j in seq_along(bidx)) {
        if (!is.na(tab$cluster[bidx[j]])) {
          pos <- ci$block_positions[[j]]
          node_cluster[pos] <- tab$cluster[bidx[j]]
        }
      }
      in_comp <- which(in_range)
      nc <- node_cluster[in_comp]
      col_vec[!is.na(nc)] <- col_flag_pt
    }
    segments(xv, lo, xv, hi, col = grDevices::grey(0.7))
    points(xv, mn, pch = 16, cex = 0.5, col = col_vec)
  }
}

## ---- return data.frame builder ----------------------------------------------

.plot_return_df <- function(ci, tab, blocks) {
  type <- .comp_type(ci)
  bidx <- ci$block_idx
  if (!length(bidx)) {
    return(data.frame(component = character(0), type = character(0),
                      item = integer(0), lo = integer(0), hi = integer(0),
                      log10BF = numeric(0), informed = logical(0),
                      cluster = integer(0), stringsAsFactors = FALSE))
  }

  if (type == "ordered") {
    id_vals <- if (!is.null(ci$id)) ci$id else seq_len(ci$length)
    data.frame(
      component = ci$tag,
      type = "ordered",
      item = bidx,
      lo = id_vals[ci$block_lo],
      hi = id_vals[ci$block_hi],
      log10BF = log10(exp(tab$logBF[bidx])),
      informed = tab$rho2_mode[bidx] >= 0.1,
      cluster = tab$cluster[bidx],
      stringsAsFactors = FALSE)
  } else {
    ## Per-node rows
    node_bf <- .node_log10bf(blocks[bidx], tab[bidx, , drop = FALSE],
                             ci$start, ci$length)
    node_rho2 <- rep(NA_real_, ci$length)
    for (j in seq_along(bidx)) {
      pos <- ci$block_positions[[j]]
      node_rho2[pos] <- pmax(node_rho2[pos], tab$rho2_mode[bidx[j]], na.rm = TRUE)
    }
    node_cluster <- rep(NA_integer_, ci$length)
    for (j in seq_along(bidx)) {
      if (!is.na(tab$cluster[bidx[j]])) {
        pos <- ci$block_positions[[j]]
        node_cluster[pos] <- tab$cluster[bidx[j]]
      }
    }
    has_val <- !is.na(node_bf)
    id_vals <- if (!is.null(ci$id)) ci$id else seq_len(ci$length)
    data.frame(
      component = ci$tag,
      type = type,
      item = which(has_val),
      lo = NA_integer_,
      hi = NA_integer_,
      log10BF = node_bf[has_val],
      informed = !is.na(node_rho2[has_val]) & node_rho2[has_val] >= 0.1,
      cluster = node_cluster[has_val],
      stringsAsFactors = FALSE)
  }
}

## ---- main plot method -------------------------------------------------------

#' Plot a inla.check result
#'
#' Draws the diagnostic as \eqn{\log_{10}(BF)} strips along the
#' latent field.
#'
#' @param x A `inla.check` object.
#' @param component Character or `NULL`. `NULL` (default) draws one strip
#'   per assessed component (overview). A component name draws a detail
#'   view: posterior mean on top (if available from the INLA fit) and the
#'   BF strip below.
#' @param \dots Extra arguments. `xlim` (numeric length 2) zooms to a
#'   range in the component's index units.
#'
#' @details
#' **Overview mode** (`component = NULL`): one horizontal strip per
#' component. For ordered components (rw1, ar1, ...) each block is a
#' horizontal segment spanning its node range, with height
#' \eqn{\log_{10}(BF)}. For iid and graph/spatial components, each node
#' is a point at its maximum BF across blocks.
#'
#' **Detail mode** (`component = "name"`): two panels when INLA posterior
#' means are available (top: posterior mean with flagged region; bottom:
#' BF strip), one panel otherwise.
#'
#' **Colours.** Informed blocks/nodes: black. Weakly informed
#' (\eqn{\rho^2 <} `rho2_floor`): grey. Flagged clusters: orange shading
#' (ordered) or coloured points (iid/graph). A dashed horizontal line
#' marks the `flag_bf` threshold.
#'
#' Graph and spatial components are shown in index order, which is not
#' necessarily spatial. Use [inla.check.nodes()] for per-node values to map onto
#' your own coordinates.
#'
#' @return Invisibly, a `data.frame` of what was drawn: `component`,
#'   `type` (ordered/iid/graph), `item` (block or node id), `lo`, `hi`
#'   (`NA` for node-level rows), `log10BF`, `informed`, `cluster`.
#'
#' @seealso [inla.check()], [inla.check.nodes()]
#' @method plot inla.check
#' @export
plot.inla.check <- function(x, component = NULL, ...) {
  tab <- x$table
  ci_all <- x$component_info
  if (is.null(ci_all) || !length(ci_all)) {
    message("no component information available for plotting")
    return(invisible(NULL))
  }

  dots <- list(...)
  xlim <- dots$xlim

  if (!is.null(component)) {
    ## ---- Detail view: one component ----
    ci <- ci_all[[component]]
    if (is.null(ci)) stop(sprintf("component '%s' not found", component), call. = FALSE)

    has_posterior <- !is.null(ci$mean)
    n_panels <- if (has_posterior) 2L else 1L

    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par), add = TRUE)

    if (n_panels == 2L) {
      par(mfrow = c(2, 1), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))
      .draw_posterior(ci, xlim = xlim, flag_bf = x$flag_bf,
                      rho2_floor = x$rho2_floor, tab = tab, blocks = x$blocks)
      .draw_strip(ci, tab, x$blocks, x$flag_bf, x$rho2_floor, xlim = xlim)
    } else {
      par(mar = c(5, 4, 3, 1))
      .draw_strip(ci, tab, x$blocks, x$flag_bf, x$rho2_floor, xlim = xlim)
    }
    model_str <- if (!is.na(ci$model)) paste0(ci$tag, " (", ci$model, ")") else ci$tag
    title(model_str, outer = n_panels == 2L)

    df <- .plot_return_df(ci, tab, x$blocks)
    return(invisible(df))
  }

  ## ---- Overview: one strip per component ----
  tags <- names(ci_all)
  if (!length(tags)) { message("no components to plot"); return(invisible(NULL)) }

  ## Order: flagged first
  has_flags <- vapply(tags, function(tg) {
    bidx <- ci_all[[tg]]$block_idx
    length(bidx) && any(!is.na(tab$cluster[bidx]))
  }, FALSE)
  tags <- c(tags[has_flags], tags[!has_flags])

  max_per_page <- 4L
  n_comp <- length(tags)
  n_pages <- ceiling(n_comp / max_per_page)

  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  if (n_pages > 1L) {
    old_ask <- devAskNewPage(TRUE)
    on.exit(devAskNewPage(old_ask), add = TRUE)
  }

  all_dfs <- vector("list", n_comp)
  for (pg in seq_len(n_pages)) {
    idx_start <- (pg - 1L) * max_per_page + 1L
    idx_end <- min(pg * max_per_page, n_comp)
    n_this <- idx_end - idx_start + 1L
    par(mfrow = c(n_this, 1), mar = c(4, 4, 1, 1), oma = c(0, 0, 0, 0))
    for (ii in idx_start:idx_end) {
      ci <- ci_all[[tags[ii]]]
      .draw_strip(ci, tab, x$blocks, x$flag_bf, x$rho2_floor,
                  show_legend = (ii == 1L))
      all_dfs[[ii]] <- .plot_return_df(ci, tab, x$blocks)
    }
  }

  invisible(do.call(rbind, all_dfs))
}
