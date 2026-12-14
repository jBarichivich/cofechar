
# =============================================================================
# dpl_kinship  --  how the series of a collection are related to each other
# =============================================================================

#' Kinship between series: copies, remeasurements and radii of one tree
#'
#' @description
#' Compares every pair of series in a collection and classifies how they are
#' related: the same measurement entered twice, a copy dated differently or
#' stored in another unit, part of one series pasted into another, the same
#' radius measured twice, or two radii that may come from one tree. None of
#' these can be seen by correlating each series with a master, which is all a
#' crossdating program does, yet each inflates replication and every
#' collection statistic built on it.
#'
#' A copy or remeasurement shares the kin of its original, so "possible same
#' tree" notes involving the second member of such a pair are not repeated:
#' resolve the copies first, then run again.
#'
#' @details
#' \strong{Copies} are found by matching runs of ring-to-ring ratios. Every
#' window of \code{window} consecutive rings is reduced to the ratios
#' \eqn{w_{t+1}/w_t}; two series that share a window share that stretch of
#' measurements at some offset and some scale, whatever their IDs and dates.
#' The offset and scale are then measured on the whole overlap:
#' \describe{
#'   \item{\code{identical}}{Same dates, same values over at least
#'     \code{coverage} of the longer series.}
#'   \item{\code{shifted copy}}{The same values dated \code{lag} years apart.}
#'   \item{\code{rescaled copy}}{The same values times a constant, usually a
#'     power of ten: one copy stored in 1/100 mm, the other in 1/1000 mm.}
#'   \item{\code{partial copy}}{A series wholly contained in a longer one, or
#'     a shared stretch: a segment saved on its own, a spliced or an extended
#'     series.}
#' }
#' Windows in which the widths barely vary are ignored, since a run of
#' near-constant rings can repeat by chance, and a pair must share at least
#' \code{2 * window} equal rings once aligned.
#'
#' \strong{Remeasurements and kin} are judged on log first differences,
#' \eqn{\log w_t - \log w_{t-1}}, which keep the year-to-year signal and drop
#' the age trend. For every pair the correlation is computed at lag 0 and at
#' shifts up to \code{lag_max} years.
#' \describe{
#'   \item{\code{remeasurement}}{r of at least \code{remeas_r} at lag 0
#'     \emph{and} widths that match ring by ring within \code{remeas_width}
#'     (median absolute log ratio), without being a copy: the same radius
#'     measured twice. \code{shifted remeasurement} when the best lag is not
#'     0: the same sample, dated differently. The width test matters in
#'     species with a strong common signal, where two radii of one tree
#'     correlate above 0.9 but differ in width through eccentricity; such
#'     pairs are reported as \code{possible same tree}, and as a warning when
#'     their tree IDs differ.}
#'   \item{\code{possible same tree}}{A correlation extreme within this
#'     collection: its z-score is at least \code{kin_z}. The score is the
#'     Fisher-transformed r minus its median over all pairs, divided by the
#'     square root of the real variation between pairs (from the MAD, less
#'     the typical sampling variance) plus this pair's own sampling variance,
#'     \eqn{1/(n-3)}. Short overlaps therefore need a higher r: in a large
#'     collection with a strong common signal, short series otherwise reach
#'     r = 0.9 with many trees by chance. A pair is a warning rather than a
#'     note when its tree IDs differ, r is at least \code{remeas_r} and the
#'     widths are within a factor of 2 ring by ring.}
#' }
#'
#' The kin threshold is relative on purpose. Two radii of one tree correlate
#' more closely than two trees do, but how much more depends on species and
#' site, and the two distributions overlap. In the Cerro Mirador
#' \emph{Fitzroya} collection (\code{CL-MIR}), same-tree pairs have a median r
#' of 0.49 on log differences and different-tree pairs 0.15, yet the best
#' between-tree pair reaches 0.55 and one same-tree pair is below zero. Treat
#' \code{possible same tree} as a lead to check against field notes, not a
#' verdict.
#'
#' \strong{IDs against statistics.} With \code{tree_fun}, which maps a series
#' ID to a tree ID, two further findings appear: radii of one tree that do not
#' look related (z below 0, i.e. less alike than the median pair of the
#' collection: a wrong ID, or a radius misdated), and kin under different
#' tree IDs (a mislabel, or a duplicate collected twice).
#'
#' @param rwl A dplR \code{rwl} data.frame.
#' @param tree_fun Function mapping series IDs to tree IDs, or \code{NULL}
#'   (default). E.g. \code{function(id) substr(id, 1, 6)}.
#' @param min_overlap Integer (default \code{30L}). Pairs sharing fewer years
#'   are not compared for remeasurement or kinship (copies are still found).
#' @param lag_max Integer (default \code{10L}). Largest shift tested for
#'   shifted remeasurements.
#' @param window Integer (default \code{8L}). Consecutive rings that must
#'   match for two series to be compared as copies.
#' @param coverage Numeric (default \code{0.9}). Share of the longer series
#'   that a copy must cover to be \code{identical} rather than \code{partial
#'   copy}.
#' @param remeas_width Numeric (default \code{0.06}). Largest median
#'   absolute log ratio of widths, ring by ring, for a remeasurement: about
#'   6\%. Measuring noise of 0.01-0.02 mm on Fitzroya rings gives 3-5\%; two
#'   radii of one tree in a high-signal collection differ by 7-30\%.
#' @param remeas_r Numeric (default \code{0.9}). Lag-0 correlation of log
#'   differences above which a pair is a remeasurement.
#' @param kin_z Numeric (default \code{3}). Robust z-score above which a pair
#'   is a possible same tree.
#' @param quiet Logical (default \code{FALSE}). Suppress the printed report.
#'
#' @return Invisibly, an object of class \code{"dpl_kinship"}: a list with
#' \describe{
#'   \item{\code{pairs}}{\code{data.frame}, one row per compared pair:
#'     \code{a}, \code{b}, \code{n} (shared years), \code{r_raw},
#'     \code{r_dlog} (lag 0), \code{z}, \code{best_lag}, \code{r_best},
#'     \code{same_tree} (from \code{tree_fun}, else \code{NA}),
#'     \code{width_diff} (median absolute log width ratio, for pairs
#'     correlating above \code{remeas_r}),
#'     \code{relation}, and for copies \code{lag}, \code{scale},
#'     \code{coverage}. \code{lag} is the number of years to add to the dates
#'     of \code{b} to line it up with \code{a}.}
#'   \item{\code{findings}}{The findings table (see \code{\link{dpl_qaqc}}).}
#'   \item{\code{settings}}{The arguments used.}
#' }
#'
#' @examples
#' \dontrun{
#' mir <- dpl_read_dec(system.file("extdata", "CL-MIR.rwl", package = "cofechar"))
#' tree <- function(id) sub("(T?[A-C])$", "", id)
#' k <- dpl_kinship(mir, tree_fun = tree)
#' subset(k$pairs, relation != "")
#'
#' # a copy of one core dated 3 years late, and one stored at 10x
#' x <- mir
#' x$COPY <- c(rep(NA, 3), head(mir$ACC015A, -3))
#' x$UNIT <- mir$ACC018A * 10
#' dpl_kinship(x)
#' }
#'
#' @seealso \code{\link{dpl_qaqc}}, \code{\link{dpl_check_values}},
#'   \code{\link{dpl_cormat}}
#' @export
dpl_kinship <- function(rwl,
                        tree_fun    = NULL,
                        min_overlap = 30L,
                        lag_max     = 10L,
                        window      = 8L,
                        coverage    = 0.9,
                        remeas_r    = 0.9,
                        remeas_width = 0.06,
                        kin_z       = 3,
                        quiet       = FALSE) {

  if (!.is_rwl(rwl)) stop("'rwl' must be a dplR rwl data.frame.")
  ids <- colnames(rwl); k <- length(ids)
  if (k < 2L) stop("At least two series are needed.")
  yrs <- as.integer(rownames(rwl))
  X   <- as.matrix(rwl); storage.mode(X) <- "double"
  X[!is.na(X) & X < 0] <- NA

  # ---- 1. copies: shared windows of ring-to-ring ratios ---------------------
  # A window is keyed by its ratios rounded to 7 significant digits; scaling a
  # whole series leaves ratios unchanged, so one index finds identical,
  # shifted, rescaled and partial copies at any offset. Windows with zeros
  # are skipped (ratio undefined), as are flat windows (fewer than half the
  # values distinct, or all ratios within 2% of 1), which repeat by chance.
  w <- as.integer(window)
  kparts <- list()
  for (j in seq_len(k)) {
    v <- X[, j]; ok <- !is.na(v) & v > 0
    if (sum(ok) < w) next
    r <- rle(ok); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
    for (s in which(r$values & r$lengths >= w)) {
      idx <- starts[s]:ends[s]; vv <- v[idx]
      rat <- signif(vv[-1L] / vv[-length(vv)], 7)
      W <- stats::embed(vv, w)[, w:1, drop = FALSE]            # one window per row
      R <- stats::embed(rat, w - 1L)[, (w - 1L):1, drop = FALSE]
      n_distinct <- apply(W, 1L, function(z) length(unique(z)))
      flat <- rowSums(abs(R - 1) < 0.02) == ncol(R)
      keep <- n_distinct >= w / 2 & !flat
      if (!any(keep)) next
      kparts[[length(kparts) + 1L]] <- data.frame(
        key = do.call(paste, c(as.data.frame(R[keep, , drop = FALSE]), sep = ",")),
        j = j, yr = yrs[idx[seq_len(nrow(W))[keep]]], stringsAsFactors = FALSE)
    }
  }
  copies <- data.frame(a = character(0), b = character(0), lag = integer(0),
                       scale = numeric(0), coverage = numeric(0), cover_long = numeric(0),
                       n_equal = integer(0), stringsAsFactors = FALSE)
  if (length(kparts)) {
    kd <- do.call(rbind, kparts)
    shared <- kd[kd$key %in% kd$key[duplicated(kd$key)], , drop = FALSE]
    cand <- list()
    for (g in split(shared, shared$key)) {
      if (length(unique(g$j)) < 2L) next
      for (u in seq_len(nrow(g) - 1L)) for (v2 in (u + 1L):nrow(g)) {
        if (g$j[u] == g$j[v2]) next
        a <- min(g$j[u], g$j[v2]); b <- max(g$j[u], g$j[v2])
        lag <- if (g$j[u] == a) g$yr[u] - g$yr[v2] else g$yr[v2] - g$yr[u]
        cand[[length(cand) + 1L]] <- c(a, b, lag)
      }
    }
    if (length(cand)) {
      cm <- unique(do.call(rbind, cand))
      for (q in seq_len(nrow(cm))) {
        a <- cm[q, 1L]; b <- cm[q, 2L]; lag <- cm[q, 3L]
        # line b up with a: b's year y + lag corresponds to a's year
        ib <- match(yrs - lag, yrs)
        va <- X[, a]; vb <- X[ib, b]
        ok <- !is.na(va) & !is.na(vb) & va > 0 & vb > 0
        if (sum(ok) < w) next
        sc <- stats::median(va[ok] / vb[ok])
        eq <- ok & abs(va - sc * vb) <= 1e-6 * pmax(abs(va), 1e-12)
        n_eq <- sum(eq)
        len <- c(sum(!is.na(X[, a])), sum(!is.na(X[, b])))
        copies[nrow(copies) + 1L, ] <- list(ids[a], ids[b], as.integer(lag), sc,
                                            n_eq / min(len), n_eq / max(len), as.integer(n_eq))
      }
      # one row per pair: the alignment that matches most rings
      copies <- copies[order(-copies$n_equal), , drop = FALSE]
      copies <- copies[!duplicated(paste(copies$a, copies$b)), , drop = FALSE]
      # a single matching window can occur by chance in narrow, coarsely
      # measured rings: ask for at least two windows' worth of equal rings
      copies <- copies[copies$n_equal >= 2L * w, , drop = FALSE]
    }
  }

  # ---- 2. correlations on log first differences at lags 0..lag_max -----------
  D <- rbind(NA, diff(log(X)))
  D[!is.finite(D)] <- NA
  cor_lag <- function(L) {
    n <- nrow(D)
    A <- D[(1L + L):n, , drop = FALSE]; B <- D[1L:(n - L), , drop = FALSE]
    list(r = suppressWarnings(stats::cor(A, B, use = "pairwise.complete.obs")),
         n = crossprod(!is.na(A), !is.na(B)))
  }
  L0 <- cor_lag(0L)
  lags <- seq_len(max(0L, as.integer(lag_max)))
  LL <- lapply(lags, cor_lag)

  ut <- which(upper.tri(L0$r), arr.ind = TRUE)
  ut <- ut[order(ut[, 1L], ut[, 2L]), , drop = FALSE]
  P <- data.frame(a = ids[ut[, 1L]], b = ids[ut[, 2L]],
                  n = L0$n[ut], r_dlog = L0$r[ut], stringsAsFactors = FALSE)
  okr <- !is.na(X)
  P$n <- crossprod(okr)[ut]
  P$r_raw <- suppressWarnings(stats::cor(X, use = "pairwise.complete.obs"))[ut]

  # best lag: r(a at t + L, b at t) is LL[[L]]$r[a, b]; the negative lag is
  # the transpose element. lag here = years to add to b's dates.
  P$best_lag <- 0L; P$r_best <- P$r_dlog
  for (i in seq_along(lags)) {
    L <- lags[i]
    for (sgn in c(1L, -1L)) {
      rr <- if (sgn > 0) LL[[i]]$r[ut] else t(LL[[i]]$r)[ut]
      nn <- if (sgn > 0) LL[[i]]$n[ut] else t(LL[[i]]$n)[ut]
      better <- !is.na(rr) & nn >= min_overlap & (is.na(P$r_best) | rr > P$r_best)
      # a at t+L matches b at t  ->  b's year t is a's year t+L  ->  lag = +L
      P$r_best[better] <- rr[better]; P$best_lag[better] <- sgn * L
    }
  }
  P$r_dlog[P$n < min_overlap] <- NA

  # Robust z of Fisher-transformed r, allowing for overlap length. The spread
  # of atanh(r) over all pairs has two parts: real variation between pairs
  # (tau^2) and sampling noise, 1/(n - 3) for n shared years. Each pair is
  # scored against tau^2 plus ITS OWN sampling variance, so a short overlap
  # needs a much higher r to stand out. Without this, in a large collection
  # with a strong common signal, short young series reach r = 0.9 with
  # dozens of trees by chance.
  zf  <- atanh(pmin(0.999999, pmax(-0.999999, P$r_dlog)))
  se2 <- 1 / pmax(1, P$n - 3)
  m   <- stats::median(zf, na.rm = TRUE)
  tot <- stats::mad(zf, na.rm = TRUE)^2
  tau2 <- max(tot - stats::median(se2[!is.na(zf)]), 0.05 * tot)
  P$z <- if (is.finite(tot) && tot > 0) (zf - m) / sqrt(tau2 + se2) else NA_real_

  P$same_tree <- if (is.null(tree_fun)) NA else {
    tr <- vapply(ids, function(i) as.character(tree_fun(i)), character(1))
    tr[P$a] == tr[P$b]
  }

  # ---- 3. classify ------------------------------------------------------------
  P$relation <- ""; P$lag <- NA_integer_; P$scale <- NA_real_; P$coverage <- NA_real_
  cover_long <- rep(NA_real_, nrow(P))
  key <- paste(P$a, P$b)
  if (nrow(copies)) {
    m2 <- match(paste(copies$a, copies$b), key)
    P$lag[m2] <- copies$lag; P$scale[m2] <- copies$scale; P$coverage[m2] <- copies$coverage
    cover_long[m2] <- copies$cover_long
    # identical = the shared stretch covers both series; a series wholly
    # contained in a longer one, or a shared stretch, is a partial copy
    rel <- ifelse(abs(log10(copies$scale)) > 1e-6, "rescaled copy",
           ifelse(copies$lag != 0L, "shifted copy",
           ifelse(copies$cover_long >= coverage, "identical", "partial copy")))
    P$relation[m2] <- rel
  }
  # A remeasurement of one radius matches ring by ring within measuring
  # error; two radii of one tree differ through eccentricity even when their
  # year-to-year changes correlate above remeas_r, as they do in species with
  # a strong common signal. Width difference = median |log(a / b)| over the
  # aligned rings, computed only for pairs that pass the correlation test.
  width_diff <- function(a, b, lag) {
    va <- X[, a]; vb <- X[match(yrs - lag, yrs), b]
    ok <- !is.na(va) & !is.na(vb) & va > 0 & vb > 0
    if (sum(ok) < 3L) NA_real_ else stats::median(abs(log(va[ok] / vb[ok])))
  }
  P$width_diff <- NA_real_
  free <- P$relation == ""
  c0 <- which(free & !is.na(P$r_dlog) & P$r_dlog >= remeas_r)
  cL <- which(free & P$best_lag != 0L & !is.na(P$r_best) & P$r_best >= remeas_r)
  cL <- setdiff(cL, c0)
  for (q in c0) P$width_diff[q] <- width_diff(P$a[q], P$b[q], 0L)
  for (q in cL) P$width_diff[q] <- width_diff(P$a[q], P$b[q], P$best_lag[q])
  rem0 <- seq_len(nrow(P)) %in% c0 & !is.na(P$width_diff) & P$width_diff <= remeas_width
  P$relation[rem0] <- "remeasurement"
  remL <- seq_len(nrow(P)) %in% cL & !is.na(P$width_diff) & P$width_diff <= remeas_width
  P$relation[remL] <- "shifted remeasurement"
  P$lag[remL] <- P$best_lag[remL]
  free <- P$relation == ""
  # kin: extreme within the collection, or above remeas_r at lag 0 with
  # widths too different for a remeasurement (two radii, or one tree twice)
  kin <- free & !is.na(P$z) & P$z >= kin_z
  P$relation[kin] <- "possible same tree"
  # a copy or remeasurement inherits the kin of its original; those pairs
  # would only repeat findings already made, so they are not reported
  copy_ids <- unique(unlist(lapply(which(P$relation %in% c("identical", "shifted copy",
                          "rescaled copy", "partial copy", "remeasurement",
                          "shifted remeasurement")), function(q) {
    # the member reported second (b) is taken as the copy
    P$b[q]
  })))
  inherited <- P$relation == "possible same tree" & (P$a %in% copy_ids | P$b %in% copy_ids)

  # ---- 4. findings -------------------------------------------------------------
  sp <- .qc_spans(rwl); rownames(sp) <- sp$series
  ov <- function(a, b) c(max(sp[a, "first"], sp[b, "first"]), min(sp[a, "last"], sp[b, "last"]))
  fl <- list()
  add <- function(...) fl[[length(fl) + 1L]] <<- .qc_findings(...)
  pct <- function(x) sprintf("%.0f%%", 100 * x)
  for (q in which(P$relation != "")) {
    a <- P$a[q]; b <- P$b[q]; rel <- P$relation[q]; y <- ov(a, b)
    if (rel == "identical")
      add("KIN_IDENTICAL", "error", a, b, y[1], y[2], P$coverage[q],
          sprintf("Same values on the same dates over %s of both series: one measurement entered twice. Keep one.",
                  pct(cover_long[q])))
    else if (rel == "shifted copy")
      add("KIN_SHIFTED_COPY", "error", a, b, NA, NA, P$lag[q],
          sprintf("%s holds the values of %s dated %+d years from it (%s of the shorter series). One copy is misdated; keep the one that crossdates.",
                  b, a, -P$lag[q], pct(P$coverage[q])))
    else if (rel == "rescaled copy") {
      p10 <- round(log10(P$scale[q])); f <- P$scale[q]
      why <- if (p10 != 0 && abs(log10(f) - p10) < 0.01)
        sprintf("%s = %s %s %s: a unit mix-up (1/100 vs 1/1000 mm)", a, b,
                if (p10 > 0) "x" else "/", format(10^abs(p10)))
        else sprintf("%s = %.4g x %s", a, f, b)
      add("KIN_RESCALED_COPY", "error", a, b, NA, NA, f,
          sprintf("Same measurements in another scale%s: %s.",
                  if (P$lag[q] != 0) sprintf(" and dated %+d years apart", -P$lag[q]) else "", why))
    }
    else if (rel == "partial copy") {
      inside <- P$coverage[q] >= coverage
      short <- if (sum(!is.na(rwl[[a]])) <= sum(!is.na(rwl[[b]]))) a else b
      long  <- if (short == a) b else a
      add("KIN_PARTIAL_COPY", "warning", a, b, NA, NA, P$coverage[q],
          if (inside) sprintf("All of %s is a stretch of %s, value for value: a segment saved as its own series, or %s extended from it.",
                              short, long, long)
          else sprintf("%s of %s is shared with %s value for value: a spliced or extended series.",
                       pct(P$coverage[q]), short, long))
    }
    else if (rel == "remeasurement")
      add("KIN_REMEASURED", "warning", a, b, y[1], y[2], P$r_dlog[q],
          sprintf("r = %.2f on year-to-year changes and widths within %.0f%% ring by ring: the same radius measured twice. Keep one, or average them.",
                  P$r_dlog[q], 100 * (exp(P$width_diff[q]) - 1)))
    else if (rel == "shifted remeasurement")
      add("KIN_REMEASURED_SHIFT", "error", a, b, NA, NA, P$r_best[q],
          sprintf("r = %.2f when %s is moved %+d years (r = %.2f as dated): the same sample measured twice and dated differently.",
                  P$r_best[q], b, P$best_lag[q], P$r_dlog[q]))
    else if (rel == "possible same tree") {
      st <- P$same_tree[q]
      if (isTRUE(st) || inherited[q]) next   # expected radii, or echo of a copy
      strong <- !is.na(P$width_diff[q])       # passed remeas_r, widths differ
      # a warning only when the widths are also of one tree (within 2x):
      # radii differ through eccentricity, not by several-fold
      warn <- strong && isFALSE(st) && P$width_diff[q] <= log(2)
      add("KIN_SAME_TREE", if (warn) "warning" else "note", a, b, y[1], y[2], P$z[q],
          sprintf("r = %.2f on year-to-year changes, z = %.1f within this collection%s: possibly the same tree%s.",
                  P$r_dlog[q], P$z[q],
                  if (strong) sprintf(", widths %.0f%% apart ring by ring (two radii, not one remeasured)",
                                      100 * (exp(P$width_diff[q]) - 1)) else "",
                  if (isFALSE(st)) " under different tree IDs (mislabel, or a tree sampled twice?)" else ""))
    }
  }
  if (!is.null(tree_fun)) {
    odd <- which(P$same_tree %in% TRUE & P$relation == "" & !is.na(P$z) & P$z < 0)
    for (q in odd) {
      y <- ov(P$a[q], P$b[q])
      add("KIN_RADII_DISAGREE", "warning", P$a[q], P$b[q], y[1], y[2], P$z[q],
          sprintf("Same tree ID, but r = %.2f on year-to-year changes over %d years, below the median pair of the collection (z = %.1f): a wrong ID, or one radius misdated.",
                  P$r_dlog[q], P$n[q], P$z[q]))
    }
  }
  findings <- .qc_sort(if (length(fl)) do.call(rbind, fl) else .qc_findings())

  P <- P[, c("a", "b", "n", "r_raw", "r_dlog", "z", "best_lag", "r_best", "same_tree",
             "width_diff", "relation", "lag", "scale", "coverage")]
  out <- structure(list(pairs = P, findings = findings,
                        settings = list(min_overlap = min_overlap, lag_max = lag_max,
                                        window = window, coverage = coverage,
                                        remeas_r = remeas_r, remeas_width = remeas_width,
                                        kin_z = kin_z,
                                        tree_fun = !is.null(tree_fun))),
                   class = "dpl_kinship")
  if (!quiet) print(out)
  invisible(out)
}

#' @export
print.dpl_kinship <- function(x, ...) {
  P <- x$pairs; f <- x$findings
  cat(sprintf("KINSHIP OF SERIES: %d series, %d pairs compared (>= %d common years)\n",
              length(unique(c(P$a, P$b))), sum(!is.na(P$r_dlog)), x$settings$min_overlap))
  cat(strrep("-", 80L), "\n", sep = "")
  tab <- table(factor(P$relation[P$relation != ""],
                      levels = c("identical", "shifted copy", "rescaled copy", "partial copy",
                                 "remeasurement", "shifted remeasurement", "possible same tree")))
  for (nm in names(tab)) if (tab[[nm]] > 0)
    cat(sprintf("  %-24s %4d pair%s\n", nm, tab[[nm]], if (tab[[nm]] == 1) "" else "s"))
  if (sum(tab) == 0) cat("  No related pairs.\n")
  r <- P$r_dlog[!is.na(P$r_dlog)]
  if (length(r))
    cat(sprintf("  Year-to-year r over all pairs: median %.2f, 95th percentile %.2f\n",
                stats::median(r), stats::quantile(r, 0.95)))
  cat(.kin_chance_line(P, x$settings$kin_z), "\n", sep = "")
  cat("\n")
  cat(.qc_format_findings(f), sep = "\n")
  invisible(x)
}

# How many pairs pass kin_z, against how many would by chance among this many
# pairs (one-sided normal tail): calibrates how far to trust the kin notes.
.kin_chance_line <- function(P, kin_z) {
  n <- sum(!is.na(P$z)); obs <- sum(P$z >= kin_z, na.rm = TRUE)
  sprintf("  Pairs with z >= %g: %d, against about %.0f expected by chance among %d pairs%s",
          kin_z, obs, n * stats::pnorm(kin_z, lower.tail = FALSE), n,
          if (obs > 3 * n * stats::pnorm(kin_z, lower.tail = FALSE) + 3)
            " (well above chance: real kin likely among them)"
          else " (close to chance: treat the notes with caution)")
}
