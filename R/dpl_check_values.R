
# =============================================================================
# dpl_check_values  --  measurement-level defects within each series
# =============================================================================

#' Check the measurements of each series for defects
#'
#' @description
#' Screens every series for defects that sit in the numbers themselves rather
#' than in the dating: negative widths, zero (missing) rings, runs of the
#' same value, single rings far out of line with their neighbours, gaps,
#' series in the wrong unit, and series too short to crossdate.
#'
#' @details
#' \describe{
#'   \item{\code{VAL_NEGATIVE}}{(error) A negative width.}
#'   \item{\code{VAL_ZERO}, \code{VAL_ZERO_RUN}}{(note, warning) A zero is a
#'     locally absent ring and is legitimate; a run of \code{zero_run} or
#'     more is worth a look.}
#'   \item{\code{VAL_REPEAT}}{A run of \code{run_min} or more identical
#'     non-zero values: a stuck measuring stage, or values typed in by hand.
#'     A warning, or a note when the value is within five steps of the
#'     measuring resolution, where narrow rings repeat naturally.}
#'   \item{\code{VAL_OUTLIER}, \code{VAL_EPISODE}, \code{VAL_END_RING}}{A ring
#'     at least \code{outlier_fold} times wider or narrower than the running
#'     median of its 11 neighbours, and extreme (robust z of at least
#'     \code{outlier_z}) once what the other series do that year is
#'     subtracted. Narrow or wide years shared by the stand cancel out; what
#'     remains is specific to one series. An isolated ring is
#'     \code{VAL_OUTLIER}: a warning when it is about 10 times off (a
#'     misplaced decimal) or more, or at least 5 times \emph{wider} than its
#'     neighbours (wide rings unique to one tree are rarely natural), and a
#'     note otherwise (narrow rings unique to one tree often are natural). Flagged rings within 3
#'     years of each other are one \code{VAL_EPISODE} (note): a growth change
#'     in one tree, or a dating problem. A flagged first or last ring is
#'     \code{VAL_END_RING} (note): often an incomplete outer ring. With fewer
#'     than three series in a year, rings are judged against their own
#'     series only.}
#'   \item{\code{VAL_GAP}}{(note) Missing values inside a series.}
#'   \item{\code{VAL_SCALE}}{(warning) A series whose median width is at
#'     least \code{scale_ratio} times above or below the median of the other
#'     series. Series of one collection rarely differ by more than a factor of
#'     2 or 3, so this is usually a unit error; when the ratio is within a
#'     factor of about 2 of a power of ten, the message names it.}
#'   \item{\code{VAL_SHORT}}{(note) Fewer than \code{min_length} rings.}
#' }
#'
#' @param rwl A dplR \code{rwl} data.frame.
#' @param zero_run Integer (default \code{3L}).
#' @param run_min Integer (default \code{6L}).
#' @param outlier_z Numeric (default \code{6}).
#' @param outlier_fold Numeric (default \code{4}). A ring must also be this
#'   many times wider or narrower than its neighbours to be flagged.
#' @param scale_ratio Numeric (default \code{5}).
#' @param min_length Integer (default \code{10L}).
#'
#' @return The findings table (see \code{\link{dpl_qaqc}}).
#'
#' @examples
#' \dontrun{
#' mir <- dpl_read_dec(system.file("extdata", "CL-MIR.rwl", package = "cofechar"))
#' dpl_check_values(mir)
#' }
#'
#' @seealso \code{\link{dpl_qaqc}}, \code{\link{dpl_kinship}}
#' @export
dpl_check_values <- function(rwl,
                             zero_run    = 3L,
                             run_min     = 6L,
                             outlier_z   = 6,
                             outlier_fold = 4,
                             scale_ratio = 5,
                             min_length  = 10L) {

  if (!.is_rwl(rwl)) stop("'rwl' must be a dplR rwl data.frame.")
  yrs <- as.integer(rownames(rwl))
  ids <- colnames(rwl)
  units <- attr(rwl, "units")
  fl <- list()
  add <- function(...) fl[[length(fl) + 1L]] <<- .qc_findings(...)
  runs <- function(x) {                       # runs of TRUE: start/end indices
    r <- rle(x); e <- cumsum(r$lengths); s <- e - r$lengths + 1L
    data.frame(s = s[r$values], e = e[r$values], len = r$lengths[r$values])
  }

  med <- vapply(rwl, function(v) { v <- v[!is.na(v) & v > 0]; if (length(v)) stats::median(v) else NA_real_ },
                numeric(1))

  # Deviation of each log width from the running median of its 11 neighbours,
  # then minus the median deviation of the other series in that year. A
  # narrow year shared by the stand cancels out; a typo, unique to one series,
  # does not. With fewer than 3 series in a year there is nothing to compare
  # against and the raw deviation is used.
  DEV <- matrix(NA_real_, nrow(rwl), ncol(rwl))
  for (j in seq_along(ids)) {
    v <- rwl[[j]]
    pos <- runs(!is.na(v) & v > 0)
    for (q in seq_len(nrow(pos))) {
      if (pos$len[q] < 15L) next
      idx <- pos$s[q]:pos$e[q]; lw <- log(v[idx])
      DEV[idx, j] <- lw - stats::runmed(lw, 11L, endrule = "median")
    }
  }
  cover <- rowSums(!is.na(DEV))
  ysig  <- apply(DEV, 1L, function(d) if (sum(!is.na(d)) >= 3L) stats::median(d, na.rm = TRUE) else 0)
  RES   <- DEV - ysig

  for (j in seq_along(ids)) {
    id <- ids[j]; v <- rwl[[j]]
    present <- which(!is.na(v))
    if (!length(present)) next
    span <- present[1L]:present[length(present)]
    vs <- v[span]; ys <- yrs[span]

    # resolution: from the reader when known, else 0.01 mm if every value is
    # a whole number of hundredths
    res <- if (!is.null(units) && !is.na(units[id]))
             c("0.001mm" = 0.001, "0.01mm" = 0.01, "mm" = NA)[[units[id]]] else NA
    if (is.na(res)) {
      vv <- vs[!is.na(vs)]
      res <- if (all(abs(vv * 100 - round(vv * 100)) < 1e-6)) 0.01 else 0.001
    }

    # negative
    for (q in which(!is.na(vs) & vs < 0))
      add("VAL_NEGATIVE", "error", id, NA, ys[q], ys[q], vs[q],
          sprintf("Negative width %g.", vs[q]))

    # zeros
    z <- runs(!is.na(vs) & vs == 0)
    for (q in seq_len(nrow(z))) {
      long <- z$len[q] >= zero_run
      add(if (long) "VAL_ZERO_RUN" else "VAL_ZERO", if (long) "warning" else "note",
          id, NA, ys[z$s[q]], ys[z$e[q]], z$len[q],
          if (long) sprintf("%d consecutive zero rings: check the series is dated and measured correctly here.", z$len[q])
          else sprintf("%s: locally absent ring%s.", if (z$len[q] == 1L) "Zero width" else sprintf("%d zero widths", z$len[q]),
                       if (z$len[q] == 1L) "" else "s"))
    }

    # repeated values
    same <- c(FALSE, !is.na(vs[-1L]) & !is.na(vs[-length(vs)]) & vs[-1L] == vs[-length(vs)] & vs[-1L] > 0)
    # a run of k equal values is k-1 TRUEs preceded by the run's first value
    rr <- runs(same)
    for (q in seq_len(nrow(rr))) {
      k <- rr$len[q] + 1L
      if (k < run_min) next
      s0 <- rr$s[q] - 1L; val <- vs[s0]
      fine <- val <= 5 * res + 1e-12
      add("VAL_REPEAT", if (fine) "note" else "warning", id, NA, ys[s0], ys[rr$e[q]], val,
          sprintf("%d consecutive rings of %g mm%s.", k, val,
                  if (fine) " (near the measuring resolution, may be genuine)"
                  else ": a stuck measuring stage, or values typed in by hand?"))
    }

    # outliers: departures from the neighbours that the stand does not share.
    # A ring counts when it is both several-fold off its neighbours and
    # extreme for this series once the stand's signal is removed. Flagged
    # rings within 3 years of each other form one episode.
    dj <- DEV[span, j]; rj <- RES[span, j]
    sc <- stats::mad(rj, na.rm = TRUE)
    if (is.finite(sc) && sc > 0) {
      zz  <- rj / sc
      hit <- which(!is.na(zz) & abs(zz) >= outlier_z & abs(dj) >= log(outlier_fold))
      if (length(hit)) {
        # episodes group rings within 3 years that depart in the SAME
        # direction: a ring far too wide next to a run of narrow ones is two
        # separate things (often a typo beside a real suppression)
        sgn <- sign(dj[hit])
        grp <- cumsum(c(1L, diff(hit) > 3L | diff(sgn) != 0))
        for (g in unique(grp)) {
          h <- hit[grp == g]
          if (length(h) > 1L) {
            add("VAL_EPISODE", "note", id, NA, ys[h[1L]], ys[h[length(h)]], length(h),
                sprintf("%d rings %s %s times their neighbours, not shared by the other series: a growth change specific to this tree (injury, release), or a dating problem.",
                        length(h), if (all(dj[h] < 0)) "below" else if (all(dj[h] > 0)) "above" else "off",
                        { fr <- round(range(exp(abs(dj[h])))); if (fr[1] == fr[2]) fr[1] else paste(fr, collapse = "-") }))
            next
          }
          fold <- exp(abs(dj[h])); dir <- if (dj[h] > 0) "above" else "below"
          at_end <- h == 1L || h == length(vs) || is.na(vs[h - 1L]) || is.na(vs[h + 1L])
          # A ring several times WIDER than its neighbours and not shared by
          # the stand is almost never natural; several times narrower often
          # is (suppression). Wide rings warn from 5 times and get a broader
          # decimal window (7-14x, since the true value need not equal its
          # neighbours); narrow rings warn only near 10 times or beyond.
          wide  <- dj[h] > 0
          dec10 <- abs(log10(fold) - 1) < if (wide) 0.15 else 0.04
          if (at_end)
            add("VAL_END_RING", "note", id, NA, ys[h], ys[h], vs[h],
                sprintf("%s ring %g mm is %.1f times %s its neighbours: %s",
                        if (h == length(vs) || is.na(vs[h + 1L])) "Last" else "First", vs[h], fold, dir,
                        if (h == length(vs) || is.na(vs[h + 1L])) "an incomplete outer ring?" else "a partial ring at the pith end?"))
          else
            add("VAL_OUTLIER", if (dec10 || fold >= 10 || (wide && fold >= 5)) "warning" else "note",
                id, NA, ys[h], ys[h], vs[h],
                sprintf("%g mm is %.1f times %s its neighbours, unlike the other series that year (z = %.1f)%s",
                        vs[h], fold, dir, zz[h],
                        if (dec10) ": a misplaced decimal?" else if (fold >= 10) ": a typing error?" else "."))
        }
      }
    }

    # gaps
    g <- runs(is.na(vs))
    for (q in seq_len(nrow(g)))
      add("VAL_GAP", "note", id, NA, ys[g$s[q]], ys[g$e[q]], g$len[q],
          sprintf("%d missing value%s inside the series.", g$len[q], if (g$len[q] == 1L) "" else "s"))

    # scale against the rest of the collection
    others <- med[-j]; others <- others[!is.na(others)]
    if (length(others) >= 2L && !is.na(med[j])) {
      # Series of one collection differ naturally by up to a factor of 2 or 3
      # in median width (0.6-1.9 times in CL-MIR), so a unit error shows as
      # roughly, not exactly, a power of ten: name it when the ratio is
      # within a factor of about 2.2 of 10^k.
      cm <- stats::median(others)
      lr <- log10(med[j] / cm)
      if (abs(lr) >= log10(scale_ratio)) {
        k10 <- round(lr)
        unit_like <- k10 != 0L && abs(lr - k10) < 0.35
        add("VAL_SCALE", "warning", id, NA, NA, NA, 10^lr,
            sprintf("Median width %.3g mm is %.1f times %s the collection's (%.3g mm)%s.",
                    med[j], 10^abs(lr), if (lr > 0) "above" else "below", cm,
                    if (unit_like) sprintf(": probably in another unit (about %s)",
                                           if (k10 > 0) sprintf("x%g", 10^k10) else sprintf("/%g", 10^-k10))
                    else ": check the unit"))
      }
    }

    # length
    n <- sum(!is.na(vs))
    if (n < min_length)
      add("VAL_SHORT", "note", id, NA, ys[1L], ys[length(ys)], n,
          sprintf("Only %d rings: too short to crossdate on its own (see dpl_short()).", n))
  }

  .qc_sort(if (length(fl)) do.call(rbind, fl) else .qc_findings())
}
