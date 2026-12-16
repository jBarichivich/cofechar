
# =============================================================================
# dpl_band_candidates  --  intra-annual bands measured as rings
# =============================================================================

#' Find intra-annual bands that may have been measured as rings
#'
#' @description
#' Screens ring-width series for pairs of consecutive "rings" that look like
#' one ring split in two by an intra-annual density band (a false ring). It
#' works on a single sample while it is being measured, with no master
#' chronology, and becomes much more reliable when already-dated series are
#' available to compare with. The output is a short list of places to look
#' at again under the microscope, each with a verdict in plain words.
#'
#' @section How the detector works:
#' A band measured as a ring turns one ring of width \eqn{W} into two
#' consecutive "rings" of widths \eqn{aW} and \eqn{(1-a)W}. Three pieces of
#' evidence are weighed, in this order.
#'
#' \strong{1. The split (one series).} Each adjacent pair is compared with
#' the level of the surrounding rings: the median log width of the five
#' rings on each side, leaving the pair out. A split leaves \emph{both}
#' members of the pair narrower than their surroundings while their
#' \emph{sum} fits the surroundings. The split score
#' \deqn{S = (d_1^2 + d_2^2 - d_{sum}^2) / \sigma^2}
#' measures how much better one ring explains the pair than two, where
#' \eqn{d_1}, \eqn{d_2} and \eqn{d_{sum}} are the log widths of the two
#' rings and of their sum minus the local level, and \eqn{\sigma} is the
#' series' robust year-to-year spread. S is 0 unless both rings are narrow.
#' A pair is a candidate when \eqn{S \ge} \code{split_min} (default 6).
#'
#' \strong{2. Persistence (one series).} The split score alone cannot tell a
#' split ring from two genuinely narrow years, such as a two-year drought.
#' Tree memory can. After a real dry year the tree carries the stress
#' forward, and the following rings stay low as the series' own
#' autocorrelation predicts; after a split ring there was no bad year, and
#' the following rings behave as if the year had been normal. An AR(2)
#' model is fitted to the high-frequency part of the series (log width
#' minus a 21-ring running median), and the next two rings after the pair
#' are predicted twice: once following the pair as two rings, once
#' following it merged into one. The persistence score P is the reduction
#' in squared prediction error, in units of the model's innovation
#' variance, when the pair is merged. \eqn{P > 1} (default) or
#' \eqn{P > 0.5} (\code{sensitivity = "high"}) favours one ring.
#'
#' \strong{3. Other series, when available.} Two further checks use dated
#' series: the other series of \code{x}, and \code{reference}.
#' \itemize{
#'   \item \emph{Shared:} a candidate flagged by the split score in at least
#'     30\% of the other series within one year is a narrow year of the
#'     stand, not a band specific to one tree: verdict \code{dry year?}.
#'     This needs only provisional dates counted from the bark, not
#'     crossdating.
#'   \item \emph{Master:} the pair is merged, the rings inside it are
#'     re-dated one year later, and the correlation of year-to-year changes
#'     (log first differences) with the mean of the other series is
#'     recomputed. A gain of at least 0.02 gives \code{likely band}; a loss
#'     of at least 0.02 gives \code{real rings}. Merges are tested one at a
#'     time: the best is applied, and the others are re-tested on the
#'     corrected series. This matters because merging any narrow pair just
#'     outside a band also fixes the offset of the rings inside it; testing
#'     in sequence keeps the merge that fits best, while a second band
#'     elsewhere still shows a gain of its own.
#' }
#'
#' @section Verdicts and what to do:
#' \describe{
#'   \item{\code{likely band}}{Merging improves agreement with dated series.
#'     Look at the wood: if the boundary is a band, merge the two rings with
#'     \code{\link{dpl_edt}} and re-run \code{\link{dpl_cof}}.}
#'   \item{\code{check}}{Split and persistence both point to one ring, and no
#'     dated series contradicts it. Look at the wood.}
#'   \item{\code{weak}}{As \code{check}, but found only at
#'     \code{sensitivity = "high"}. Look if time allows.}
#'   \item{\code{dry year?}}{The same pattern occurs in many other series
#'     within a year: probably a real narrow year of the stand. Hidden from
#'     the screen by default.}
#'   \item{\code{real rings}}{Merging makes agreement with dated series
#'     worse. Hidden from the screen by default.}
#' }
#' A true boundary ends abruptly, in flattened thick-walled latewood cells
#' followed by wide earlywood; a band has gradual transitions on both sides.
#' The detector only tells the technician where to look.
#'
#' @section Limits:
#' \itemize{
#'   \item Missing rings leave no trace in the widths and cannot be found
#'     here; use \code{\link{dpl_cof}} once a master exists.
#'   \item Without dated series, the detector cannot separate a band from
#'     two narrow years with a quick recovery. In ponderosa pine from
#'     Montana (10 series, about 1000 rings), bands planted by splitting real
#'     rings were found about 20\% of the time at the default setting, with
#'     about 1.4 false alarms per 100 rings; at the high setting about a
#'     third were found, with about 2.6 false alarms per 100 rings. Expect
#'     one or two places to check per 100-ring sample.
#'   \item Bands much wider than the surrounding rings (a split of a very
#'     wide ring) are rarely flagged: the pieces are not narrow.
#'   \item Pairs involving a zero (a ring entered as missing) are skipped.
#'   \item Persistence needs at least 30 rings; shorter samples are scored on
#'     the split alone and say so.
#' }
#'
#' @param x Ring widths in mm: a dplR \code{rwl} data.frame, or a numeric
#'   vector for one sample. A vector may be named by year; otherwise give
#'   \code{last_year}, or rings are numbered from 1.
#' @param series For an \code{rwl}: series to screen (IDs or positions).
#'   Default all. The other series of \code{x} are always used for
#'   comparison.
#' @param reference An \code{rwl} of already-dated series to compare with,
#'   typically when \code{x} is a new sample. Optional.
#' @param last_year For a vector without year names: the year of the outer
#'   ring, e.g. the sampling year for a sample with bark.
#' @param sensitivity \code{"default"} or \code{"high"}. High also reports
#'   weaker candidates (\code{weak}); expect about twice as many false alarms.
#' @param split_min Numeric (default \code{6}). Minimum split score S.
#' @param id Name for a vector sample (default \code{"sample"}).
#' @param output_file Character or \code{NULL}. Write the full table of
#'   candidates, with every score, to this CSV file.
#' @param quiet Logical (default \code{FALSE}). Do not print.
#'
#' @return Invisibly, an object of class \code{"dpl_bands"}: a list with
#' \describe{
#'   \item{\code{candidates}}{\code{data.frame}, one row per flagged pair,
#'     sorted by priority: \code{series}, \code{year1}, \code{year2},
#'     \code{width1}, \code{width2}, \code{neighbours} (median width of the
#'     10 surrounding rings), \code{split} (S), \code{persistence} (P),
#'     \code{shared} (share of other series flagged within a year),
#'     \code{r} (correlation with the other series as measured),
#'     \code{r_change} (change if the pair is merged), \code{verdict} and
#'     \code{evidence}.}
#'   \item{\code{settings}}{Thresholds, number of series screened and
#'     compared with.}
#' }
#' \code{print(x, all = TRUE)} also shows the hidden verdicts. Where a
#' run of narrow rings gives overlapping pairs, only the best is kept.
#'
#' The comparison with other series assumes the sample is dated, or at least
#' counted correctly from a known outer year. A sample that agrees with the
#' other series far less than they agree among themselves (r of year-to-year
#' changes below 0.2 and below half their median) is named in a warning:
#' check \code{last_year} and the dating first, since a whole-series offset
#' makes every comparison verdict meaningless. A band only shifts part of
#' the sample and does not trigger it.
#'
#' @examples
#' mir <- dpl_read_dec(system.file("extdata", "CL-MIR.rwl", package = "cofechar"))
#'
#' # 1. A whole collection: every series is compared with the others
#' b <- dpl_band_candidates(mir)
#'
#' # 2. One sample at the bench, as a vector of widths in mm (here a core of
#' #    CL-MIR with ring 1950 split into two bands), counted back from its
#' #    outer ring, 2000. No other series: split and persistence only.
#' w <- mir$ACC014A[!is.na(mir$ACC014A)]
#' yrs <- as.integer(rownames(mir))[!is.na(mir$ACC014A)]
#' i <- which(yrs == 1950)
#' w_band <- c(w[seq_len(i - 1)], 0.45 * w[i], 0.55 * w[i], w[-seq_len(i)])
#' dpl_band_candidates(w_band, last_year = 2000, id = "new core")
#'
#' # 3. The same sample checked against the dated cores of the site
#' dpl_band_candidates(w_band, last_year = 2000, id = "new core",
#'                     reference = mir[, colnames(mir) != "ACC014A"])
#'
#' # 4. More candidates, and the full table saved for the record
#' \dontrun{
#' b <- dpl_band_candidates(mir, sensitivity = "high",
#'                          output_file = "MIR_bands.csv")
#' print(b, all = TRUE)        # include "dry year?" and "real rings"
#' b$candidates                # every score
#' }
#'
#' @seealso \code{\link{dpl_edt}} to merge two rings, \code{\link{dpl_cof}},
#'   \code{\link{dpl_qaqc}}
#' @export
dpl_band_candidates <- function(x,
                                series      = NULL,
                                reference   = NULL,
                                last_year   = NULL,
                                sensitivity = c("default", "high"),
                                split_min   = 6,
                                id          = "sample",
                                output_file = NULL,
                                quiet       = FALSE) {

  sensitivity <- match.arg(sensitivity)
  p_min <- if (sensitivity == "default") 1 else 0.5

  # ---- inputs -> list of named numeric vectors (years as names) -----------
  as_list <- function(r) {
    if (is.null(r)) return(list())
    if (!.is_rwl(r)) stop("'reference' and 'x' (when a data.frame) must be dplR rwl data.frames.")
    y <- as.integer(rownames(r))
    lapply(stats::setNames(colnames(r), colnames(r)), function(i) {
      v <- r[[i]]; k <- !is.na(v); stats::setNames(as.numeric(v[k]), y[k]) })
  }
  if (is.data.frame(x)) {
    all_x  <- as_list(x)
    screen <- .resolve_series(series, names(all_x))
    if (!length(screen)) stop("No series selected.")
  } else {
    v <- as.numeric(x); v <- v[!is.na(v)]
    if (length(v) < 15L) stop("At least 15 rings are needed.")
    yrs <- if (!is.null(names(x)) && all(!is.na(suppressWarnings(as.integer(names(x)[!is.na(x)])))))
             as.integer(names(x)[!is.na(x)])
           else if (!is.null(last_year)) seq(as.integer(last_year) - length(v) + 1L, as.integer(last_year))
           else seq_along(v)
    all_x <- stats::setNames(list(stats::setNames(v, yrs)), id)
    screen <- id
  }
  ref <- as_list(reference)
  ref <- ref[setdiff(names(ref), names(all_x))]
  pool <- c(all_x, ref)                     # everything available for comparison

  # ---- per-series scores --------------------------------------------------
  scores <- lapply(pool, .band_scores)

  # Master of the other series: mean of standardised log differences,
  # needing at least 3 series in a year. The matrix is built once; each
  # series' master is the column sums minus its own column.
  yy_all <- sort(unique(unlist(lapply(pool, function(z) as.integer(names(z))))))
  Dm <- vapply(pool, function(z) {
    d <- c(NA, diff(log(z + 0.01))); sdv <- stats::sd(d, na.rm = TRUE)
    out <- rep(NA_real_, length(yy_all)); out[match(as.integer(names(z)), yy_all)] <- d / sdv; out
  }, numeric(length(yy_all)))
  if (is.null(dim(Dm))) Dm <- matrix(Dm, ncol = length(pool), dimnames = list(NULL, names(pool)))
  D_sum <- rowSums(Dm, na.rm = TRUE); D_n <- rowSums(!is.na(Dm))
  master_excl <- function(sid) {
    if (length(pool) < 4L) return(NULL)
    own <- Dm[, sid]; has <- !is.na(own)
    sm <- D_sum - ifelse(has, own, 0); nn <- D_n - has
    m <- sm / nn; m[nn < 3L] <- NA
    stats::setNames(m, yy_all)
  }
  r_with <- function(s, m) {
    d <- diff(log(s + 0.01)); mm <- m[names(s)[-1L]]
    ok <- !is.na(d) & !is.na(mm)
    if (sum(ok) < 20L) NA_real_ else stats::cor(d[ok], mm[ok])
  }
  # merge rings i and i+1 into one ring dated as ring i+1; rings inside move
  # one year later (they were labelled a year too old)
  merge_pair <- function(s, i) {
    y <- as.integer(names(s)); v <- unname(s)
    v2 <- c(v[seq_len(i - 1L)], v[i] + v[i + 1L], v[-seq_len(i + 1L)])
    y2 <- c(y[seq_len(i - 1L)] + 1L, y[-seq_len(i)])
    stats::setNames(v2, y2)
  }
  # flagged years per series, on the common year axis, for the "shared" test
  FL <- vapply(names(pool), function(q) {
    sc <- scores[[q]]; out <- rep(NA, length(yy_all))
    out[match(sc$year, yy_all)] <- !is.na(sc$split) & sc$split >= split_min
    out[match(sc$year[is.na(sc$split)], yy_all)] <- NA
    out
  }, logical(length(yy_all)))
  if (is.null(dim(FL))) FL <- matrix(FL, ncol = length(pool), dimnames = list(NULL, names(pool)))
  shared_frac <- function(sid, yr) {
    k <- which(abs(yy_all - yr) <= 1L)
    o <- setdiff(colnames(FL), sid)
    W <- FL[k, o, drop = FALSE]
    cov <- colSums(!is.na(W)) > 0
    if (!any(cov)) return(NA_real_)
    mean(colSums(W, na.rm = TRUE)[cov] > 0)
  }

  rows <- list(); n_rings <- 0L; short <- character(0); r_all <- c()
  for (sid in screen) {
    sc <- scores[[sid]]; s <- pool[[sid]]; n_rings <- n_rings + length(s)
    if (all(is.na(sc$persist))) short <- c(short, sid)
    if (length(pool) >= 4L) { mm <- master_excl(sid); if (!is.null(mm)) r_all[sid] <- r_with(s, mm) }
    hit <- which(!is.na(sc$split) & sc$split >= split_min &
                 (is.na(sc$persist) | sc$persist > 0.5))
    if (!length(hit)) next
    m  <- master_excl(sid)
    r0 <- if (is.null(m)) NA_real_ else r_with(s, m)
    # Merge check, one merge at a time: apply the best merge, then re-test
    # the others on the corrected series. Any merge just outside a band also
    # fixes the offset of the rings inside it; testing sequentially keeps
    # only the merge that fits best, while a second band elsewhere still
    # shows a gain of its own.
    rc <- stats::setNames(rep(NA_real_, length(hit)), hit)
    if (!is.na(r0)) {
      s_cur <- s; r_cur <- r0; done <- integer(0); pos <- stats::setNames(hit, hit)
      repeat {
        left <- setdiff(hit, done)
        left <- left[!left %in% c(done - 1L, done + 1L)]     # overlaps an accepted merge
        if (!length(left)) break
        g <- vapply(left, function(i) r_with(merge_pair(s_cur, pos[[as.character(i)]]), m) - r_cur, numeric(1))
        rc[as.character(left)] <- g
        if (all(is.na(g)) || max(g, na.rm = TRUE) < 0.02) break
        best <- left[which.max(g)]
        s_cur <- merge_pair(s_cur, pos[[as.character(best)]]); r_cur <- r_cur + max(g, na.rm = TRUE)
        done <- c(done, best)
        pos[as.character(hit[hit > best + 1L])] <- pos[as.character(hit[hit > best + 1L])] - 1L
      }
    }
    for (i in hit) {
      n <- length(s); nb <- c(max(1L, i - 5L):(i - 1L), (i + 2L):min(n, i + 6L))
      rows[[length(rows) + 1L]] <- data.frame(
        series = sid, year1 = sc$year[i], year2 = sc$year[i + 1L],
        width1 = unname(s[i]), width2 = unname(s[i + 1L]),
        neighbours = stats::median(s[nb]), split = sc$split[i], persistence = sc$persist[i],
        shared = shared_frac(sid, sc$year[i]), r = r0, r_change = unname(rc[as.character(i)]),
        stringsAsFactors = FALSE)
    }
  }

  # How well do the series agree among themselves? Each comparison series
  # against the others (up to 40 of them, for speed). A sample far below
  # that is probably misdated as a whole (a wrong outer year, say).
  r_typ <- NA_real_
  if (length(pool) >= 4L) {
    others <- utils::head(setdiff(names(pool), screen), 40L)
    if (length(others) < 3L) others <- utils::head(names(pool), 40L)
    rr <- vapply(others, function(q) { mm <- master_excl(q); if (is.null(mm)) NA_real_ else r_with(pool[[q]], mm) }, numeric(1))
    r_typ <- stats::median(c(rr, r_all), na.rm = TRUE)
  }
  cand <- if (length(rows)) do.call(rbind, rows) else
    data.frame(series = character(0), year1 = integer(0), year2 = integer(0), width1 = numeric(0),
               width2 = numeric(0), neighbours = numeric(0), split = numeric(0),
               persistence = numeric(0), shared = numeric(0), r = numeric(0),
               r_change = numeric(0), stringsAsFactors = FALSE)

  # ---- verdicts: one ladder, first match wins -------------------------------
  #  dated series favour merging   -> likely band
  #  dated series oppose merging   -> real rings
  #  shared with other series      -> dry year?
  #  memory favours one ring (P>1) -> check   (or too short to test)
  #  memory weakly favours (P>0.5) -> weak    (shown at sensitivity "high")
  verdict_of <- function(rc, sh, P) {
    if (!is.na(rc) && rc >=  0.02) return(c("likely band", sprintf("merging improves fit with dated series (r %+.2f)", rc)))
    if (!is.na(rc) && rc <= -0.02) return(c("real rings",  sprintf("merging worsens fit with dated series (r %+.2f)", rc)))
    if (!is.na(sh) && sh >= 0.3)   return(c("dry year?",   sprintf("same pattern in %.0f%% of other series", 100 * sh)))
    if (is.na(P))                  return(c("check",       "both narrow, sum fits (too short for memory test)"))
    if (P > 1)                     return(c("check",       "both narrow, sum fits; memory says one ring"))
    if (P > 0.5)                   return(c("weak",        "both narrow, sum fits; memory weakly says one"))
    c("", "")
  }
  vv <- if (nrow(cand)) t(mapply(verdict_of, cand$r_change, cand$shared, cand$persistence))
        else matrix(character(0), 0, 2)
  cand$verdict <- vv[, 1]; cand$evidence <- vv[, 2]
  keep <- cand$verdict != "" & !(sensitivity == "default" & cand$verdict == "weak")
  cand <- cand[keep, , drop = FALSE]
  # Overlapping pairs (i, i+1) and (i+1, i+2) describe one narrow stretch:
  # keep the better one, by verdict priority and then split score.
  pr <- c("likely band" = 1, "check" = 2, "weak" = 3, "dry year?" = 4, "real rings" = 5)
  if (nrow(cand) > 1L) {
    o <- order(cand$series, pr[cand$verdict], -cand$split)
    cand <- cand[o, , drop = FALSE]; drop <- logical(nrow(cand))
    for (q in seq_len(nrow(cand))) {
      if (drop[q]) next
      clash <- which(cand$series == cand$series[q] & abs(cand$year1 - cand$year1[q]) == 1L & !drop)
      drop[clash[clash > q]] <- TRUE
    }
    cand <- cand[!drop, , drop = FALSE]
  }
  cand <- cand[order(pr[cand$verdict], -cand$split), , drop = FALSE]
  rownames(cand) <- NULL

  out <- structure(list(candidates = cand,
                        settings = list(sensitivity = sensitivity, split_min = split_min,
                                        persistence_min = p_min, n_series = length(screen),
                                        n_rings = n_rings, n_compare = length(pool) - 1L,
                                        too_short = short, r_dated = r_all, r_typical = r_typ)),
                   class = "dpl_bands")
  if (!is.null(output_file)) utils::write.csv(cand, output_file, row.names = FALSE)
  if (!quiet) print(out)
  invisible(out)
}

# Split score S and persistence score P for every ring i (pair i, i+1) of a
# series s (named numeric vector, widths in mm). Pairs with a zero are 0.
.band_scores <- function(s, c0 = 0.01, k = 5L) {
  v <- unname(s); n <- length(v); yr <- as.integer(names(s))
  S <- rep(NA_real_, n); P <- rep(NA_real_, n)
  if (n >= 15L) {
    x <- log(v + c0)
    sig <- stats::mad(x - stats::runmed(x, 11L, endrule = "median"))
    if (is.finite(sig) && sig > 0)
      for (t in (k + 1L):(n - k - 1L)) {
        if (v[t] == 0 || v[t + 1L] == 0) { S[t] <- 0; next }
        E <- stats::median(c(x[(t - k):(t - 1L)], x[(t + 2L):min(n, t + k + 1L)]))
        a <- x[t] - E; b <- x[t + 1L] - E; m <- log(v[t] + v[t + 1L] + c0) - E
        S[t] <- if (a < 0 && b < 0) (a^2 + b^2 - m^2) / sig^2 else 0
      }
  }
  if (n >= 30L) {
    x <- log(v + c0); tr <- stats::runmed(x, 21L, endrule = "median"); r <- x - tr
    fit <- tryCatch(stats::ar.yw(r, order.max = 2L, aic = FALSE), error = function(e) NULL)
    if (!is.null(fit) && length(fit$ar) == 2L && fit$var.pred > 0) {
      phi <- fit$ar; s2 <- fit$var.pred
      # AR(2) one-step predictions need only the last two values of each
      # history: (r[t], r[t+1]) as two rings, (r[t-1], merged) as one ring
      for (t in 3L:(n - 3L)) {
        rX <- log(v[t] + v[t + 1L] + c0) - tr[t + 1L]
        a2 <- c(r[t], r[t + 1L]); a1 <- c(r[t - 1L], rX); e2 <- e1 <- 0
        for (j in 2:3) {
          o <- r[t + j]
          e2 <- e2 + (o - (phi[1L] * a2[2L] + phi[2L] * a2[1L]))^2
          e1 <- e1 + (o - (phi[1L] * a1[2L] + phi[2L] * a1[1L]))^2
          a2 <- c(a2[2L], o); a1 <- c(a1[2L], o)
        }
        P[t] <- (e2 - e1) / s2
      }
    }
  }
  data.frame(year = yr, split = S, persist = P)
}

#' @export
print.dpl_bands <- function(x, all = FALSE, ...) {
  cand <- x$candidates; st <- x$settings
  hidden <- c("dry year?", "real rings")
  show <- if (all) cand else cand[!cand$verdict %in% hidden, , drop = FALSE]
  cat(sprintf("Band candidates: %d series, %d rings; sensitivity %s; compared with %s\n",
              st$n_series, st$n_rings, st$sensitivity,
              if (st$n_compare >= 3L) sprintf("%d other series", st$n_compare)
              else "no other series (split and memory only)"))
  cat(strrep("-", 100L), "\n", sep = "")
  if (!nrow(show)) {
    cat("  Nothing to check.\n")
  } else {
    rng <- function(a, b) if (all(abs(c(a, b)) < 1e4)) sprintf("%d + %d", a, b) else paste(a, b, sep = "+")
    cat(sprintf("  %-9s %-11s %-12s %-6s %-12s %s\n", "Series", "Rings", "Widths (mm)",
                "Around", "Verdict", "Evidence"))
    for (i in seq_len(nrow(show))) with(show[i, ], cat(sprintf(
      "  %-9s %-11s %-12s %-6s %-12s %s\n", substr(series, 1L, 9L), rng(year1, year2),
      sprintf("%.2f + %.2f", width1, width2), sprintf("%.2f", neighbours),
      toupper(verdict), evidence)))
  }
  n_hid <- sum(cand$verdict %in% hidden)
  if (!all && n_hid)
    cat(sprintf("  (%d more not shown: %s. print(x, all = TRUE) to list them)\n", n_hid,
                paste(sprintf("%d %s", as.integer(table(cand$verdict[cand$verdict %in% hidden])),
                              names(table(cand$verdict[cand$verdict %in% hidden]))), collapse = ", ")))
  # far below the typical agreement of the collection: r under 0.2 and
  # under half the median
  low <- if (is.null(st$r_typical) || is.na(st$r_typical)) numeric(0) else
    st$r_dated[!is.na(st$r_dated) & st$r_dated < 0.2 & st$r_dated < 0.5 * st$r_typical]
  if (length(low)) {
    cat(sprintf("  WARNING: %s agree%s poorly with the other series as dated (r %s; typical %.2f).\n",
                paste(utils::head(names(low), 4L), collapse = ", "),
                if (length(low) == 1L) "s" else "",
                paste(sprintf("%.2f", utils::head(low, 4L)), collapse = ", "), st$r_typical))
    if (length(low) > 4L) cat(sprintf("  ... and %d more: x$settings$r_dated lists them all.\n", length(low) - 4L))
    cat("  Check the outer year and the dating first: until then the comparison verdicts are unreliable.\n")
  }
  if (length(st$too_short))
    cat(sprintf("  Too short for the memory test (< 30 rings): %s\n", paste(st$too_short, collapse = ", ")))
  cat(strrep("-", 100L), "\n", sep = "")
  cat("  Around = median width of the 10 surrounding rings. LIKELY BAND / CHECK: look at the wood.\n",
      "  A true boundary ends abruptly (thick-walled latewood, then wide earlywood); a band fades\n",
      "  in and out. If it is a band, merge the two rings with dpl_edt(). Full scores: x$candidates,\n",
      "  or output_file = \"bands.csv\".\n", sep = "")
  invisible(x)
}
