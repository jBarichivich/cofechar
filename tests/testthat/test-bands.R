mir_b <- function() { r <- NULL; invisible(capture.output(r <- dpl_read_dec(
  system.file("extdata", "CL-MIR.rwl", package = "cofechar")))); r }
band_sample <- function(mir, id = "ACC014A", year = 1950, p = 0.45) {
  v <- mir[[id]]; y <- as.integer(rownames(mir))[!is.na(v)]; v <- v[!is.na(v)]
  i <- which(y == year)
  list(w = c(v[seq_len(i - 1)], p * v[i], (1 - p) * v[i], v[-seq_len(i)]), last = max(y))
}

test_that("a band in one sample is flagged without any other series", {
  mir <- mir_b(); s <- band_sample(mir)
  b <- dpl_band_candidates(s$w, last_year = s$last, id = "core", quiet = TRUE)
  expect_s3_class(b, "dpl_bands")
  k <- b$candidates$year1 == 1949 & b$candidates$year2 == 1950   # pieces, counted from the bark
  expect_true(any(k))
  expect_equal(b$candidates$verdict[k], "check")
  expect_true(is.na(b$candidates$r_change[k]))
})

test_that("dated series turn the flag into 'likely band'", {
  mir <- mir_b(); s <- band_sample(mir)
  ref <- mir[, colnames(mir) != "ACC014A"]
  b <- dpl_band_candidates(s$w, last_year = s$last, reference = ref, quiet = TRUE)
  k <- b$candidates$year1 == 1949
  expect_equal(b$candidates$verdict[k], "likely band")
  expect_gt(b$candidates$r_change[k], 0.02)
  out <- capture.output(print(b))
  expect_true(any(grepl("LIKELY BAND", out)))
  expect_false(any(grepl("WARNING", out)))
})

test_that("a wrong outer year is warned about", {
  mir <- mir_b(); s <- band_sample(mir)
  b <- dpl_band_candidates(s$w, last_year = s$last + 2L, reference = mir[, colnames(mir) != "ACC014A"],
                           quiet = TRUE)
  expect_true(any(grepl("WARNING: sample agrees poorly", capture.output(print(b)))))
})

test_that("vector forms: year names, last_year, or ring numbers", {
  mir <- mir_b(); s <- band_sample(mir)
  named <- stats::setNames(s$w, seq(s$last - length(s$w) + 1, s$last))
  a <- dpl_band_candidates(named, quiet = TRUE)
  b <- dpl_band_candidates(s$w, last_year = s$last, quiet = TRUE)
  expect_equal(a$candidates, b$candidates)
  r <- dpl_band_candidates(s$w, quiet = TRUE)                       # rings 1..n
  expect_true(all(r$candidates$year1 >= 1 & r$candidates$year1 < length(s$w)))
  expect_error(dpl_band_candidates(1:10), "15 rings")
})

test_that("collection: zeros skipped, overlaps merged, hidden verdicts, compact print, CSV", {
  mir <- mir_b()
  f <- tempfile(fileext = ".csv")
  b <- dpl_band_candidates(mir[, 1:12], output_file = f, quiet = TRUE)
  cand <- b$candidates
  expect_true(all(c("series", "year1", "year2", "width1", "width2", "neighbours", "split",
                    "persistence", "shared", "r", "r_change", "verdict", "evidence") %in% names(cand)))
  expect_true(all(cand$verdict %in% c("likely band", "check", "dry year?", "real rings")))
  # no two overlapping pairs in one series
  for (sid in unique(cand$series)) expect_false(any(diff(sort(cand$year1[cand$series == sid])) == 1))
  expect_true(file.exists(f)); expect_equal(nrow(utils::read.csv(f)), nrow(cand))
  out <- capture.output(print(b)); expect_true(all(nchar(out) <= 110))
  if (any(cand$verdict %in% c("dry year?", "real rings"))) {
    expect_true(any(grepl("not shown", out)))
    expect_gt(length(capture.output(print(b, all = TRUE))), length(out))
  }
  x <- mir[, 1:12]; x$ACC014A[!is.na(x$ACC014A)][100:101] <- 0
  expect_silent(dpl_band_candidates(x, series = "ACC014A", quiet = TRUE))
})

test_that("sensitivity 'high' adds weak candidates only", {
  mir <- mir_b()
  d <- dpl_band_candidates(mir[, 1:12], quiet = TRUE)$candidates
  h <- dpl_band_candidates(mir[, 1:12], sensitivity = "high", quiet = TRUE)$candidates
  expect_gte(nrow(h), nrow(d))
  expect_false(any(d$verdict == "weak"))
})
