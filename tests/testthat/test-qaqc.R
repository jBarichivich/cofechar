mir_q <- function() { r <- NULL; invisible(capture.output(r <- dpl_read_dec(
  system.file("extdata", "CL-MIR.rwl", package = "cofechar")))); r }
tree <- function(id) sub("(T?[A-C])$", "", id)
schema <- c("check", "severity", "series", "series2", "year_from", "year_to", "value", "message")

test_that("dpl_kinship finds no copies among the CL-MIR cores", {
  k <- dpl_kinship(mir_q(), tree_fun = tree, quiet = TRUE)
  expect_equal(names(k$findings), schema)
  copyish <- c("identical", "shifted copy", "rescaled copy", "partial copy",
               "remeasurement", "shifted remeasurement")
  expect_false(any(k$pairs$relation %in% copyish))
  expect_true(any(k$findings$check == "KIN_RADII_DISAGREE" &
                  k$findings$series == "ACC14TA" & k$findings$series2 == "ACC14TB"))
  # radii of one tree are not reported as 'possible same tree'
  same <- k$findings$check == "KIN_SAME_TREE"
  expect_false(any(tree(k$findings$series[same]) == tree(k$findings$series2[same])))
})

test_that("dpl_kinship classifies planted copies and remeasurements", {
  mir <- mir_q(); yrs <- as.integer(rownames(mir)); set.seed(7)
  noise <- function(v, sd) { o <- round(v + rnorm(length(v), 0, sd), 3); o[!is.na(o) & o < 0.001] <- 0.001; o }
  x <- mir
  x$DUP     <- mir$ACC014A
  x$SHIFT3  <- c(rep(NA, 3), head(mir$ACC015A, -3))           # dated 3 years late
  x$UNITx10 <- mir$ACC018A * 10
  p <- rep(NA_real_, nrow(x)); k <- yrs >= 1850 & yrs <= 1900; p[k] <- mir$ACC023[k]; x$PART <- p
  x$REM01   <- noise(mir$ACC026, 0.01)
  x$REMSH   <- c(tail(noise(mir$ACC015B, 0.01), -2), NA, NA) # dated 2 years early
  class(x) <- c("rwl", "data.frame")
  kk <- dpl_kinship(x, tree_fun = tree, quiet = TRUE)
  rel <- function(a, b) kk$pairs[kk$pairs$a == a & kk$pairs$b == b, , drop = FALSE]
  expect_equal(rel("ACC014A", "DUP")$relation, "identical")
  s3 <- rel("ACC015A", "SHIFT3")
  expect_equal(s3$relation, "shifted copy"); expect_equal(s3$lag, -3L)  # add -3 to SHIFT3's dates
  u <- rel("ACC018A", "UNITx10")
  expect_equal(u$relation, "rescaled copy"); expect_equal(u$scale, 0.1, tolerance = 1e-9)
  expect_equal(rel("ACC023", "PART")$relation, "partial copy")
  expect_equal(rel("ACC026", "REM01")$relation, "remeasurement")
  rs <- rel("ACC015B", "REMSH")
  expect_equal(rs$relation, "shifted remeasurement"); expect_equal(rs$lag, 2L)
  # copies do not drag in their original's kin
  f <- kk$findings
  expect_false(any(f$check == "KIN_SAME_TREE" & (f$series %in% c("DUP", "PART") | f$series2 %in% c("DUP", "PART"))))
  expect_true(all(c("KIN_IDENTICAL", "KIN_SHIFTED_COPY", "KIN_RESCALED_COPY", "KIN_PARTIAL_COPY",
                    "KIN_REMEASURED", "KIN_REMEASURED_SHIFT") %in% f$check))
})

test_that("dpl_check_values finds planted defects and stays quiet on PEL-like data", {
  mir <- mir_q(); yrs <- as.integer(rownames(mir))
  x <- mir[, 1:12]
  i <- which(yrs == 1950)
  x$ACC014A[i] <- x$ACC014A[i] * 10                 # misplaced decimal
  x$ACC013B[which(yrs == 1960)] <- -0.1             # negative
  x$ACC015A[which(yrs %in% 1930:1933)] <- 0         # run of zeros
  x$ACC015B[which(yrs %in% 1940:1946)] <- 0.25      # stuck value
  x$ACC018A <- x$ACC018A * 10                       # wrong unit
  s <- rep(NA_real_, nrow(x)); s[which(yrs %in% 1990:1995)] <- c(0.31, 0.28, 0.35, 0.22, 0.30, 0.27); x$SHORT <- s
  class(x) <- c("rwl", "data.frame")
  v <- dpl_check_values(x)
  expect_equal(names(v), schema)
  has <- function(ck, id, sev, yr = NULL) any(v$check == ck & v$series == id & v$severity == sev &
                                                (is.null(yr) | v$year_from %in% yr))
  expect_true(has("VAL_OUTLIER", "ACC014A", "warning", 1950))
  expect_match(v$message[v$check == "VAL_OUTLIER" & v$series == "ACC014A" & v$year_from == 1950], "decimal")
  expect_true(has("VAL_NEGATIVE", "ACC013B", "error", 1960))
  expect_true(has("VAL_ZERO_RUN", "ACC015A", "warning", 1930))
  expect_true(has("VAL_REPEAT", "ACC015B", "warning", 1940))
  expect_true(has("VAL_SCALE", "ACC018A", "warning"))
  expect_true(has("VAL_SHORT", "SHORT", "note"))
  # the original, unmodified cores raise no errors or warnings except the planted ones
  bad <- v[v$severity %in% c("error", "warning"), ]
  expect_setequal(unique(bad$series), c("ACC014A", "ACC013B", "ACC015A", "ACC015B", "ACC018A"))
})

test_that("dpl_qaqc gathers both checks into one report", {
  mir <- mir_q()
  qc <- dpl_qaqc(mir, tree_fun = tree, quiet = TRUE)
  expect_s3_class(qc, "dpl_qaqc")
  expect_equal(names(qc$findings), schema)
  expect_true(all(c("VAL", "KIN") %in% substr(qc$findings$check, 1, 3)))
  expect_equal(sum(qc$series$warning), sum(ifelse(is.na(qc$findings$series2), 1, 2)[qc$findings$severity == "warning"]))
  expect_true(any(grepl("QUALITY ASSURANCE AND CONTROL", qc$output)))
  expect_true(all(nchar(qc$output) <= 132))
  f <- tempfile(fileext = ".pdf")
  pp <- dpl_print_pdf(qc, f)
  expect_true(file.exists(f)); expect_gte(pp$pages, 1)
  v_only <- dpl_qaqc(mir, checks = "values", quiet = TRUE)
  expect_null(v_only$kinship)
  expect_false(any(substr(v_only$findings$check, 1, 3) == "KIN"))
})
