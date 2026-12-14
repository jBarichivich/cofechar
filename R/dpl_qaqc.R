
# =============================================================================
# dpl_qaqc  --  quality assurance and control report for a collection
# =============================================================================

#' Quality assurance and control of a ring-width collection
#'
#' @description
#' Runs the QA/QC checks of the package on a collection and gathers what they
#' find into one table and one printed report: defects in the measurements
#' (\code{\link{dpl_check_values}}) and relations between series
#' (\code{\link{dpl_kinship}}): duplicates, copies dated or scaled
#' differently, remeasurements, and radii whose tree IDs disagree with their
#' statistics. Dating itself is checked by \code{\link{dpl_cof}}; run this
#' first, so that copies and unit errors are out of the way before they
#' distort the master.
#'
#' @details
#' \strong{The findings table} has one row per finding, with columns
#' \code{check} (an ID such as \code{KIN_SHIFTED_COPY}), \code{severity},
#' \code{series}, \code{series2} (the other member of a pair, or \code{NA}),
#' \code{year_from}, \code{year_to}, \code{value} (the statistic behind the
#' finding) and \code{message}. Every check function returns this same table,
#' so findings from separate runs can be combined with \code{rbind}.
#'
#' \strong{Severity} \code{error}: the data are wrong as they stand (a
#' duplicate, a misdated copy, a negative width). \code{warning}: probably
#' wrong, check it (a likely typing error, a remeasurement, radii that
#' disagree). \code{note}: unusual but often genuine (a zero ring, a
#' tree-specific growth episode, a possible same tree).
#'
#' @param rwl A dplR \code{rwl} data.frame.
#' @param checks Character vector, any of \code{"values"} and
#'   \code{"kinship"} (default both).
#' @param tree_fun Function mapping series IDs to tree IDs, or \code{NULL};
#'   passed to \code{\link{dpl_kinship}}.
#' @param values,kinship Named lists of further arguments for
#'   \code{\link{dpl_check_values}} and \code{\link{dpl_kinship}}, e.g.
#'   \code{kinship = list(kin_z = 4)}.
#' @param output_file Character or \code{NULL}. Also write the report to a
#'   text file.
#' @param quiet Logical (default \code{FALSE}). Suppress the printed report.
#'
#' @return Invisibly, an object of class \code{"dpl_qaqc"}: a list with
#'   \code{findings} (the findings table), \code{series} (per series: span,
#'   length and counts of errors, warnings and notes), \code{kinship} (the
#'   \code{\link{dpl_kinship}} result, with all pair statistics),
#'   \code{settings} (checks and arguments, package version and date) and
#'   \code{output} (the report lines, which \code{\link{dpl_print_pdf}}
#'   prints).
#'
#' @examples
#' \dontrun{
#' mir <- dpl_read_dec(system.file("extdata", "CL-MIR.rwl", package = "cofechar"))
#' qc <- dpl_qaqc(mir, tree_fun = function(id) sub("(T?[A-C])$", "", id))
#' subset(qc$findings, severity != "note")
#' qc$series[qc$series$warning > 0, ]
#' dpl_print_pdf(qc, "MIR_qaqc.pdf")
#' }
#'
#' @seealso \code{\link{dpl_check_values}}, \code{\link{dpl_kinship}},
#'   \code{\link{dpl_cof}}, \code{\link{dpl_edt}}
#' @export
dpl_qaqc <- function(rwl,
                     checks      = c("values", "kinship"),
                     tree_fun    = NULL,
                     values      = list(),
                     kinship     = list(),
                     output_file = NULL,
                     quiet       = FALSE) {

  if (!.is_rwl(rwl)) stop("'rwl' must be a dplR rwl data.frame.")
  checks <- match.arg(checks, c("values", "kinship"), several.ok = TRUE)

  parts <- list(); kin <- NULL
  if ("values" %in% checks)
    parts$values <- do.call(dpl_check_values, c(list(rwl), values))
  if ("kinship" %in% checks && ncol(rwl) >= 2L) {
    kin <- do.call(dpl_kinship, c(list(rwl, tree_fun = tree_fun, quiet = TRUE), kinship))
    parts$kinship <- kin$findings
  }
  findings <- .qc_sort(if (length(parts)) do.call(rbind, unname(parts)) else .qc_findings())

  sp <- .qc_spans(rwl)
  for (sv in .qc_severity_levels)
    sp[[sv]] <- vapply(sp$series, function(id)
      sum(findings$severity == sv & (findings$series == id | findings$series2 %in% id)), integer(1))
  rownames(sp) <- NULL

  out <- structure(list(
    findings = findings, series = sp, kinship = kin,
    settings = list(checks = checks, values = values, kinship = kinship,
                    tree_fun = !is.null(tree_fun),
                    version = as.character(utils::packageVersion("cofechar")),
                    date = format(Sys.time(), "%Y-%m-%d %H:%M"))),
    class = "dpl_qaqc")
  out$output <- format(out)
  if (!quiet) cat(out$output, sep = "\n")
  if (!is.null(output_file)) writeLines(out$output, output_file)
  invisible(out)
}

#' @export
format.dpl_qaqc <- function(x, ...) {
  f <- x$findings; sp <- x$series; st <- x$settings
  rule <- strrep("=", 100L)
  cnt <- function(sv) sum(f$severity == sv)
  lines <- c(
    rule,
    sprintf("QUALITY ASSURANCE AND CONTROL       cofechar %s       %s", st$version, st$date),
    strrep("-", 100L),            # not "=": dpl_print_pdf() breaks pages at "=" rules
    sprintf("  %d series, %d-%d, %d rings.   Checks: %s%s",
            nrow(sp), min(sp$first), max(sp$last), sum(sp$n),
            paste(st$checks, collapse = ", "),
            if (isTRUE(st$tree_fun)) " (tree IDs given)" else ""),
    sprintf("  Findings: %d error%s, %d warning%s, %d note%s",
            cnt("error"), if (cnt("error") == 1) "" else "s",
            cnt("warning"), if (cnt("warning") == 1) "" else "s",
            cnt("note"), if (cnt("note") == 1) "" else "s"),
    if (!is.null(x$kinship)) .kin_chance_line(x$kinship$pairs, x$kinship$settings$kin_z),
    "")
  if (nrow(f)) {
    tab <- table(factor(f$check, levels = unique(f$check)))
    lines <- c(lines, "  By check:",
               sprintf("    %-22s %4d", names(tab), as.integer(tab)), "")
  }
  for (sv in .qc_severity_levels) {
    g <- f[f$severity == sv, , drop = FALSE]
    if (!nrow(g)) next
    lines <- c(lines, strrep("-", 100L),
               sprintf("%sS (%d)", toupper(sv), nrow(g)), strrep("-", 100L),
               .qc_format_findings(g), "")
  }
  bad <- sp[sp$error + sp$warning > 0, , drop = FALSE]
  if (nrow(bad)) {
    lines <- c(lines, strrep("-", 100L), "SERIES WITH ERRORS OR WARNINGS", strrep("-", 100L),
               sprintf("  %-10s %6s %6s %5s %6s %8s %6s", "Series", "First", "Last", "N",
                       "Errors", "Warnings", "Notes"),
               sprintf("  %-10s %6d %6d %5d %6d %8d %6d", bad$series, bad$first, bad$last,
                       bad$n, bad$error, bad$warning, bad$note), "")
  }
  lines
}

#' @export
print.dpl_qaqc <- function(x, ...) {
  cat(format(x), sep = "\n")
  invisible(x)
}
