
# =============================================================================
# Shared pieces of the QA/QC checks: the findings table and its printing
# =============================================================================

# One row per finding. Every check returns this schema so that dpl_qaqc() only
# has to stack them. series2 is the other member of a pair (kinship) or NA.
.qc_findings <- function(check = character(0), severity = character(0),
                         series = character(0), series2 = NA_character_,
                         year_from = NA_integer_, year_to = NA_integer_,
                         value = NA_real_, message = character(0)) {
  n <- length(check)
  rep_n <- function(x, na) if (length(x) == n) x else rep(if (length(x)) x[1L] else na, n)
  data.frame(check     = as.character(check),
             severity  = as.character(rep_n(severity, NA_character_)),
             series    = as.character(rep_n(series, NA_character_)),
             series2   = as.character(rep_n(series2, NA_character_)),
             year_from = as.integer(rep_n(year_from, NA_integer_)),
             year_to   = as.integer(rep_n(year_to, NA_integer_)),
             value     = as.numeric(rep_n(value, NA_real_)),
             message   = as.character(rep_n(message, NA_character_)),
             stringsAsFactors = FALSE)
}

.qc_severity_levels <- c("error", "warning", "note")

.qc_sort <- function(f) {
  if (!nrow(f)) return(f)
  o <- order(match(f$severity, .qc_severity_levels), f$check, f$series, f$year_from)
  f <- f[o, , drop = FALSE]; rownames(f) <- NULL; f
}

# Fixed-width listing of a findings table, COFECHA style, 132 columns max
.qc_format_findings <- function(f, width = 132L) {
  if (!nrow(f)) return("  No findings.")
  yr <- ifelse(is.na(f$year_from), "",
               ifelse(is.na(f$year_to) | f$year_to == f$year_from,
                      sprintf("%d", f$year_from), sprintf("%d-%d", f$year_from, f$year_to)))
  who <- ifelse(is.na(f$series2), f$series, paste(f$series, f$series2, sep = " / "))
  sev <- toupper(f$severity)
  cw  <- max(nchar(f$check)); ww <- min(24L, max(nchar(who))); yw <- max(4L, nchar(yr))
  lead <- sprintf("  %-7s  %-*s  %-*s  %-*s  ", sev, cw, f$check, ww, substr(who, 1L, ww), yw, yr)
  room <- max(20L, width - nchar(lead[1L]))
  out <- character(0)
  for (i in seq_len(nrow(f))) {
    msg <- strwrap(f$message[i], width = room)
    out <- c(out, paste0(lead[i], msg[1L]))
    if (length(msg) > 1L)
      out <- c(out, paste0(strrep(" ", nchar(lead[i])), msg[-1L]))
  }
  out
}

# Series spans used by several checks
.qc_spans <- function(rwl) {
  yrs <- as.integer(rownames(rwl))
  data.frame(series = colnames(rwl),
             first  = vapply(rwl, function(v) yrs[which(!is.na(v))[1L]], integer(1)),
             last   = vapply(rwl, function(v) yrs[max(which(!is.na(v)))], integer(1)),
             n      = vapply(rwl, function(v) sum(!is.na(v)), integer(1)),
             stringsAsFactors = FALSE)
}
