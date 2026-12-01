# Convert the HMDB metabolite XML dump into compact m/z tables for the web app (base R only).
#
#   Rscript tools/build_hmdb.R hmdb_metabolites.zip [out_dir]
#
# Writes out_dir/hmdb_detected.json (status detected/quantified) and
# out_dir/hmdb_expected.json (status expected/predicted). Default out_dir: data
# Input may be the .zip (streamed with tar, which ships with Windows 10+/macOS/Linux)
# or the extracted .xml. The XML is read line by line, so memory use stays small.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript build_hmdb.R hmdb_metabolites.zip [out_dir]")
src <- args[1]
out_dir <- if (length(args) > 1) args[2] else "data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
MAX_NAME <- 90
FIELDS <- c("accession", "name", "status", "chemical_formula",
            "monisotopic_molecular_weight", "monisotopic_moleculate_weight")

con <- if (grepl("\\.zip$", src, ignore.case = TRUE)) {
  pipe(sprintf('tar -xOf "%s"', normalizePath(src)), open = "r", encoding = "UTF-8")
} else file(src, open = "r", encoding = "UTF-8")

field_re <- sprintf("^(\\s*)<(%s)>(.*)</\\2>\\s*$", paste(FIELDS, collapse = "|"))
met_indent <- NA_integer_
keep_rid <- integer(0); keep_tag <- character(0); keep_val <- character(0)
n_met <- 0L; n_lines <- 0
t0 <- Sys.time()
cat("reading", src, "...\n"); flush.console()
repeat {
  x <- readLines(con, n = 500000L, warn = FALSE)
  if (!length(x)) {
    if (n_lines == 0) stop("could not read any lines from ", src,
                           " - check that tar works (system('tar --version')) or unzip the file and pass the .xml")
    break
  }
  n_lines <- n_lines + length(x)
  starts <- grepl("^\\s*<metabolite>\\s*$", x)
  if (is.na(met_indent) && any(starts))
    met_indent <- nchar(sub("<.*", "", x[which(starts)[1]]))
  rid <- n_met + cumsum(starts)       # record number for every line
  n_met <- n_met + sum(starts)
  hit <- grepl(field_re, x, perl = TRUE)
  if (any(hit) && !is.na(met_indent)) {
    xs <- x[hit]
    ind <- nchar(sub("^(\\s*).*", "\\1", xs, perl = TRUE))
    ok <- ind == met_indent + 2        # direct children of <metabolite> only
    xs <- xs[ok]
    keep_rid <- c(keep_rid, rid[hit][ok])
    keep_tag <- c(keep_tag, sub(field_re, "\\2", xs, perl = TRUE))
    keep_val <- c(keep_val, sub(field_re, "\\3", xs, perl = TRUE))
  }
  cat(sprintf("\r%.1fM lines, %d metabolites ...", n_lines / 1e6, n_met)); flush.console()
}
close(con)
cat("\n")
if (n_met == 0) stop("no <metabolite> records found - is this the HMDB metabolites XML?")

keep_tag[keep_tag == "monisotopic_moleculate_weight"] <- "monisotopic_molecular_weight"
first <- !duplicated(paste(keep_rid, keep_tag))
keep_rid <- keep_rid[first]; keep_tag <- keep_tag[first]; keep_val <- keep_val[first]
col <- function(tag) { v <- rep(NA_character_, n_met); s <- keep_tag == tag; v[keep_rid[s]] <- keep_val[s]; v }
unxml <- function(s) {
  s <- gsub("&lt;", "<", s, fixed = TRUE); s <- gsub("&gt;", ">", s, fixed = TRUE)
  s <- gsub("&quot;", "\"", s, fixed = TRUE); s <- gsub("&apos;", "'", s, fixed = TRUE)
  gsub("&amp;", "&", s, fixed = TRUE)
}
acc <- col("accession"); nm <- unxml(col("name")); st <- tolower(col("status"))
fm <- col("chemical_formula"); ms <- suppressWarnings(as.numeric(col("monisotopic_molecular_weight")))
ok <- !is.na(acc) & !is.na(fm) & nzchar(fm) & !is.na(ms) & ms > 0
cat(sprintf("%d metabolites, %d with formula + mass\n", n_met, sum(ok)))
acc <- acc[ok]; nm <- nm[ok]; st <- st[ok]; fm <- fm[ok]; ms <- ms[ok]
nm[is.na(nm) | !nzchar(nm)] <- acc[is.na(nm) | !nzchar(nm)]
long <- nchar(nm) > MAX_NAME
nm[long] <- paste0(substr(nm[long], 1, MAX_NAME - 1), "…")
num <- as.integer(gsub("\\D", "", acc))

jstr <- function(s) {
  s <- gsub("\\", "\\\\", s, fixed = TRUE); s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("[\r\n\t]", " ", s)
  paste0("\"", s, "\"")
}
write_set <- function(sel, subset, file) {
  o <- order(ms[sel]); i <- which(sel)[o]
  rows <- paste0("[", num[i], ",", jstr(nm[i]), ",", jstr(fm[i]), ",",
                 formatC(round(ms[i], 5), format = "f", digits = 5, drop0trailing = TRUE), "]")
  meta <- paste0('{"source":"HMDB (Human Metabolome Database), https://hmdb.ca","subset":"', subset,
                 '","built":"', Sys.Date(), '","input":', jstr(basename(src)), ',"count":', length(i),
                 ',"columns":["hmdb_number","name","formula","monoisotopic_mass"],',
                 '"cite":"Wishart DS et al. HMDB 5.0. Nucleic Acids Res. 2022;50(D1):D622-31"}')
  txt <- paste0('{"meta":', meta, ',"rows":[', paste(rows, collapse = ","), "]}")
  fh <- file(file, open = "wb"); writeBin(charToRaw(enc2utf8(txt)), fh); close(fh)
  cat(sprintf("%-9s %7d compounds -> %s (%.1f MB)\n", subset, length(i), file, file.size(file) / 1e6))
}
det <- st %in% c("detected", "quantified")
write_set(det, "detected+quantified", file.path(out_dir, "hmdb_detected.json"))
write_set(!det, "expected+predicted", file.path(out_dir, "hmdb_expected.json"))
cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
