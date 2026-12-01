# Convert the HMDB metabolite XML dump into compact m/z tables for the web app (base R only).
#
#   Rscript tools/build_hmdb.R hmdb_metabolites.zip [out_dir]
#
# Writes out_dir/hmdb_detected.json (status detected/quantified) and
# out_dir/hmdb_expected.json (status expected/predicted). Default out_dir: data
# Input may be the .zip (streamed with tar, which ships with Windows 10+/macOS/Linux)
# or the extracted .xml. The XML is read in 64 MB chunks, so memory use stays small.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript build_hmdb.R hmdb_metabolites.zip [out_dir]")
src <- args[1]
out_dir <- if (length(args) > 1) args[2] else "data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
MAX_NAME <- 90

# Read the XML in raw byte chunks (works whether or not the XML has line breaks) and cut it
# into <metabolite> records. The first occurrence of each tag inside a record is the direct
# child we want (accession, name, status, formula and mass all come before nested blocks).
con <- if (grepl("\\.zip$", src, ignore.case = TRUE)) {
  pipe(sprintf('tar -xOf "%s"', normalizePath(src)), open = "rb")
} else file(src, open = "rb")

first_tag <- function(recs, tag) {
  re <- sprintf("<%s>[^<]*</%s>", tag, tag)
  pos <- regexpr(re, recs, useBytes = TRUE)
  out <- rep(NA_character_, length(recs))
  ok <- pos > 0
  out[ok] <- substring(recs[ok], pos[ok] + nchar(tag, "bytes") + 2,
                       pos[ok] + attr(pos, "match.length")[ok] - nchar(tag, "bytes") - 4)
  out
}
acc <- nm <- st <- fm <- msx <- character(0)
carry <- ""; n_bytes <- 0; n_met <- 0L
t0 <- Sys.time()
cat("reading", src, "...\n"); flush.console()
repeat {
  buf <- readBin(con, "raw", n = 64e6)
  if (!length(buf)) break
  n_bytes <- n_bytes + length(buf)
  txt <- paste0(carry, rawToChar(buf)); Encoding(txt) <- "bytes"   # work in bytes throughout
  ends <- gregexpr("</metabolite>", txt, fixed = TRUE, useBytes = TRUE)[[1]]
  if (ends[1] < 0) { carry <- txt; next }
  last <- ends[length(ends)] + nchar("</metabolite>") - 1
  carry <- substring(txt, last + 1); Encoding(carry) <- "bytes"
  recs <- strsplit(substring(txt, 1, last), "</metabolite>", fixed = TRUE, useBytes = TRUE)[[1]]
  recs <- recs[grepl("<metabolite>", recs, fixed = TRUE, useBytes = TRUE)]
  n_met <- n_met + length(recs)
  acc <- c(acc, first_tag(recs, "accession"))
  nm  <- c(nm,  first_tag(recs, "name"))
  st  <- c(st,  first_tag(recs, "status"))
  fm  <- c(fm,  first_tag(recs, "chemical_formula"))
  w <- first_tag(recs, "monisotopic_molecular_weight")
  w[is.na(w)] <- first_tag(recs[is.na(w)], "monisotopic_moleculate_weight")
  msx <- c(msx, w)
  cat(sprintf("\r%.2f GB read, %d metabolites ...", n_bytes / 1e9, n_met)); flush.console()
}
close(con)
cat("\n")
if (n_bytes == 0) stop("could not read any data from ", src,
                       " - unzip it first (right-click > Extract All) and pass the .xml file")
if (n_met == 0) stop("no <metabolite> records found - is this the HMDB metabolites XML?")
Encoding(acc) <- "unknown"; Encoding(st) <- "unknown"; Encoding(fm) <- "unknown"
Encoding(msx) <- "unknown"; Encoding(nm) <- "UTF-8"
unxml <- function(s) {
  s <- gsub("&lt;", "<", s, fixed = TRUE); s <- gsub("&gt;", ">", s, fixed = TRUE)
  s <- gsub("&quot;", "\"", s, fixed = TRUE); s <- gsub("&apos;", "'", s, fixed = TRUE)
  gsub("&amp;", "&", s, fixed = TRUE)
}
nm <- unxml(nm); st <- tolower(st); st[is.na(st)] <- ""
ms <- suppressWarnings(as.numeric(msx))
ok <- !is.na(acc) & !is.na(fm) & nzchar(fm) & !is.na(ms) & ms > 0
cat(sprintf("%d metabolites, %d with formula + mass\n", n_met, sum(ok)))
acc <- acc[ok]; nm <- nm[ok]; st <- st[ok]; fm <- fm[ok]; ms <- ms[ok]
nm[is.na(nm) | !nzchar(nm)] <- acc[is.na(nm) | !nzchar(nm)]
long <- nchar(nm) > MAX_NAME
nm[long] <- paste0(substr(nm[long], 1, MAX_NAME - 1), "\u2026")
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
