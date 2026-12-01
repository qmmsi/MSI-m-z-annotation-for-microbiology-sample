# Build data/coral.json: LOTUS natural products from corals (class Anthozoa) via Wikidata (CC0).
# Base R only (R >= 4.0).
#
#   Rscript tools/build_coral.R [out_file]

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) > 0) args[1] else file.path("data", "coral.json")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
MAX_NAME <- 90
query <- '
SELECT ?c ?f (SAMPLE(?lab) AS ?l) (GROUP_CONCAT(DISTINCT ?tn; separator="|") AS ?taxa) WHERE {
  ?anth wdt:P225 "Anthozoa" .
  ?t wdt:P171* ?anth .
  ?c wdt:P703 ?t ; wdt:P274 ?f .
  ?t wdt:P225 ?tn .
  OPTIONAL { ?c rdfs:label ?lab FILTER(LANG(?lab) = "en") }
} GROUP BY ?c ?f'
url <- paste0("https://query.wikidata.org/sparql?query=", URLencode(query, reserved = TRUE))
tmp <- tempfile(fileext = ".csv")
download.file(url, tmp, mode = "wb", quiet = TRUE,
              headers = c("User-Agent" = "msi-mz-annotator-db-build/1.0 (static research tool)",
                          "Accept" = "text/csv"))
d <- read.csv(tmp, encoding = "UTF-8", stringsAsFactors = FALSE, na.strings = "")
d[] <- lapply(d, function(v) { if (is.character(v)) Encoding(v) <- "UTF-8"; v })

MONO <- c(C = 12, H = 1.00782503207, N = 14.0030740048, O = 15.99491461956, P = 30.97376163,
          S = 31.972071, Cl = 34.96885268, Br = 78.9183371, I = 126.904473, F = 18.99840322,
          Na = 22.9897692809, K = 38.96370668, Se = 79.9165213, Si = 27.9769265325, B = 11.0093054,
          Fe = 55.9349375, Mg = 23.9850417, Ca = 39.96259098, Zn = 63.9291422, Cu = 62.9295975,
          Co = 58.933195, As = 74.9215965, Hg = 201.970643, Sn = 119.9021947, Mn = 54.9380451)
mono_mass <- function(f) {
  if (!grepl("^([A-Z][a-z]?[0-9]*)+$", f)) return(NA_real_)  # charges, dots, isotopes: skip
  el <- regmatches(f, gregexpr("[A-Z][a-z]?", f))[[1]]
  n <- regmatches(f, gregexpr("[A-Z][a-z]?[0-9]*", f))[[1]]
  n <- sub("^[A-Z][a-z]?", "", n); n <- ifelse(nzchar(n), as.numeric(n), 1)
  if (!all(el %in% names(MONO))) return(NA_real_)
  sum(MONO[el] * n)
}
f <- chartr("\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089", "0123456789", d$f)
f <- gsub("\\s", "", f)
m <- vapply(f, mono_mass, numeric(1), USE.NAMES = FALSE)
qid <- sub(".*/", "", d$c)
nm <- ifelse(is.na(d$l) | !nzchar(d$l), qid, d$l)
long <- nchar(nm) > MAX_NAME
nm[long] <- paste0(substr(nm[long], 1, MAX_NAME - 1), "\u2026")
gen <- vapply(strsplit(d$taxa, "|", fixed = TRUE), function(t) {
  g <- unique(sub(" .*", "", t))
  paste0(paste(head(g, 3), collapse = ", "), if (length(g) > 3) paste0(" +", length(g) - 3) else "")
}, character(1))
ok <- !is.na(m) & m > 0
cat(sprintf("%d compounds from Wikidata, %d kept, %d skipped (charged/unsupported formula)\n",
            nrow(d), sum(ok), sum(!ok)))
i <- which(ok)[order(m[ok])]
jstr <- function(s) { s <- gsub("\\", "\\\\", s, fixed = TRUE); s <- gsub("\"", "\\\"", s, fixed = TRUE)
  paste0("\"", gsub("[\r\n\t]", " ", s), "\"") }
rows <- paste0("[", sub("^Q", "", qid[i]), ",", jstr(nm[i]), ",", jstr(f[i]), ",",
               formatC(round(m[i], 5), format = "f", digits = 5, drop0trailing = TRUE), ",", jstr(gen[i]), "]")
meta <- paste0('{"source":"LOTUS natural products via Wikidata (CC0), taxon = Anthozoa (corals)","built":"',
               Sys.Date(), '","count":', length(i),
               ',"columns":["wikidata_qid_number","name","formula","monoisotopic_mass","genera"],',
               '"cite":"Rutz A et al. The LOTUS initiative for open knowledge management in natural products research. eLife 2022;11:e70780"}')
txt <- paste0('{"meta":', meta, ',"rows":[', paste(rows, collapse = ","), "]}")
fh <- file(out, open = "wb"); writeBin(charToRaw(enc2utf8(txt)), fh); close(fh)
cat(sprintf("coral: %d compounds -> %s (%.2f MB)\n", length(i), out, file.size(out) / 1e6))
