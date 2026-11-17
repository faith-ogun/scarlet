# Step B0 check, run locally before Step B: are the authors' 52,975 breast nuclei all inside the. Part of the SCARLET analysis code (15_held_out_cohort).
# Paths and the Slurm account are placeholders; see the repository README.
suppressMessages({library(S4Vectors); library(data.table)})
QC <- Sys.glob(file.path(path.expand("~/Library/Mobile Documents/com~apple~CloudDocs/FAITH/PhD"),
                         "Subtype-resolved*", "datasets", "sundaram", "QualityControl"))
stopifnot(length(QC) == 1L)
auth <- fread("hpc/holdout_sundaram/inputs/author_nuclei_brca.csv")
stopifnot(nrow(auth) == 52975L)

res <- rbindlist(lapply(sort(unique(auth$Sample)), function(s) {
  m <- as.data.frame(readRDS(file.path(QC, s, paste0(s, "-Pre-Filter-Metadata.rds"))))
  cn <- if ("cellNames" %in% names(m)) m$cellNames else rownames(m)
  pass <- cn[m$TSSEnrichment >= 4 & m$nFrags >= 1000 & m$nFrags <= 1e5]
  a <- auth[Sample == s, cellName]
  data.table(Sample = s, authors = length(a), in_prefilter = sum(a %in% cn),
             pass_first_pass_gate = sum(a %in% pass), first_pass_gate = length(pass))
}))
print(res)
cat("totals:", colSums(res[, -1]), "\n")
miss <- auth[!cellName %in% unlist(lapply(unique(auth$Sample), function(s) {
  m <- as.data.frame(readRDS(file.path(QC, s, paste0(s, "-Pre-Filter-Metadata.rds"))))
  cn <- if ("cellNames" %in% names(m)) m$cellNames else rownames(m)
  cn[m$TSSEnrichment >= 4 & m$nFrags >= 1000 & m$nFrags <= 1e5]
}))]
cat("authors' nuclei outside the first-pass gate:", nrow(miss), "\n")
if (nrow(miss)) print(miss)

# The authors' gate, recovered, as a check on the main set (Table SM43). Per-library minima of
# TSS and fragments in Tables S1 and S2, and our pre-filter metadata recounted at the floors read
floors <- c(BRCA_5C54B79C = 16000, BRCA_C147AAD5 = 8000, BRCA_8D1E6006_T2 = 6400)   # all others 10,000
rec <- rbindlist(lapply(sort(unique(auth$Sample)), function(s) {
  m  <- as.data.frame(readRDS(file.path(QC, s, paste0(s, "-Pre-Filter-Metadata.rds"))))
  fl <- if (s %in% names(floors)) floors[[s]] else 10000
  a  <- auth[Sample == s]
  data.table(Sample = s, author_min_TSS = min(a$AuthorTSS), author_min_frags = min(a$AuthorFrags),
             floor = fl, recount = sum(m$TSSEnrichment >= 4 & m$nFrags >= fl & m$nFrags <= 1e5),
             authors = nrow(a))
}))
rec[, diff := recount - authors]
print(rec)
cat("recount total:", sum(rec$recount), " authors:", sum(rec$authors), " largest |diff|:", max(abs(rec$diff)), "\n")
stopifnot(sum(rec$recount) == 52971L, max(abs(rec$diff)) <= 5L)
