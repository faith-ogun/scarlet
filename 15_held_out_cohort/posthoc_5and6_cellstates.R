suppressMessages({library(data.table); library(Matrix)})
# Post hoc follow-ups 5 and 6 to the Sundaram TCGA breast holdout, from the Step D2 cell states.
#
# 5   Guess 3, cell-state version. Holdout nuclei mapped to the luminal-lineage states against the basal-lineage
#     states of the lineage-matched omnibus (Table SM41; l5_lineage_matched_test.py, Layer 1b), the test 3
#     statistic at donor level. A donor enters a group with at least 50 nuclei there. HER2 states are in
#     neither group, as in the omnibus. Both sets.
# Added on 19 Oct while writing this script, before any D2 statistic was computed:
#   5-disc  the same statistic in discovery (D1 per-sample celltype_v3 counts, donors merged as in item 1),
#           so 5 has a like-for-like discovery baseline, as item 1 gave test 3
#   5b      test 3 on subtype-concordant nuclei: Luminal donors' luminal-lineage nuclei against Basal donors'
#           basal-lineage nuclei. This removes from each donor the nuclei mapped to the other lineage, which
#           is the composition question of guess 3 asked directly. Holdout both sets, and discovery
#           (tumour samples only).
#
# 6a  Recall per authors' category after immune and stromal subclustering: the C2 marker rule (24-gene
#     panel, z across all clusters) on the refined clusters (C2 clusters, immune and stromal ones replaced
#     by their subclusters). Sensitivity: the immune subset's fine call smoothed by subcluster majority
#     (stageH), marker call elsewhere.
# 6b  Per donor, the share of the authors' Tumour nuclei mapped to states of the donor's scmod2 subtype
#     (Luminal: the four luminal states; HER2: HER2_Epithelial, HER2_Luminal; Basal: Basal_like_EMT).
# 6c  The authors' labels against the mapped states at compartment level. Fixed here: Stromal_CAF ->
#     Fibroblast; Endothelial -> Endothelial; Macrophage, Monocyte, DC, Mast -> Myeloid; CD4_T, CD8_T, Treg,
#     Cycling_T, NK -> T (the authors have no NK, DC or Mast category); B_cell -> B; Plasma -> Plasma; the
#     ten epithelial states -> Tumour. Per nucleus (primary) and majority state per refined cluster.
# 6d  Composition per donor of the authors' Tumour nuclei: own-subtype tumour states, other-subtype tumour
#     states, normal-named epithelial states, non-epithelial states; and the luminal-lineage share.
#
# Usage: Rscript posthoc_5and6_cellstates.R <stepD1 folder> <stepD2 folder> <stepC2 folder> <output folder>

args <- commandArgs(trailingOnly = TRUE)
D1  <- if (length(args) >= 1) args[1] else "hpc/holdout_sundaram/outputs/stepD1"
D2  <- if (length(args) >= 2) args[2] else "hpc/holdout_sundaram/outputs/stepD2"
C2  <- if (length(args) >= 3) args[3] else "hpc/holdout_sundaram/outputs/stepC2"
OUT <- if (length(args) >= 4) args[4] else "hpc/holdout_sundaram/outputs/posthoc"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
source("hpc/holdout_sundaram/stepC2_functions.R")   # PANEL, MARK_CAT, AUTH_CAT, to_cat, marker_calls, score_agreement

LUM_LIN <- c("Luminal", "Luminal_AR_high", "Luminal_Proliferating", "Luminal_TamR")
BAS_LIN <- c("Basal_Myoepithelial", "Basal_like_EMT", "Normal_Myoepithelial")
HER2_ST <- c("HER2_Epithelial", "HER2_Luminal")
NORMAL_EPI <- c("Normal_Epithelium_Mixed", "Normal_Myoepithelial", "Basal_Myoepithelial")
EPI <- c(LUM_LIN, HER2_ST, "Basal_like_EMT", NORMAL_EPI)
OWN <- list(Luminal = LUM_LIN, HER2 = HER2_ST, Basal = "Basal_like_EMT")
TUMOUR_ST <- unlist(OWN)
COMP <- c(setNames(rep("Tumour", length(EPI)), EPI), Stromal_CAF = "Fibroblast", Endothelial = "Endothelial",
          Macrophage = "Myeloid", Monocyte = "Myeloid", DC = "Myeloid", Mast = "Myeloid",
          CD4_T = "T", CD8_T = "T", Treg = "T", Cycling_T = "T", NK = "T", B_cell = "B", Plasma = "Plasma")
stopifnot(length(COMP) == 23L, !anyDuplicated(names(COMP)))
MIN5 <- 50L

er <- fread("hpc/holdout_sundaram/inputs/stepC2_er_only_peaks.csv")
stopifnot(sum(er$class == "ERpos_only") == 186L, sum(er$class == "ERneg_only") == 84L)
t3 <- function(x) {
  xp <- x[er$class == "ERpos_only"]; xn <- x[er$class == "ERneg_only"]
  wt <- suppressWarnings(wilcox.test(xp, xn, alternative = "greater"))
  data.table(median_ERpos = median(xp), median_ERneg = median(xn),
             prob = unname(wt$statistic) / (length(xp) * length(xn)), p = wt$p.value)
}

# Sum a groups table's columns into one pseudobulk per (Donor, arm), keep those with >= MIN5 nuclei,
# And return log2(CPM + 1) at the ER peaks (CPM over all 627,812 regions).
arm_matrix <- function(cnt, g) {
  dn <- g[, .(nuclei = sum(nuclei)), by = .(Donor, arm)][nuclei >= MIN5][order(arm, Donor)]
  dn[, col := paste(Donor, arm, sep = "|")]
  g <- g[dn, on = c("Donor", "arm"), nomatch = 0L]
  agg <- sparseMatrix(i = match(g$group, colnames(cnt)), j = match(paste(g$Donor, g$arm, sep = "|"), dn$col),
                      x = 1, dims = c(ncol(cnt), nrow(dn)))
  m <- cnt %*% agg; colnames(m) <- dn$col
  L <- log2(t(t(as.matrix(m[er$peak, , drop = FALSE])) / Matrix::colSums(m)) * 1e6 + 1)
  list(L = L, dn = dn)
}
lineage_test <- function(tag, cnt, g) {
  a <- arm_matrix(cnt, g); dn <- a$dn
  x <- rowMeans(a$L[, dn$arm == "luminal", drop = FALSE]) - rowMeans(a$L[, dn$arm == "basal", drop = FALSE])
  cbind(data.table(analysis = tag, donors_luminal_arm = sum(dn$arm == "luminal"), donors_basal_arm = sum(dn$arm == "basal"),
                   nuclei_luminal_arm = sum(dn[arm == "luminal", nuclei]), nuclei_basal_arm = sum(dn[arm == "basal", nuclei])),
        t3(x))
}

# ---- Holdout pseudobulk from D2 ------------------------------------------------------------------------
hold <- list()
for (set in c("authors_gate", "first_pass_gate")) {
  cnt <- readRDS(file.path(D2, sprintf("stepD2_%s_donor_state_counts.rds", set)))
  g <- fread(file.path(D2, sprintf("stepD2_%s_donor_state_groups.csv", set)))
  stopifnot(identical(colnames(cnt), g$group), nrow(cnt) == 627812L, all(er$peak %in% rownames(cnt)),
            uniqueN(g$Donor) == 15L)
  hold[[set]] <- list(cnt = cnt, g = g)
}

res5 <- list(); arms_out <- list()
for (set in names(hold)) {
  g <- copy(hold[[set]]$g)
  g[, arm := fifelse(state %in% LUM_LIN, "luminal", fifelse(state %in% BAS_LIN, "basal", NA_character_))]
  ga <- g[!is.na(arm)]
  res5[[paste0("5_", set)]] <- lineage_test(paste("5 holdout lineage states,", set), hold[[set]]$cnt, ga)
  gb <- ga[(Subtype == "Luminal" & arm == "luminal") | (Subtype == "Basal" & arm == "basal")]
  res5[[paste0("5b_", set)]] <- lineage_test(paste("5b holdout subtype-concordant nuclei,", set), hold[[set]]$cnt, gb)
  arms_out[[set]] <- ga[, .(nuclei = sum(nuclei)), by = .(Donor, Subtype, arm)][, set := set]
}

# ---- Discovery comparators from D1 ---------------------------------------------------------------------
dcnt <- readRDS(file.path(D1, "stepD1_discovery_sample_celltype_v3_counts.rds"))
dgrp <- fread(file.path(D1, "stepD1_discovery_sample_celltype_v3_groups.csv"))
stopifnot(identical(colnames(dcnt), dgrp$group))
md <- fread("analysis/_shared/outputs/per_sample_metadata.csv"); setnames(md, sub("__.*$", "", names(md)))
donor_of <- function(s) {
  d <- ifelse(grepl("HT[0-9]+", s), sub("^.*(HT[0-9]+).*$", "\\1", s), s)
  d <- sub("^(Regner_Patient14)[ab]$", "\\1", d)
  sub("^PT_rep[0-9]$", "Fang_PT", d)
}
dgrp[md, on = "Sample", `:=`(TissueType = i.TissueType_curated, Subtype = i.Subtype)]
dgrp[, Donor := donor_of(Sample)]
dgrp[, arm := fifelse(celltype_v3 %in% LUM_LIN, "luminal", fifelse(celltype_v3 %in% BAS_LIN, "basal", NA_character_))]
res5[["5_disc"]] <- lineage_test("5-disc discovery lineage states, all samples", dcnt, dgrp[!is.na(arm)])
tum <- dgrp[TissueType == "Tumour" & Subtype %in% c("Luminal", "Basal") & !is.na(arm)]
stopifnot(all(tum[, uniqueN(Subtype), by = Donor]$V1 == 1L))
res5[["5b_disc"]] <- lineage_test("5b-disc discovery subtype-concordant nuclei, tumour samples", dcnt,
                                  tum[(Subtype == "Luminal" & arm == "luminal") | (Subtype == "Basal" & arm == "basal")])
tab5 <- rbindlist(res5, fill = TRUE)
fwrite(tab5, file.path(OUT, "posthoc5_cellstate_test3.csv"))
fwrite(rbindlist(arms_out), file.path(OUT, "posthoc5_holdout_donor_arms.csv"))
cat("\n=== 5. Test 3 statistic on cell states (pre-specified test 3: probability 0.53, p = 0.21) ===\n"); print(tab5)

# ---- 6. Per-nucleus tables -----------------------------------------------------------------------------
cells <- fread(file.path(D2, "stepD2_cells_authors_gate.csv.gz"))
c2    <- fread(file.path(C2, "stepC2_cells_authors_gate.csv.gz"))[, .(cellName, Cluster)]
subs  <- fread(file.path(D2, "stepD2_subclusters_authors_gate.csv.gz"), na.strings = c("", "NA"))   # stromal rows carry no fine call
pan   <- fread(file.path(D2, "stepD2_panel_scores_authors_gate.csv.gz"))
stopifnot(nrow(cells) == 50514L, setequal(cells$cellName, c2$cellName), setequal(cells$cellName, pan$cellName),
          all(subs$cellName %in% cells$cellName), all(cells$predGroup_v3 %in% names(COMP)))
cells[c2, Cluster := i.Cluster, on = "cellName"]
cells[, Refined := Cluster]; cells[subs, `:=`(Refined = i.subcluster, immune_fine = i.immune_fine), on = "cellName"]
cells[, auth := to_cat(AuthorLabel, AUTH_CAT)]

# 6a. Marker rule on the refined clusters
pan <- pan[match(cells$cellName, cellName)]
gm <- t(as.matrix(pan[, unlist(PANEL), with = FALSE])); colnames(gm) <- pan$cellName
mc <- marker_calls(gm, unlist(PANEL), cells$Refined)
cells[, MarkerRefined := mc$per_cell]
FINE_CAT <- c(CD4_T = "T", CD8_T = "T", Treg = "T", Cycling_T = "T", NK = "T", Macrophage = "Myeloid",
              Monocyte = "Myeloid", DC = "Myeloid", Mast = "Myeloid", B_cell = "B", Plasma = "Plasma")
maj <- cells[!is.na(immune_fine), .N, by = .(Refined, immune_fine)][order(Refined, -N)][, .SD[1], by = Refined]
cells[maj, fine_smoothed := i.immune_fine, on = "Refined"]
cells[, pred_6a_alt := fifelse(!is.na(fine_smoothed), FINE_CAT[fine_smoothed], to_cat(MarkerRefined, MARK_CAT))]
a6 <- list(score_agreement(cells$auth, to_cat(cells$MarkerRefined, MARK_CAT), "6a marker rule, refined clusters"),
           score_agreement(cells$auth, cells$pred_6a_alt, "6a-alt fine immune call smoothed, marker elsewhere"))
c2rec <- fread(file.path(C2, "stepC2_test1_recall.csv"))[arm == "marker_genes", .(author_category, recall_C2 = recall)]
rec6a <- rbindlist(lapply(a6, `[[`, "recall"))[c2rec, on = "author_category"]
fwrite(as.data.table(mc$per_cluster), file.path(OUT, "posthoc6a_refined_cluster_calls.csv"))
fwrite(rbindlist(lapply(a6, `[[`, "summary")), file.path(OUT, "posthoc6a_summary.csv"))
fwrite(rec6a, file.path(OUT, "posthoc6a_recall.csv"))
cat("\n=== 6a. Recall after subclustering (C2 marker rule recall alongside) ===\n")
print(rbindlist(lapply(a6, `[[`, "summary"))); print(rec6a[order(arm, author_category)])
cat("\nimmune and stromal subcluster calls:\n")
print(as.data.table(mc$per_cluster)[grepl("^(immune|stromal)_", cluster)][order(cluster)][, .N, by = call])

# 6c. Compartment agreement, per nucleus and by refined-cluster majority
cells[, comp := unname(COMP[predGroup_v3])]
majs <- cells[, .N, by = .(Refined, predGroup_v3)][order(Refined, -N)][, .SD[1], by = Refined]
cells[majs, comp_cluster := unname(COMP[i.predGroup_v3]), on = "Refined"]
a6c <- list(score_agreement(cells$auth, cells$comp, "6c mapped state, per nucleus"),
            score_agreement(cells$auth, cells$comp_cluster, "6c mapped state, refined-cluster majority"))
fwrite(rbindlist(lapply(a6c, `[[`, "summary")), file.path(OUT, "posthoc6c_summary.csv"))
fwrite(rbindlist(lapply(a6c, `[[`, "recall")), file.path(OUT, "posthoc6c_recall.csv"))
fwrite(cells[, .N, by = .(AuthorLabel, predGroup_v3)][order(AuthorLabel, -N)], file.path(OUT, "posthoc6c_label_by_state.csv"))
cat("\n=== 6c. Authors' labels against mapped states, compartment level ===\n")
print(rbindlist(lapply(a6c, `[[`, "summary"))); print(rbindlist(lapply(a6c, `[[`, "recall")))

# 6b and 6d. The authors' Tumour nuclei, per donor; per-nucleus state (primary) and refined-cluster majority
cells[majs, state_cluster := i.predGroup_v3, on = "Refined"]
composition <- function(state_col, tag) {
  tu <- cells[AuthorLabel == "Tumour"]; tu[, st := get(state_col)]
  tu[, cls := fifelse(st %in% OWN[[Subtype[1]]], "own_subtype_tumour",
              fifelse(st %in% TUMOUR_ST, "other_subtype_tumour",
              fifelse(st %in% NORMAL_EPI, "normal_named_epithelial", "non_epithelial"))), by = Subtype]
  tu[, lineage := fifelse(st %in% LUM_LIN, "luminal_lineage", fifelse(st %in% BAS_LIN, "basal_lineage",
                  fifelse(st %in% HER2_ST, "HER2", "other")))]
  w <- dcast(tu[, .N, by = .(Donor, Subtype, cls)], Donor + Subtype ~ cls, value.var = "N", fill = 0)
  wl <- dcast(tu[, .N, by = .(Donor, lineage)], Donor ~ lineage, value.var = "N", fill = 0)
  setnames(wl, setdiff(names(wl), "Donor"), paste0("n_", setdiff(names(wl), "Donor")))
  w <- w[wl, on = "Donor"]
  K <- c("own_subtype_tumour", "other_subtype_tumour", "normal_named_epithelial", "non_epithelial",
         "n_luminal_lineage", "n_basal_lineage", "n_HER2")
  for (k in K) if (!k %in% names(w)) w[, (k) := 0L]
  w[, tumour_nuclei := own_subtype_tumour + other_subtype_tumour + normal_named_epithelial + non_epithelial]
  for (k in K) w[, (paste0("share_", sub("^n_", "", k))) := round(get(k) / tumour_nuclei, 3)]
  top <- tu[, .N, by = .(Donor, sub = fifelse(st %in% LUM_LIN, "Luminal", fifelse(st %in% HER2_ST, "HER2",
            fifelse(st == "Basal_like_EMT", "Basal", NA_character_))))][!is.na(sub)][order(Donor, -N)][, .SD[1], by = Donor]
  w[top, majority_tumour_subtype := i.sub, on = "Donor"]
  w[, version := tag]; setorder(w, Subtype, Donor)
  cat("\n=== 6b and 6d. Authors' Tumour nuclei per donor,", tag, "===\n")
  print(w[, .(Donor, Subtype, tumour_nuclei, own = share_own_subtype_tumour, other = share_other_subtype_tumour,
              normal_named = share_normal_named_epithelial, non_epi = share_non_epithelial, lum_lin = share_luminal_lineage,
              bas_lin = share_basal_lineage, her2 = share_HER2, majority_tumour_subtype)])
  cat("majority tumour-state subtype matches scmod2 in", w[, sum(majority_tumour_subtype == Subtype, na.rm = TRUE)], "of 15 donors\n")
  print(w[, .(donors = .N, median_own = median(share_own_subtype_tumour), median_normal = median(share_normal_named_epithelial),
              median_non_epi = median(share_non_epithelial), median_luminal_lineage = median(share_luminal_lineage),
              median_basal_lineage = median(share_basal_lineage)), by = Subtype])
  list(w = w, counts = tu[, .N, by = .(Donor, Subtype, state = st)][order(Subtype, Donor, -N)][, version := tag])
}
cp <- list(composition("predGroup_v3", "per nucleus"), composition("state_cluster", "refined-cluster majority"))
fwrite(rbindlist(lapply(cp, `[[`, "w")), file.path(OUT, "posthoc6bd_tumour_composition.csv"))
fwrite(rbindlist(lapply(cp, `[[`, "counts")), file.path(OUT, "posthoc6d_donor_state_counts.csv"))

# 5, refined-cluster majority (the stated sensitivity): each refined cluster takes its majority state, and the
# donor x refined-cluster pseudobulk is summed into lineage arms. Main set only (D2 built it for that set).
rcnt <- readRDS(file.path(D2, "stepD2_authors_gate_donor_refined_cluster_counts.rds"))
rg <- fread(file.path(D2, "stepD2_authors_gate_donor_refined_cluster_groups.csv"))
stopifnot(identical(colnames(rcnt), rg$group), setequal(rg$refined_cluster, majs$Refined))
rg[majs, state := i.predGroup_v3, on = c(refined_cluster = "Refined")]
rg[, arm := fifelse(state %in% LUM_LIN, "luminal", fifelse(state %in% BAS_LIN, "basal", NA_character_))]
cm <- list(lineage_test("5 holdout lineage states, refined-cluster majority, authors_gate", rcnt, rg[!is.na(arm)]),
           lineage_test("5b holdout subtype-concordant nuclei, refined-cluster majority, authors_gate", rcnt,
                        rg[(Subtype == "Luminal" & arm == "luminal") | (Subtype == "Basal" & arm == "basal")]))
tab5 <- rbindlist(c(res5, cm), fill = TRUE)
fwrite(tab5, file.path(OUT, "posthoc5_cellstate_test3.csv"))
fwrite(rg[, .(group, Donor, Subtype, refined_cluster, majority_state = state, arm, nuclei)], file.path(OUT, "posthoc5_refined_cluster_arms.csv"))
cat("\n=== 5, all versions ===\n"); print(tab5)
