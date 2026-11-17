# Build the compact CNV matrices and the oncogene amplification/loss tables, v4. Part of the SCARLET analysis code (04_copy_number).
# Paths and the Slurm account are placeholders; see the repository README.
.libPaths("/path/to/project/R_libs")
suppressMessages({ library(data.table) })
source(file.path(Sys.getenv("SCARLET_ROOT","/path/to/scarlet"),"config","scarlet_paths.R"))
CNV<-file.path(ANALYSIS,"cnv_malignancy"); OUT<-file.path(CNV,"outputs"); set.seed(1)
OUTW<-Sys.getenv("CNV_OUTW", OUT); dir.create(OUTW, recursive=TRUE, showWarnings=FALSE)

ann<-fread(file.path(SCARLET_ROOT,"build","annotation_rna","outputs","cell_annotations.csv"))
ctL<-setNames(ann$celltype_v3, ann$cell)
MALIG<-c("Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR","Basal_like_EMT","HER2_Epithelial","HER2_Luminal")
NORMEPI<-c("Normal_Epithelium_Mixed","Normal_Myoepithelial","Basal_Myoepithelial")
IMMUNE<-c("CD4_T","CD8_T","Treg","NK","B_cell","Plasma","DC","Mast","Cycling_T","Monocyte","Macrophage")
compf<-function(ct) fifelse(ct%in%MALIG,"malignant_epi",fifelse(ct%in%NORMEPI,"normal_epi",fifelse(ct%in%IMMUNE,"immune","other")))
subf<-function(ct) fifelse(ct%in%c("Luminal","Luminal_Proliferating","Luminal_AR_high","Luminal_TamR"),"Luminal",
                   fifelse(ct%in%c("HER2_Luminal","HER2_Epithelial"),"HER2",
                   fifelse(ct=="Basal_like_EMT","Basal",NA_character_)))

# ---- the CNV gate sidecar, for Normal_Epithelium_Mixed only ----
gatef<-file.path(OUT,"normal_epi_gate_v5.csv")
if(!file.exists(gatef)) stop("normal_epi_gate_v5.csv not found; build it before running this")
# Na.strings="" keeps the literal "NA" the builder writes for unscored cells, so the
# three verdicts stay distinguishable as strings instead of collapsing into R's NA.
gate<-fread(gatef, na.strings="", colClasses="character")
gate[is.na(normal_epi_diploid) | normal_epi_diploid=="", normal_epi_diploid:="NA"]
gateL<-setNames(gate$normal_epi_diploid, gate$cell)
cat("gate sidecar rows:",nrow(gate),"\n"); print(table(gate$normal_epi_diploid))

# ---- the v4 input set ----
DIRMAP <-c(I_HT374B1="I_HT374B1_1MB")
dir_of <-function(s) if(s %in% names(DIRMAP)) DIRMAP[[s]] else s
# v5: discovered, not frozen. See cnv_aggregate_v5.R for why the 53-sample freeze was the bug.
dirs<-list.dirs(OUT, recursive=FALSE, full.names=FALSE)
dirs<-dirs[file.exists(file.path(OUT,dirs,"epiAneufinder_results","results_table.tsv"))]
samples<-unique(c(setdiff(dirs, unname(DIRMAP)), names(DIRMAP)))
cat("v5 input samples (discovered):", length(samples), "\n")
cat("v4 input samples:",length(samples),"(I_HT374B1 -> I_HT374B1_1MB, plus T_HT497B1)\n")

readS<-function(s){
  f<-file.path(OUT,dir_of(s),"epiAneufinder_results","results_table.tsv"); if(!file.exists(f))return(NULL)
  r<-suppressWarnings(fread(f)); cells<-grep("^cell-",names(r),value=TRUE)
  list(key=paste0(r[["seq"]],":",r[["start"]]), seq=r[["seq"]], start=as.integer(r[["start"]]),
       ids=sub("^cell-","",cells), M=as.matrix(r[,..cells]))   # 0 loss,1 dip,2 gain
}

# ---- pass 1: common bins ----
common<-NULL; nbins<-integer(0)
for(s in samples){ d<-readS(s); if(is.null(d))next
  nbins[s]<-length(unique(d$key))
  common<-if(is.null(common)) d$key else intersect(common,d$key) }
cat("\n=== BIN GEOMETRY ===\n")
cat("per-sample bin counts, smallest first:\n"); print(head(sort(nbins),8))
cat(sprintf("common bins (intersection over %d samples): %s\n",
            length(nbins), format(length(common), big.mark=",")))
prev<-if (file.exists(file.path(OUT,"cnv_singlecell_matrix_v3.csv"))) fread(file.path(OUT,"cnv_singlecell_matrix_v3.csv"), select=1L) else NULL
cat(sprintf("v3 common bins (from cnv_singlecell_matrix_v3.csv): %s\n",
            format(nrow(prev), big.mark=",")))
bininfo<-NULL

# ---- gene panel with EXPECTED DIRECTION (unchanged from v3.1) ----
AMP<-list(MYC=c("chr8",127735434), MCL1=c("chr1",150547027), MDM4=c("chr1",204516400), CCND1=c("chr11",69641156),
          ERBB2=c("chr17",39688094), FGFR1=c("chr8",38428061), ZNF703=c("chr8",37519305), MDM2=c("chr12",68808000),
          CCNE1=c("chr19",29811000), PIK3CA=c("chr3",179148114), EGFR=c("chr7",55019017), GATA3=c("chr10",8045000))
# BRCA1 (chr17:43044295) was REMOVED from this panel on 2026-09-11. On the 1 Mb grid no sample has a
# bin covering that position, so it emitted nothing here only because onc_key() returned NA and skipped
# it. In v3 it did emit, but from I_HT374B1 alone, which was the one sample run at 100 kb: its rows in
# cnv_oncogene_by_compartment_v3.csv carry that sample's group counts (immune 2492, malignant_epi 5075,
# normal_epi 25) rather than the full compartment. Leaving the gene in the list meant any future
# re-binning finer than 1 Mb would silently resurrect a single-sample artefact as a result.
TSG<-list(TP53=c("chr17",7668402), RB1=c("chr13",48303748), PTEN=c("chr10",87863625), CDKN2A=c("chr9",21967752),
          NF1=c("chr17",31094927), MAP2K4=c("chr17",12020806), PPP2R2A=c("chr8",25296028))
ONCOL<-c(AMP,TSG); DIRV<-c(setNames(rep("amp",length(AMP)),names(AMP)), setNames(rep("TSG",length(TSG)),names(TSG)))
onc_key<-function(chrom,pos,seqv,startv){ j<-which(seqv==chrom & startv<=pos & pos<startv+1e6); if(length(j)) paste0(chrom,":",startv[j[1]]) else NA }

sc_cols<-list(); sc_meta<-list(); psb<-list(); onc<-list()
CAP_PER<-c(malignant_epi=40, normal_epi=18, immune=18)
gate_drop<-data.table(sample=character(), n_nem=integer(), n_false=integer(), n_na=integer())
for(s in samples){
  d<-readS(s); if(is.null(d))next
  idx<-match(common,d$key); M<-d$M[idx,,drop=FALSE]
  if(is.null(bininfo)) bininfo<-data.table(coordkey=common, seq=d$seq[idx], start=d$start[idx])
  ctv<-unname(ctL[d$ids]); comp<-compf(ctv); sub<-subf(ctv)

  # ---- apply the CNV gate to Normal_Epithelium_Mixed before compartment assignment ----
  is_nem<-!is.na(ctv) & ctv=="Normal_Epithelium_Mixed"
  gv<-gateL[d$ids]; gv[is.na(gv)]<-"NA"
  bad<-is_nem & gv!="TRUE"
  gate_drop<-rbind(gate_drop, data.table(sample=s, n_nem=sum(is_nem),
                                         n_false=sum(is_nem & gv=="FALSE"),
                                         n_na=sum(is_nem & gv=="NA")))
  comp[bad]<-"other"

  jm<-which(comp=="malignant_epi")
  if(length(jm)>=20) psb[[s]]<-data.table(coordkey=common, mean=rowMeans(M[,jm,drop=FALSE]-1,na.rm=TRUE))
  # NB: NOT sample(j, k). When a sample has exactly one cell in a compartment, j is a
  # scalar and sample(j, 1) draws from 1:j instead of returning j, so the downsample
  # grabs an arbitrary other cell and files it under the wrong compartment. That trap
  # is live in cnv_viz_matrices.R (v3.1): P33 has one immune cell, and its v3 immune
  # column is in fact some other P33 cell. sample.int on the length is index-safe.
  for(cp in names(CAP_PER)){ j<-which(comp==cp); if(!length(j))next
    j<-j[sample.int(length(j), min(length(j), CAP_PER[cp]))]
    for(cc in j){ nm<-paste0(s,"|",d$ids[cc]); sc_cols[[nm]]<-M[,cc]-1
      sc_meta[[nm]]<-data.table(cell=nm,sample=s,compartment=cp,subtype=sub[cc]) } }
  for(g in names(ONCOL)){ ok<-onc_key(ONCOL[[g]][1],as.numeric(ONCOL[[g]][2]),d$seq,d$start); if(is.na(ok))next
    row<-match(ok,d$key); if(is.na(row))next
    st<-d$M[row,]
    onc[[length(onc)+1]]<-data.table(gene=g,dir=DIRV[g],sample=s,compartment=comp,subtype=sub,
                                     gain=as.integer(st==2),loss=as.integer(st==0)) }
}

cat("\n=== GATE EFFECT on the normal_epi compartment ===\n")
cat(sprintf("Normal_Epithelium_Mixed cells seen in the state matrices: %s\n",
            format(sum(gate_drop$n_nem), big.mark=",")))
cat(sprintf("  dropped, gate FALSE (aneuploid): %s\n", format(sum(gate_drop$n_false), big.mark=",")))
cat(sprintf("  dropped, gate NA (unscored)    : %s\n", format(sum(gate_drop$n_na), big.mark=",")))
print(gate_drop[n_false+n_na > 0][order(-(n_false+n_na))])

# ---- single-cell matrix + per-sample pseudobulk ----
scM<-do.call(cbind,sc_cols); rownames(scM)<-NULL
fwrite(cbind(bininfo[,.(coordkey,seq,start)], as.data.table(scM)), file.path(OUTW,"cnv_singlecell_matrix_v5.csv"))
meta<-rbindlist(sc_meta)
fwrite(meta, file.path(OUTW,"cnv_singlecell_meta_v5.csv"))
cat("\n=== SINGLE-CELL MATRIX ===\n")
cat("v4 single-cell matrix:",nrow(scM),"bins x",ncol(scM),"cells\n")
cat("v5 compartment breakdown:\n"); print(meta[, .N, by=compartment][order(-N)])
cat("v4 cells per sample (min/median/max):",
    min(meta[,.N,by=sample]$N), median(meta[,.N,by=sample]$N), max(meta[,.N,by=sample]$N), "\n")
cat("samples represented:", uniqueN(meta$sample), "\n")
prevmeta<-if (file.exists(file.path(OUT,"cnv_singlecell_meta_v3.csv"))) fread(file.path(OUT,"cnv_singlecell_meta_v3.csv")) else NULL
# v3 is in _deprecated/ and is a regression check, not a dependency. Guarding the whole block,
# not just the read: leaving the USES unguarded is what failed jobs 5285575 and 5285576 after the
# expensive work had already been done.
if (is.null(prevmeta)) {
  cat("\n--- no v3 comparator present, regression check skipped ---\n")
} else {
cat("\n--- v3, for comparison ---\n")
cat("v3 cells:",nrow(prevmeta),"| samples:",uniqueN(prevmeta$sample),"\n")
print(prevmeta[, .N, by=compartment][order(-N)])
}
cat("T_HT497B1 present in v5 meta:", "T_HT497B1" %in% meta$sample, "\n")

P<-copy(bininfo[,.(coordkey,seq,start)])
for(s in names(psb)){ x<-psb[[s]]; P[[s]]<-x$mean[match(P$coordkey, x$coordkey)] }
fwrite(P, file.path(OUTW,"cnv_persample_pseudobulk_v5.csv")); cat("per-sample pseudobulk:",length(psb),"samples\n")

# ---- oncogene tables: direction-aware 'signal' + immune floor ----
O<-rbindlist(onc)
mk<-function(dt) dt[, .(n=.N, pct_gain=round(100*mean(gain,na.rm=TRUE),1), pct_loss=round(100*mean(loss,na.rm=TRUE),1))]
by_comp<-O[compartment%in%c("malignant_epi","normal_epi","immune"), mk(.SD), by=.(gene,dir,compartment)]
by_comp[, signal := fifelse(dir=="amp", pct_gain, pct_loss)]
flo<-by_comp[compartment=="immune", .(gene, floor=signal)]
by_comp<-merge(by_comp, flo, by="gene", all.x=TRUE)[, signal_over_floor := round(signal-floor,1)][order(gene,compartment)]
fwrite(by_comp, file.path(OUTW,"cnv_oncogene_by_compartment_v5.csv"))
by_sub<-O[compartment=="malignant_epi" & !is.na(subtype), mk(.SD), by=.(gene,dir,subtype)]
by_sub[, signal := fifelse(dir=="amp", pct_gain, pct_loss)]
fwrite(by_sub[order(gene,subtype)], file.path(OUTW,"cnv_oncogene_by_subtype_v5.csv"))

cat("\n=== ONCOGENE TABLES ===\n")
cat("by_comp rows:",nrow(by_comp),"| by_sub rows:",nrow(by_sub),"\n")
prevcf<-file.path(OUT,"cnv_oncogene_by_compartment_v3.csv")
if (!file.exists(prevcf)) {
  cat("\nno v3 oncogene comparator present, skipping that regression check\n")
  print(by_comp[compartment=="malignant_epi"][order(-signal_over_floor)])
} else {
cat("\nmalignant_epi signal over the immune floor, v5 vs v3:\n")
prevc<-fread(prevcf)
m<-merge(by_comp[compartment=="malignant_epi", .(gene,dir,n_v5=n,sig_v5=signal,over_v5=signal_over_floor)],
         prevc[compartment=="malignant_epi", .(gene,n_v3=n,sig_v3=signal,over_v3=signal_over_floor)],
         by="gene", all=TRUE)
print(m[order(-over_v5)])
}
cat("\nDONE_VIZ_V5\n")
