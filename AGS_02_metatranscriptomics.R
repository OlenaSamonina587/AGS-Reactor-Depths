# 02_metatranscriptomics.R
# Fits RNA-only and carrier-MAG-offset DESeq2 models, performs parent-aware metatranscriptomic PCA/permutation analyses, exports annotated RNA supplementary tables, and draws RNA functional-gene figures.
# The DNA-only fits supply the offset covariate and are also reusable by 03_metagenomics.R.

DATA_DIR <- normalizePath(Sys.getenv("AGS_DATA_DIR", unset = "."), winslash = "/", mustWork = TRUE)
RESULTS_DIR <- file.path(DATA_DIR, "results")
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

# Supplementary-table options (DESeq2 and figures are unaffected).
TABLE_EXPORT_FORMAT <- tolower(Sys.getenv("AGS_TABLE_EXPORT_FORMAT", unset = "xlsx"))
TABLE_FORCE_REBUILD <- tolower(Sys.getenv("AGS_FORCE_TABLE_REBUILD", unset = "false")) == "true"
if (!TABLE_EXPORT_FORMAT %in% c("xlsx", "csv")) stop("AGS_TABLE_EXPORT_FORMAT must be xlsx or csv")

# RNA-only, MAG-only, and DNA-offset DESeq2 models (shared fitted results)
local({
BASE <- DATA_DIR
RNA_FILE <- file.path(BASE, "RNA_NOTnorm_CLEAN.xlsx")
DNA_FILE <- file.path(BASE, "metag_otutable_GTDB_filtered_bacteria.xlsx")
RNA_META <- file.path(BASE, "metadata_RNA1.xlsx")
DNA_META <- file.path(BASE, "metag_metadata_GTDB1.xlsx")
MAP_FILE <- file.path(BASE, "AGS_AB", "map.csv") # verified prior gene/MAG map
OUT <- file.path(RESULTS_DIR, "AGS_FIN5")

ALPHA <- 0.05
MIN_RNA <- 10L      # RNA filter: inclusive >=10 raw counts
RNA_N_DEPTH <- 2L   # >=2 Top OR >=2 Bottom
MIN_DNA <- 1L       # MAG-only DNA filter: inclusive >=1 raw count
DNA_N_DEPTH <- 2L   # >=2 Top AND >=2 Bottom
MIN_OFF_DNA <- 1L   # offset: >=1 MAG DNA count in EVERY matched parent
VERSION <- "AGS_FIN5_v1_RNA_10_2_OR_DNA_1_2_AND_OFFSET_1_ALL6"
PHASES <- c("Anaerobic", "Aerobic")
AGGS <- c("Floc", "Small", "Medium", "Large")
SAVE_FITS <- FALSE  # TRUE saves very large DESeq2 fitted objects as fit.rds

Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
options(mc.cores=1L)
for (p in c("readxl", "data.table")) {
  if (!requireNamespace(p, quietly=TRUE))
    stop("Missing R package: ", p)
}
if (!requireNamespace("DESeq2", quietly=TRUE)) stop("DESeq2 is required; install using BiocManager")
suppressPackageStartupMessages(library(DESeq2))
data.table::setDTthreads(1L)
if (requireNamespace("BiocParallel", quietly=TRUE))
  BiocParallel::register(BiocParallel::SerialParam())
dir.create(OUT, showWarnings=FALSE, recursive=TRUE)

say <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), " | ", ..., "\n", sep="")
  flush.console()
}
sig <- function(f) {
  if (!file.exists(f)) stop("Required file is missing: ", f)
  i <- file.info(f)
  list(path=normalizePath(f, winslash="/", mustWork=TRUE),
       size=as.numeric(i$size), mtime=as.numeric(i$mtime))
}
put_csv <- function(x, f) {
  dir.create(dirname(f), recursive=TRUE, showWarnings=FALSE)
  temp <- paste0(f, ".tmp")
  data.table::fwrite(x, temp, na="", nThread=1L)
  if (file.exists(f)) unlink(f)
  if (!file.rename(temp, f)) stop("Could not save: ", f)
}
put_rds <- function(x, f) {
  temp <- paste0(f, ".tmp")
  saveRDS(x, temp, compress=FALSE)
  if (file.exists(f)) unlink(f)
  if (!file.rename(temp, f)) stop("Could not save: ", f)
}
read_tab <- function(f) {
  as.data.frame(data.table::fread(f, nThread=1L, showProgress=FALSE))
}

read_counts <- function(f, typ) {
  say("Reading ", typ, " Excel file: ", basename(f))
  z <- as.data.frame(readxl::read_excel(f, sheet=1, .name_repair="minimal"),
                     check.names=FALSE)
  if (ncol(z)<7L) stop(typ, ": expected feature IDs plus sample columns")
  ids <- trimws(as.character(z[[1L]]))
  sam <- trimws(names(z)[-1L])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop(typ, ": missing or duplicated feature IDs")
  if (anyNA(sam) || any(!nzchar(sam)) || anyDuplicated(sam))
    stop(typ, ": missing or duplicated sample names")
  xx <- lapply(z[-1L], function(q) suppressWarnings(as.numeric(as.character(q))))
  m <- do.call(cbind, xx)
  dimnames(m) <- list(ids, sam)
  if (any(!is.finite(m)) || any(m<0) || any(abs(m-round(m))>1e-7) ||
      any(m>.Machine$integer.max))
    stop(typ, ": data must be nonnegative, unrounded INTEGER raw counts")
  storage.mode(m) <- "integer"
  if (typ=="DNA") m <- m[!tolower(rownames(m)) %in%
                             c("unmapped", "unassigned"),,drop=FALSE]
  m
}
get_counts <- function(f, typ) {
  cache <- file.path(OUT, paste0("raw_", if (typ=="RNA") "r" else "d", ".rds"))
  ss <- sig(f)
  if (file.exists(cache)) {
    o <- tryCatch(readRDS(cache), error=function(e) NULL)
    if (is.list(o) && identical(o$source, ss) && is.matrix(o$counts)) {
      say("Using unchanged cached ", typ, " raw counts")
      return(o$counts)
    }
  }
  m <- read_counts(f, typ)
  put_rds(list(source=ss, counts=m), cache)
  m
}

make_pairs <- function(ph, ag) {
  ids <- c("3", "6", "9", "1", "4", "7")
  dep <- c(rep("Bottom",3), rep("Top",3))
  da <- switch(ag, Floc="Floc", Small="Small", Medium="Medi", Large="Large")
  dp <- if (ph=="Anaerobic") "AN" else "O"
  data.frame(Phase=ph, Aggregate=ag, Depth=dep, Parent=ids,
    RNA=paste(ph,dep,ag,ids,sep="_"),
    DNA=paste0("X",ids,".",dp,".",da,".MAGs.GTDB"),
    stringsAsFactors=FALSE)
}
st_name <- function(ph, ag) paste0(if (ph=="Anaerobic") "AN" else "AE", "_",
  switch(ag, Floc="F", Small="S", Medium="M", Large="L"))
norm_phase <- function(v) {
  v <- tolower(trimws(as.character(v)))
  ifelse(v %in% c("an", "anaerobic"), "Anaerobic",
    ifelse(v %in% c("ae", "o", "aerobic"), "Aerobic", NA_character_))
}
norm_depth <- function(v) {
  v <- tolower(trimws(as.character(v)))
  ifelse(v %in% c("bottom", "lower", "layer_bottom"), "Bottom",
    ifelse(v %in% c("top", "upper", "layer_top"), "Top", NA_character_))
}
norm_agg <- function(v) {
  v <- tolower(trimws(as.character(v)))
  ifelse(v %in% c("floc", "flocs", "f", "1_floc"), "Floc",
    ifelse(v %in% c("small", "sg", "small granules", "2_small"), "Small",
    ifelse(v %in% c("medium", "medi", "mg", "medium granules", "3_medium", "3_medi"), "Medium",
    ifelse(v %in% c("large", "lg", "large granules", "4_large"), "Large", NA_character_))))
}
check_meta <- function(f, pairs, typ) {
  z <- as.data.frame(readxl::read_excel(f, sheet=1, .name_repair="minimal"),
                     check.names=FALSE)
  key <- intersect(c("Count_column", "Sample_name"), names(z))
  if (!length(key)) stop(typ, " metadata needs Count_column or Sample_name")
  v <- trimws(as.character(z[[key[1L]]]))
  if (anyDuplicated(v)) stop(typ, " metadata duplicates sample IDs")
  wanted <- if (typ=="RNA") pairs$RNA else pairs$DNA
  ix <- match(wanted, v)
  if (anyNA(ix)) stop(typ, " metadata missing: ", paste(wanted[is.na(ix)],collapse=", "))
  checks <- list(Phase=list(norm_phase,pairs$Phase),
                 Depth=list(norm_depth,pairs$Depth),
                 Layer=list(norm_depth,pairs$Depth),
                 Aggregate=list(norm_agg,pairs$Aggregate))
  for (k in intersect(names(checks), names(z))) {
    observed <- checks[[k]][[1L]](z[[k]][ix])
    if (anyNA(observed) || !identical(unname(observed),unname(checks[[k]][[2L]])))
      stop(typ, " metadata mismatch in ", k, "; check sample pairing")
  }
  TRUE
}

make_map <- function(rna_ids, dna_ids) {
  has_colon <- grepl(":", rna_ids, fixed=TRUE)
  carrier <- rep(NA_character_, length(rna_ids))
  carrier[has_colon] <- sub("^.*:", "", rna_ids[has_colon])
  mapped <- ifelse(!is.na(carrier) & carrier %in% dna_ids, carrier, NA_character_)
  qual <- rep(NA_character_, length(rna_ids))
  magqual <- rep(NA_character_, length(rna_ids))
  if (file.exists(MAP_FILE)) {
    prev <- read_tab(MAP_FILE)
    if (!all(c("Gene","Matched_DNA_MAG") %in% names(prev)))
      stop("Existing AGS_AB/map.csv missing Gene / Matched_DNA_MAG")
    if (anyDuplicated(prev$Gene)) stop("Duplicated Gene IDs in AGS_AB/map.csv")
    idx <- match(rna_ids, prev$Gene)
    pm <- as.character(prev$Matched_DNA_MAG[idx])
    pm[!nzchar(pm) | is.na(pm)] <- NA_character_
    disagree <- !is.na(pm) & !is.na(mapped) & pm != mapped
    if (any(disagree)) stop("Original MAG mapping conflicts with gene-ID suffix")
    mapped[is.na(mapped) & !is.na(pm) & pm %in% dna_ids] <- pm[
      is.na(mapped) & !is.na(pm) & pm %in% dna_ids]
    if ("Gene_quality" %in% names(prev)) qual <- prev$Gene_quality[idx]
    if ("MAG_quality" %in% names(prev)) magqual <- prev$MAG_quality[idx]
  }
  data.frame(Gene=rna_ids, Carrier_MAG=carrier, Matched_MAG=mapped,
             Gene_quality=qual, MAG_quality=magqual,
             stringsAsFactors=FALSE)
}

pass_filter <- function(m, depth, assay=c("RNA", "DNA")) {
  assay <- match.arg(assay)
  if (ncol(m) != 6L || length(depth) != 6L ||
      sum(depth == "Top") != 3L || sum(depth == "Bottom") != 3L)
    stop("Each contrast must contain exactly 3 Top and 3 Bottom samples")
  if (assay == "RNA") {
    top_ok <- rowSums(m[,depth == "Top",drop=FALSE] >= MIN_RNA) >= RNA_N_DEPTH
    bot_ok <- rowSums(m[,depth == "Bottom",drop=FALSE] >= MIN_RNA) >= RNA_N_DEPTH
    return(top_ok | bot_ok)
  }
  top_ok <- rowSums(m[,depth == "Top",drop=FALSE] >= MIN_DNA) >= DNA_N_DEPTH
  bot_ok <- rowSums(m[,depth == "Bottom",drop=FALSE] >= MIN_DNA) >= DNA_N_DEPTH
  top_ok & bot_ok
}
get_sf <- function(m, dep, lab) {
  if (nrow(m)<2L) stop(lab, ": too few features for poscounts")
  cd <- S4Vectors::DataFrame(Depth=factor(dep,levels=c("Bottom","Top")),
                             row.names=colnames(m))
  d <- DESeq2::DESeqDataSetFromMatrix(m, cd, design=~Depth)
  d <- DESeq2::estimateSizeFactors(d, type="poscounts")
  v <- as.numeric(DESeq2::sizeFactors(d))
  if (any(!is.finite(v)) || any(v<=0))
    stop(lab, ": poscounts produced invalid size factors")
  v <- v / exp(mean(log(v)))
  names(v) <- colnames(m)
  v
}
make_coldata <- function(m, dep) {
  S4Vectors::DataFrame(Depth=factor(dep,levels=c("Bottom","Top")),
                        row.names=colnames(m))
}

base_signature <- list(version=VERSION, RNA=sig(RNA_FILE), DNA=sig(DNA_FILE),
  RNA_META=sig(RNA_META), DNA_META=sig(DNA_META),
  MAP=if (file.exists(MAP_FILE)) sig(MAP_FILE) else "derived_from_gene_suffix",
  RNA_FILTER=list(count_ge=MIN_RNA, min_per_depth=RNA_N_DEPTH, logic="OR"),
  MAG_DNA_FILTER=list(count_ge=MIN_DNA, min_per_depth=DNA_N_DEPTH, logic="AND"),
  OFFSET_DNA_FILTER=list(min_each_of_six=MIN_OFF_DNA),
  alpha=ALPHA, DESeq2=as.character(packageVersion("DESeq2")))

run_fit <- function(m, dep, sfR, sfD, ph, ag, assay, mapping=NULL,
                    dna_all=NULL, dna_keep=NULL, rna_result=NULL, dna_result=NULL) {
  st <- st_name(ph,ag)
  dir <- file.path(OUT,st,assay)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  resfile <- file.path(dir,"res.csv")
  donefile <- file.path(dir,"done.rds")
  fingerprint <- list(inputs=base_signature, phase=ph, aggregate=ag, assay=assay,
    RNA_SF=unname(sfR), DNA_SF=unname(sfD),
    RNA_cols=if (assay=="D") NULL else colnames(m),
    DATA_cols=colnames(m))
  if (file.exists(resfile) && file.exists(donefile)) {
    old <- tryCatch(readRDS(donefile),error=function(e)NULL)
    if (is.list(old) && isTRUE(old$complete) &&
        identical(old$fingerprint, fingerprint)) {
      say("SKIP saved ",st,"/",assay)
      return(invisible(old))
    }
  }
  start <- proc.time()[["elapsed"]]
  say("START ",st,"/",assay,": ",nrow(m)," features")
  if (nrow(m)<2L) stop(st,"/",assay,": fewer than 2 eligible genes/MAGs")
  dds <- DESeq2::DESeqDataSetFromMatrix(m, make_coldata(m,dep),design=~Depth)
  if (assay=="O") {
    if (is.null(dna_all) || is.null(mapping)) stop("Offset requires DNA and mapping")
    mag_ix <- match(mapping$Matched_MAG,rownames(dna_all))
    if (anyNA(mag_ix)) stop("Offset mapping contains absent DNA MAG")
    dna_mat <- dna_all[mag_ix,,drop=FALSE]
    colnames(dna_mat) <- colnames(m)
    rownames(dna_mat) <- rownames(m)
    if (any(dna_mat<MIN_OFF_DNA)) stop("Offset DNA coverage filter not satisfied")
    dna_n <- sweep(dna_mat,2L,sfD,"/")
    dna_center <- exp(rowMeans(log(dna_n)))
    relative_D <- dna_n/dna_center
    nf <- sweep(relative_D,2L,sfR,"*")
    if (any(!is.finite(nf)) || any(nf<=0) ||
        !identical(dimnames(nf),dimnames(m)))
      stop("Invalid gene-specific RNA+DNA offset factors")
    if (max(abs(rowMeans(log(nf))))>1e-7)
      stop("DNA offset factors are not correctly centered")
    DESeq2::normalizationFactors(dds) <- nf
  } else {
    DESeq2::sizeFactors(dds) <- if (assay=="R") sfR else sfD
  }
  fit <- DESeq2::DESeq(dds, test="Wald", fitType="parametric", parallel=FALSE,
                     minReplicatesForReplace=Inf, quiet=TRUE)
  out <- DESeq2::results(fit, contrast=c("Depth","Top","Bottom"),
                         alpha=ALPHA, independentFiltering=TRUE, parallel=FALSE)
  df <- as.data.frame(out)
  df$Feature <- rownames(df)
  df$Phase <- ph; df$Aggregate <- ag; df$Assay <- assay
  df$Direction <- ifelse(is.na(df$log2FoldChange),"NA",
                         ifelse(df$log2FoldChange>0,"Top",
                         ifelse(df$log2FoldChange<0,"Bottom","Zero")))
  df$Significant <- !is.na(df$padj) & df$padj<ALPHA
  filter_min <- if (assay == "D") MIN_DNA else MIN_RNA
  df$Filter_count_threshold <- filter_min
  df$N_B_passing_threshold <- rowSums(m[,1:3,drop=FALSE] >= filter_min)
  df$N_T_passing_threshold <- rowSums(m[,4:6,drop=FALSE] >= filter_min)
  df$N_all_passing_threshold <- df$N_B_passing_threshold + df$N_T_passing_threshold
  df$Raw_B <- rowSums(m[,1:3,drop=FALSE])
  df$Raw_T <- rowSums(m[,4:6,drop=FALSE])
  df$Dispersion <- DESeq2::dispersions(fit)
  if (assay %in% c("R","O")) {
    mm <- mapping[match(df$Feature,mapping$Gene),,drop=FALSE]
    df$Carrier_MAG <- mm$Matched_MAG
    df$Gene_quality <- mm$Gene_quality
    df$MAG_quality <- mm$MAG_quality
  } else {
    df$Carrier_MAG <- df$Feature
  }
  if (assay=="O") {
    df$DNA_min_raw <- apply(dna_mat,1L,min)
    df$Flag_DNA_min_below10 <- df$DNA_min_raw < 10L
    df$DNA_max_min <- apply(dna_n,1L,max)/apply(dna_n,1L,min)
    df$DNA_B_norm <- rowMeans(dna_n[,1:3,drop=FALSE])
    df$DNA_T_norm <- rowMeans(dna_n[,4:6,drop=FALSE])
    df$DNA_log2FC_descriptive <- log2(df$DNA_T_norm/df$DNA_B_norm)
    df$Flag_DNA_range50 <- df$DNA_max_min>50
    if (!is.null(rna_result)) {
      ii <- match(df$Feature,rna_result$Feature)
      df$RNA_only_log2FC <- rna_result$log2FoldChange[ii]
      df$RNA_only_padj <- rna_result$padj[ii]
    }
    if (!is.null(dna_result)) {
      ii <- match(df$Carrier_MAG,dna_result$Feature)
      df$MAG_DNA_log2FC <- dna_result$log2FoldChange[ii]
      df$MAG_DNA_padj <- dna_result$padj[ii]
    }
  }
  put_csv(df,resfile)
  if (SAVE_FITS) put_rds(fit,file.path(dir,"fit.rds"))
  completed <- list(complete=TRUE, fingerprint=fingerprint,
                    N_tested=nrow(df), N_sig=sum(df$Significant))
  put_rds(completed,donefile)
  seconds <- round(proc.time()[["elapsed"]]-start,1)
  say("SAVED ",st,"/",assay,": tested=",nrow(df),
      ", significant=",sum(df$Significant),", secs=",seconds)
  invisible(completed)
}

RALL <- get_counts(RNA_FILE,"RNA")
DALL <- get_counts(DNA_FILE,"DNA")
all_pairs <- do.call(rbind, lapply(PHASES,function(ph)
  do.call(rbind,lapply(AGGS,function(ag)make_pairs(ph,ag)))))
if (any(!all_pairs$RNA %in% colnames(RALL)))
  stop("Missing RNA columns: ",paste(all_pairs$RNA[!all_pairs$RNA %in% colnames(RALL)],collapse=", "))
if (any(!all_pairs$DNA %in% colnames(DALL)))
  stop("Missing DNA columns: ",paste(all_pairs$DNA[!all_pairs$DNA %in% colnames(DALL)],collapse=", "))
check_meta(RNA_META,all_pairs,"RNA")
check_meta(DNA_META,all_pairs,"DNA")

mapping <- make_map(rownames(RALL),rownames(DALL))
say("RNA genes: ",nrow(RALL),"; MAGs: ",nrow(DALL),
    "; RNA genes with matching DNA MAG: ",sum(!is.na(mapping$Matched_MAG)))

strata <- list()
for (ph in PHASES) for (ag in AGGS) {
  st <- st_name(ph,ag)
  ps <- make_pairs(ph,ag)
  rr <- RALL[,ps$RNA,drop=FALSE]
  dd <- DALL[,ps$DNA,drop=FALSE]
  if (any(colSums(rr)<=0) || any(colSums(dd)<=0))
    stop(st,": a sample has zero raw counts")
  keepR <- pass_filter(rr,ps$Depth,"RNA")
  keepD <- pass_filter(dd,ps$Depth,"DNA")
  if (sum(keepR)<2 || sum(keepD)<2)
    stop(st,": too few features after RNA/MAG count filters")
  rF <- rr[keepR,,drop=FALSE]
  dF <- dd[keepD,,drop=FALSE]
  sfR <- get_sf(rF,ps$Depth,paste(st,"RNA"))
  sfD <- get_sf(dF,ps$Depth,paste(st,"DNA"))
  strata[[st]] <- list(ph=ph,ag=ag,ps=ps,rF=rF,dF=dF,dd=dd,
                       sfR=sfR,sfD=sfD)
  say(st,": RNA filtered (10 in 2 Top OR 2 Bottom)=",nrow(rF)," / ",nrow(rr),
      "; DNA filtered (1 in 2 Top AND 2 Bottom)=",nrow(dF)," / ",nrow(dd))
}

for (st in names(strata)) {
  x <- strata[[st]]
  run_fit(x$rF,x$ps$Depth,x$sfR,x$sfD,x$ph,x$ag,"R",
          mapping=mapping)
  run_fit(x$dF,x$ps$Depth,x$sfR,x$sfD,x$ph,x$ag,"D")
}
say("All 16 primary RNA-only and MAG-DNA-only analyses saved.")

for (st in names(strata)) {
  x <- strata[[st]]
  ix <- match(rownames(x$rF),mapping$Gene)
  mapR <- mapping[ix,,drop=FALSE]
  dIdx <- match(mapR$Matched_MAG,rownames(x$dd))
  has <- !is.na(dIdx)
  dnaOK <- rowSums(x$dd >= MIN_OFF_DNA)==6L
  allow <- rep(FALSE,nrow(mapR))
  allow[has] <- dnaOK[dIdx[has]]
  if (sum(allow)<20L) {
    say("SKIPPING ",st," offset: fewer than 20 eligible genes")
    next
  }
  m <- x$rF[allow,,drop=FALSE]
  m_map <- mapR[allow,,drop=FALSE]
  oldR <- read_tab(file.path(OUT,st,"R","res.csv"))
  oldD <- read_tab(file.path(OUT,st,"D","res.csv"))
  run_fit(m,x$ps$Depth,x$sfR,x$sfD,x$ph,x$ag,"O",mapping=m_map,
          dna_all=x$dd,rna_result=oldR,dna_result=oldD)
}

say("DONE. Results: ",OUT)
say("R = RNA-only; D = MAG DNA-only; O = RNA + carrier MAG DNA offset")
say("Read each stratum/assay/res.csv for results")
})

# RNA PCA and parent-aware multivariate supplementary tables
local({
DATA_DIR <- DATA_DIR
FONT_FAMILY <- "Times New Roman"
RNA_FILE <- file.path(DATA_DIR, "RNA_NOTnorm_CLEAN.xlsx")
META_FILE <- file.path(DATA_DIR, "metadata_RNA1.xlsx")
OUT <- file.path(RESULTS_DIR, "RNA_PCA")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

AGGREGATE_PERMUTATIONS <- 4999L   # 4999 random blocked relabelings + observed
RANDOM_SEED <- 20261122L
PARENT_ID_COLUMN <- NULL        # Use metadata field name if IDs not sample suffix
ENFORCE_KNOWN_PARENT_NUMBERS <- TRUE # Top: 1,4,7; Bottom: 3,6,9

PHASES <- c("Anaerobic", "Aerobic")
AGGS <- c("F", "SG", "MG", "LG")
AGG_COLORS <- c(F="#4B8CFF", SG="#00A835", MG="#E53E3E", LG="#FF8C00")
AGG_LABELS <- c(F="Flocs", SG="Small granules", MG="Medium granules", LG="Large granules")
DEPTH_SHAPES <- c(Top=16, Bottom=17)
LOCATION_LABELS <- c(Top="Top (4.5 m)", Bottom="Bottom (0.5 m)")
POINT_SIZE <- 5.2

cran <- c("readxl", "ggplot2", "patchwork", "vegan", "openxlsx")
missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_cran)) stop("Missing R packages: ", paste(missing_cran, collapse=", "))
if (!requireNamespace("DESeq2", quietly=TRUE)) stop("DESeq2 is required; install using BiocManager")
for (pkg in c(cran,"DESeq2")) {
  if (!requireNamespace(pkg, quietly=TRUE)) stop("Required package missing: ",pkg)
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
if (.Platform$OS.type == "windows") {
  try(grDevices::windowsFonts(
    "Times New Roman" = grDevices::windowsFont("Times New Roman")),
    silent = TRUE)
}
set.seed(RANDOM_SEED)
options(mc.cores=1L)
if (requireNamespace("BiocParallel", quietly=TRUE))
  BiocParallel::register(BiocParallel::SerialParam())

if (!file.exists(RNA_FILE)) stop("RNA count file missing: ",RNA_FILE)
if (!file.exists(META_FILE)) stop("RNA metadata missing: ",META_FILE)
message("Reading raw RNA counts and metadata...")
raw <- as.data.frame(readxl::read_excel(RNA_FILE, sheet=1, .name_repair="minimal"),
                     check.names=FALSE)
meta <- as.data.frame(readxl::read_excel(META_FILE, sheet=1, .name_repair="minimal"),
                      check.names=FALSE)
if (ncol(raw)<3L) stop("Count table must contain a feature ID and sample columns")
if (!all(c("Sample_name","Aggregate","Phase","Layer") %in% names(meta)))
  stop("Metadata must contain Sample_name, Aggregate, Phase, and Layer columns")
meta$Sample_name <- trimws(as.character(meta$Sample_name))
if (anyNA(meta$Sample_name) || any(!nzchar(meta$Sample_name)) || anyDuplicated(meta$Sample_name))
  stop("Metadata sample IDs must be unique and nonempty")

sample_cols <- names(raw)[-1L]
sample_cols <- sample_cols[sample_cols %in% meta$Sample_name]
if (!length(sample_cols)) stop("No count columns matched metadata Sample_name")
if (anyDuplicated(sample_cols)) stop("Duplicate sample columns in RNA count table")
if (length(sample_cols) != 48L) stop("Expected exactly 48 RNA sample columns; found ",length(sample_cols))

ids <- trimws(as.character(raw[[1L]]))
if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
  stop("Gene IDs in first column must be unique and nonmissing")
counts <- as.matrix(raw[,sample_cols,drop=FALSE])
suppressWarnings(storage.mode(counts) <- "numeric")
if (anyNA(counts) || any(!is.finite(counts)) || any(counts<0) ||
    any(abs(counts-round(counts))>1e-7) || any(counts>.Machine$integer.max))
  stop("RNA input must be nonnegative, finite, unnormalized INTEGER gene counts")
storage.mode(counts) <- "integer"
rownames(counts) <- ids
meta <- meta[match(sample_cols,meta$Sample_name),,drop=FALSE]
rownames(meta) <- meta$Sample_name
stopifnot(identical(colnames(counts),rownames(meta)))

agg_map <- c("1_Floc"="F","2_Small"="SG","3_Medium"="MG","4_Large"="LG",
             "Floc"="F","Flocs"="F","Small"="SG","Medium"="MG","Large"="LG",
             "F"="F","SG"="SG","MG"="MG","LG"="LG")
meta$Aggregate <- unname(agg_map[trimws(as.character(meta$Aggregate))])
meta$Phase <- trimws(as.character(meta$Phase))
meta$Depth <- trimws(as.character(meta$Layer))
if (anyNA(meta$Aggregate) || any(!meta$Phase %in% PHASES) ||
    any(!meta$Depth %in% c("Top","Bottom")))
  stop("Unexpected Phase, Aggregate, or Layer labels in metadata")
meta$Aggregate <- factor(meta$Aggregate,levels=AGGS)
meta$Depth <- factor(meta$Depth,levels=c("Top","Bottom"))
meta$Phase <- factor(meta$Phase,levels=PHASES)

if (is.null(PARENT_ID_COLUMN)) {
  if (any(!grepl("_[0-9]+$",meta$Sample_name)))
    stop("Cannot obtain parent ID from trailing sample number; set PARENT_ID_COLUMN")
  meta$Parent <- sub("^.*_([0-9]+)$", "\\1", meta$Sample_name)
} else {
  if (!PARENT_ID_COLUMN %in% names(meta)) stop("Parent ID column not found")
  meta$Parent <- trimws(as.character(meta[[PARENT_ID_COLUMN]]))
}
if (anyNA(meta$Parent) || any(!nzchar(meta$Parent))) stop("Missing parent IDs")

for (ph in PHASES) {
  m <- meta[meta$Phase==ph,,drop=FALSE]
  if (nrow(m)!=24L) stop(ph,": expected 24 samples; found ",nrow(m))
  parents <- unique(m$Parent)
  top_par <- unique(m$Parent[m$Depth=="Top"])
  bot_par <- unique(m$Parent[m$Depth=="Bottom"])
  if (length(parents)!=6L || length(top_par)!=3L || length(bot_par)!=3L ||
      length(intersect(top_par,bot_par)))
    stop(ph,": expected six distinct parent buckets, three at each depth")
  tb <- table(m$Parent,m$Aggregate)
  if (!identical(dim(tb),c(6L,4L)) || any(tb!=1L))
    stop(ph,": every parent must contain exactly one of F, SG, MG, LG")
  parent_depth_n <- tapply(as.character(m$Depth),m$Parent,function(x) length(unique(x)))
  if (any(parent_depth_n!=1L)) stop(ph,": a parent has inconsistent depth labels")
  if (ENFORCE_KNOWN_PARENT_NUMBERS && is.null(PARENT_ID_COLUMN)) {
    if (!setequal(top_par,c("1","4","7")) || !setequal(bot_par,c("3","6","9")))
      stop(ph,": parent number/depth mismatch. Expected Top=1,4,7; Bottom=3,6,9")
  }
}
message("Verified: 24 RNA fractions/phase from six independent sampling buckets/phase.")

perm_combinations_3of6 <- combn(6L,3L)

calc_depth_f <- function(Z, depth) {
  Z <- as.matrix(Z)
  depth <- as.character(depth)
  if (nrow(Z)!=6L || sum(depth=="Top")!=3L || sum(depth=="Bottom")!=3L)
    stop("Depth test requires six profiles: three Top and three Bottom")
  grand <- colMeans(Z)
  ss_total <- sum(sweep(Z,2L,grand,"-")^2)
  cent_top <- colMeans(Z[depth=="Top",,drop=FALSE])
  cent_bot <- colMeans(Z[depth=="Bottom",,drop=FALSE])
  ss_between <- 3*sum((cent_top-grand)^2) + 3*sum((cent_bot-grand)^2)
  ss_within <- max(0,ss_total-ss_between)
  pseudoF <- if (ss_within>0) (ss_between/1)/(ss_within/4) else Inf
  c(F=pseudoF,R2=if(ss_total>0) ss_between/ss_total else NA_real_)
}

exact_depth_permanova <- function(Z,depth) {
  observed <- calc_depth_f(Z,depth)
  permF <- vapply(seq_len(ncol(perm_combinations_3of6)),function(j) {
    lab <- rep("Bottom",6L)
    lab[perm_combinations_3of6[,j]] <- "Top"
    unname(calc_depth_f(Z,lab)["F"])
  },numeric(1))
  p <- mean(permF >= unname(observed["F"]) - 1e-8)
  c(Pseudo_F=unname(observed["F"]),R_squared=unname(observed["R2"]),
    P_value=p,Permutations=20)
}

calc_disp_f <- function(d,lab) {
  grp <- factor(lab, levels=c("Top","Bottom"))
  bd <- suppressWarnings(vegan::betadisper(d,group=grp,type="median",bias.adjust=TRUE))
  y <- as.numeric(bd$distances)
  gmean <- mean(y)
  bmean <- tapply(y,grp,mean)
  ssb <- sum(as.numeric(table(grp))*(bmean-gmean)^2)
  ssw <- sum((y-as.numeric(bmean[as.character(grp)]))^2)
  F <- if(ssw>1e-10) (ssb/1)/(ssw/4) else if(ssb>1e-10) Inf else 0
  c(F=F,Mean_Top=unname(bmean["Top"]),Mean_Bottom=unname(bmean["Bottom"]))
}
exact_depth_permdisp <- function(Z,depth) {
  depth <- as.character(depth)
  d <- stats::dist(Z,method="euclidean")
  obs <- calc_disp_f(d,depth)
  permF <- vapply(seq_len(ncol(perm_combinations_3of6)),function(j) {
    lab <- rep("Bottom",6L)
    lab[perm_combinations_3of6[,j]] <- "Top"
    unname(calc_disp_f(d,lab)["F"])
  },numeric(1))
  c(Pseudo_F=unname(obs["F"]),P_value=mean(permF >= unname(obs["F"])-1e-8),
    Mean_distance_Top=unname(obs["Mean_Top"]),
    Mean_distance_Bottom=unname(obs["Mean_Bottom"]),
    Permutations=20)
}

make_parent_means <- function(Z,md) {
  P <- rowsum(Z,group=as.character(md$Parent),reorder=TRUE)
  counts_par <- table(as.character(md$Parent))
  P <- sweep(P,1L,as.numeric(counts_par[rownames(P)]),"/")
  pm <- md[match(rownames(P),as.character(md$Parent)),
           c("Parent","Depth","Phase"),drop=FALSE]
  rownames(pm) <- pm$Parent
  stopifnot(identical(rownames(P),rownames(pm)))
  list(Z=P,meta=pm)
}

blocked_aggregate_permanova <- function(Z, md, B=AGGREGATE_PERMUTATIONS) {
  parent <- as.character(md$Parent)
  aggregate <- as.character(md$Aggregate)
  if (nrow(Z)!=24L || length(unique(parent))!=6L ||
      !setequal(unique(aggregate),AGGS)) stop("Invalid balanced aggregate design")
  Zc <- Z
  blocks <- split(seq_len(nrow(Z)),parent)
  if(any(lengths(blocks)!=4L)) stop("Expected four fractions per parent")
  for (ii in blocks) Zc[ii,] <- sweep(Z[ii,,drop=FALSE],2L,colMeans(Z[ii,,drop=FALSE]),"-")
  G <- tcrossprod(Zc)  # only 24x24 regardless of number of RNA genes
  ss_after_parent <- sum(diag(G))
  grand <- colMeans(Z)
  ss_total <- sum(sweep(Z,2L,grand,"-")^2)
  ss_parent <- max(0,ss_total-ss_after_parent)
  n_aggs <- 4L
  df_agg <- 3L
  df_error <- 24L-6L-3L  # 15 residual degrees of freedom
  score <- function(labels) {
    ss_agg <- 0
    for (g in AGGS) {
      ii <- which(labels==g)
      if(length(ii)!=6L) stop("Unbalanced permuted aggregate labels")
      ss_agg <- ss_agg + sum(G[ii,ii,drop=FALSE])/length(ii)
    }
    ss_agg <- max(0,ss_agg)
    ss_resid <- max(0,ss_after_parent-ss_agg)
    F <- if(ss_resid>1e-9) (ss_agg/df_agg)/(ss_resid/df_error) else Inf
    c(F=F,SS_agg=ss_agg,SS_resid=ss_resid)
  }
  obs <- score(aggregate)
  extreme <- 0L
  for (b in seq_len(B)) {
    labels <- aggregate
    for (ii in blocks) labels[ii] <- sample(labels[ii],length(ii),replace=FALSE)
    Fb <- unname(score(labels)["F"])
    if (Fb>=unname(obs["F"])-1e-8) extreme <- extreme+1L
  }
  ss_agg <- unname(obs["SS_agg"])
  ss_resid <- unname(obs["SS_resid"])
  c(Pseudo_F=unname(obs["F"]),R_squared=ss_agg/ss_total,
    Partial_R_squared=ss_agg/(ss_agg+ss_resid),
    P_value=(1+extreme)/(1+B),Permutations=B,
    Parent_SS=ss_parent,Aggregate_SS=ss_agg,Residual_SS=ss_resid,
    Residual_degrees_freedom=df_error)
}

aggregate_dispersion_description <- function(Z,md) {
  parent <- as.character(md$Parent)
  agg <- as.character(md$Aggregate)
  Zc <- Z
  for (p in unique(parent)) {
    ii <- which(parent==p)
    Zc[ii,] <- sweep(Z[ii,,drop=FALSE],2L,colMeans(Z[ii,,drop=FALSE]),"-")
  }
  out <- lapply(AGGS,function(g) {
    ii <- which(agg==g)
    cent <- colMeans(Zc[ii,,drop=FALSE])
    dst <- sqrt(rowSums(sweep(Zc[ii,,drop=FALSE],2L,cent,"-")^2))
    data.frame(Aggregate=g,Number_of_parent_fractions=length(ii),
               Mean_distance_to_group_centroid=mean(dst),
               Median_distance_to_group_centroid=median(dst),
               SD_of_distances=stats::sd(dst),
               stringsAsFactors=FALSE)
  })
  do.call(rbind,out)
}

pca_theme <- function() {
  theme_minimal(base_size=12,base_family=FONT_FAMILY) +
    theme(
      text=element_text(family=FONT_FAMILY),
      plot.title=element_blank(),
      plot.tag=element_text(size=24,face="bold",family=FONT_FAMILY),
      plot.tag.position=c(-0.02,0.96),
      plot.subtitle=element_text(hjust=0.5,size=18,face="bold",
                                 family=FONT_FAMILY,colour="black",
                                 margin=margin(b=8)),
      legend.position="right",
      panel.border=element_rect(colour="black",fill=NA,linewidth=0.8),
      plot.margin=margin(t=20,r=10,b=10,l=25),
      panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
      axis.text=element_text(size=16,colour="black",face="bold",
                             family=FONT_FAMILY),
      axis.ticks=element_line(colour="black"),
      axis.title=element_text(size=18,face="bold",family=FONT_FAMILY),
      legend.title=element_text(face="bold",size=17,family=FONT_FAMILY),
      legend.text=element_text(size=15,family=FONT_FAMILY)
    )
}

fmt_p <- function(p) {
  if(is.na(p)) return("NA")
  if(p<0.001) return("<0.001")
  sprintf("%.3f",p)
}

format_depth_panel_label <- function(test_result) {
  r2 <- as.numeric(test_result["R_squared"])
  p  <- as.numeric(test_result["P_value"])
  if (!is.finite(r2) || !is.finite(p))
    stop("Invalid parent-level depth PERMANOVA result for figure annotation")
  paste0("PERMANOVA R² = ", sprintf("%.3f", r2),
         ", p = ", sprintf("%.2f", p))
}

plot_samples <- function(scores,pcvar,tag,stat_text) {
  ggplot(scores,aes(PC1,PC2,colour=Aggregate)) +
    geom_point(aes(shape=Depth),size=POINT_SIZE,alpha=0.85,stroke=0.4) +
    scale_colour_manual(values=AGG_COLORS,breaks=AGGS,
                        labels=unname(AGG_LABELS),name="Aggregate size:") +
    scale_shape_manual(values=DEPTH_SHAPES,name="Sampling locations:",
                       labels=LOCATION_LABELS) +
    labs(x=sprintf("PC1 (%.1f%%)",pcvar[1]),
         y=sprintf("PC2 (%.1f%%)",pcvar[2]),tag=tag,
         subtitle=stat_text) +
    pca_theme() +
    guides(colour=guide_legend(override.aes=list(size=POINT_SIZE)),
           shape=guide_legend(override.aes=list(size=POINT_SIZE)))
}

plot_parents <- function(scores,pcvar,tag,stat_text) {
  ggplot(scores,aes(PC1,PC2,shape=Depth,colour=Depth)) +
    geom_point(size=POINT_SIZE,alpha=0.85,stroke=0.4) +
    scale_shape_manual(values=DEPTH_SHAPES,name="Sampling locations:",
                       labels=LOCATION_LABELS) +
    scale_colour_manual(values=c(Top="#4B8CFF",Bottom="#E53E3E"),name="Sampling locations:",
                        labels=LOCATION_LABELS) +
    labs(x=sprintf("PC1 (%.1f%%)",pcvar[1]),
         y=sprintf("PC2 (%.1f%%)",pcvar[2]),tag=tag,
         subtitle=stat_text) +
    pca_theme() +
    guides(colour=guide_legend(override.aes=list(size=POINT_SIZE)),
           shape=guide_legend(override.aes=list(size=POINT_SIZE)))
}

main_rows <- list()
disp_rows <- list()
within_rows <- list()
agg_disp_rows <- list()
var_rows <- list()
scores_rows <- list()
parent_scores_rows <- list()
sf_rows <- list()
plot_list <- list()
parent_plot_list <- list()

for (ph in PHASES) {
  message("\n=== ",ph," phase: normalization, PCA and parent-aware tests ===")
  md <- meta[meta$Phase==ph,,drop=FALSE]
  md <- md[match(colnames(counts)[colnames(counts) %in% md$Sample_name],md$Sample_name),,drop=FALSE]
  cts <- counts[,md$Sample_name,drop=FALSE]
  keep <- rowSums(cts)>0L
  cts <- cts[keep,,drop=FALSE]
  if(nrow(cts)<100L) stop(ph,": too few expressed genes for PCA")
  message(ph,": ",nrow(cts)," expressed genes (not top-50k restricted)")

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData=cts,
    colData=S4Vectors::DataFrame(row.names=colnames(cts),
      Study_factor=rep("all",ncol(cts))),
    design=~1)
  dds <- DESeq2::estimateSizeFactors(dds,type="poscounts")
  sf <- DESeq2::sizeFactors(dds)
  if(any(!is.finite(sf)) || any(sf<=0)) stop(ph,": poscounts failed")
  sf_rows[[ph]] <- data.frame(Reactor_phase=ph,Sample_ID=colnames(cts),
                             DESeq2_poscounts_size_factor=as.numeric(sf),
                             stringsAsFactors=FALSE)

  vsd <- tryCatch(DESeq2::vst(dds,blind=TRUE,nsub=1000L),error=function(e) {
    message("Fast VST failed (",conditionMessage(e),"); trying full VST fit")
    DESeq2::varianceStabilizingTransformation(dds,blind=TRUE,fitType="local")
  })
  x <- SummarizedExperiment::assay(vsd)
  if(any(!is.finite(x))) stop(ph,": VST contains nonfinite values")
  v <- apply(x,1L,stats::var)
  nz <- is.finite(v) & v>1e-12
  if(sum(nz)<50L) stop(ph,": fewer than 50 nonconstant genes after VST")
  Z <- t(x[nz,,drop=FALSE])
  if(!identical(rownames(Z),md$Sample_name)) stop("VST sample order changed")
  if(any(!is.finite(Z))) stop("Invalid transformed values")

  pc <- stats::prcomp(Z,center=TRUE,scale.=FALSE)
  explained <- 100*pc$sdev^2/sum(pc$sdev^2)
  scores <- data.frame(Sample_ID=rownames(pc$x),
                       PC1=pc$x[,1],PC2=pc$x[,2],stringsAsFactors=FALSE)
  scores <- cbind(scores,md[match(scores$Sample_ID,md$Sample_name),
                              c("Phase","Aggregate","Depth","Parent"),drop=FALSE])
  scores_rows[[ph]] <- scores
  var_rows[[paste0(ph,"_individual")]] <- data.frame(
    Reactor_phase=ph,PCA_representation="24 individual size-fraction samples",
    PC=paste0("PC",seq_along(explained)),Percent_variance_explained=explained,
    Number_of_genes_used=sum(nz),stringsAsFactors=FALSE)

  par <- make_parent_means(Z,md)
  dp <- exact_depth_permanova(par$Z,par$meta$Depth)
  dd <- exact_depth_permdisp(par$Z,par$meta$Depth)
  main_rows[[paste0(ph,"_depth")]] <- data.frame(
    Reactor_phase=ph,Hypothesis="Depth: Top versus Bottom",
    Experimental_unit="Parent bucket (equal-weight mean of four fractions)",
    Independent_units=6L,Test_method="Exact Euclidean PERMANOVA",
    Pseudo_F=unname(dp["Pseudo_F"]),R_squared=unname(dp["R_squared"]),
    Partial_R_squared=NA_real_,Permutation_P_value=unname(dp["P_value"]),
    Number_of_relabelings=20L,
    P_value_method="Complete enumeration: 20 distinct 3-versus-3 label allocations",
    stringsAsFactors=FALSE)
  disp_rows[[paste0(ph,"_depth")]] <- data.frame(
    Reactor_phase=ph,Biomass_fraction="All four fractions averaged per parent",
    Experimental_unit="Parent bucket",Independent_units=6L,
    Test_method="Exact PERMDISP-style test, spatial median, bias-adjusted",
    Pseudo_F=unname(dd["Pseudo_F"]),Permutation_P_value=unname(dd["P_value"]),
    Number_of_relabelings=20L,
    Mean_distance_to_spatial_median_Top=unname(dd["Mean_distance_Top"]),
    Mean_distance_to_spatial_median_Bottom=unname(dd["Mean_distance_Bottom"]),
    stringsAsFactors=FALSE)

  agg <- blocked_aggregate_permanova(Z,md)
  main_rows[[paste0(ph,"_aggregate")]] <- data.frame(
    Reactor_phase=ph,Hypothesis="Aggregate size: F, SG, MG, LG (parent-adjusted)",
    Experimental_unit="Matched fraction measurements from six parent buckets",
    Independent_units=6L,Test_method="Euclidean parent-blocked PERMANOVA",
    Pseudo_F=unname(agg["Pseudo_F"]),R_squared=unname(agg["R_squared"]),
    Partial_R_squared=unname(agg["Partial_R_squared"]),
    Permutation_P_value=unname(agg["P_value"]),
    Number_of_relabelings=as.integer(agg["Permutations"]),
    P_value_method="Monte Carlo aggregate-label shuffles within each parent (+1 correction)",
    stringsAsFactors=FALSE)
  adesc <- aggregate_dispersion_description(Z,md)
  adesc$Reactor_phase <- ph
  adesc$Analysis <- "Descriptive only; no aggregate PERMDISP p value"
  agg_disp_rows[[ph]] <- adesc

  par_pc <- stats::prcomp(par$Z,center=TRUE,scale.=FALSE)
  par_exp <- 100*par_pc$sdev^2/sum(par_pc$sdev^2)
  par_scores <- data.frame(Parent_bucket=rownames(par_pc$x),
                           PC1=par_pc$x[,1],PC2=par_pc$x[,2],stringsAsFactors=FALSE)
  par_scores <- cbind(par_scores,par$meta[match(par_scores$Parent_bucket,
                 par$meta$Parent),c("Phase","Depth"),drop=FALSE])
  parent_scores_rows[[ph]] <- par_scores
  var_rows[[paste0(ph,"_parent")]] <- data.frame(
    Reactor_phase=ph,PCA_representation="Six equal-weight parent-bucket means",
    PC=paste0("PC",seq_along(par_exp)),Percent_variance_explained=par_exp,
    Number_of_genes_used=sum(nz),stringsAsFactors=FALSE)

  tag <- if(ph=="Anaerobic") "(A)" else "(B)"
  depth_label <- format_depth_panel_label(dp)
  plot_list[[ph]] <- plot_samples(scores,explained,tag,depth_label)
  parent_plot_list[[ph]] <- plot_parents(par_scores,par_exp,tag,depth_label)

  for (g in AGGS) {
    ii <- which(as.character(md$Aggregate)==g)
    if(length(ii)!=6L) stop(ph,"/",g,": expected exactly 6 samples")
    zsub <- Z[ii,,drop=FALSE]
    dsub <- as.character(md$Depth[ii])
    ep <- exact_depth_permanova(zsub,dsub)
    es <- exact_depth_permdisp(zsub,dsub)
    within_rows[[paste(ph,g)]] <- data.frame(
      Reactor_phase=ph,Biomass_fraction=unname(AGG_LABELS[g]),
      Fraction_code=g,Experimental_unit="One size fraction per independent parent bucket",
      Number_of_independent_units=6L,
      PERMANOVA_Pseudo_F=unname(ep["Pseudo_F"]),
      PERMANOVA_R_squared=unname(ep["R_squared"]),
      PERMANOVA_exact_P_value=unname(ep["P_value"]),
      PERMDISP_Pseudo_F=unname(es["Pseudo_F"]),
      PERMDISP_exact_P_value=unname(es["P_value"]),
      PERMDISP_mean_distance_Top=unname(es["Mean_distance_Top"]),
      PERMDISP_mean_distance_Bottom=unname(es["Mean_distance_Bottom"]),
      Number_of_relabelings=20L,stringsAsFactors=FALSE)
  }
  message(ph,": completed; explained PC1 = ",round(explained[1],1),
          "%, PC2 = ",round(explained[2],1),"%")
}

main <- do.call(rbind,main_rows)
rownames(main) <- NULL
main$BH_adjusted_P_within_hypothesis_across_2_phases <- NA_real_
for (h in unique(main$Hypothesis)) {
  ii <- which(main$Hypothesis==h)
  main$BH_adjusted_P_within_hypothesis_across_2_phases[ii] <-
    p.adjust(main$Permutation_P_value[ii],method="BH")
}
within <- do.call(rbind,within_rows)
rownames(within) <- NULL
within$PERMANOVA_BH_adjusted_P_across_8_tests <-
  p.adjust(within$PERMANOVA_exact_P_value,method="BH")
within$PERMDISP_BH_adjusted_P_across_8_tests <-
  p.adjust(within$PERMDISP_exact_P_value,method="BH")
disp <- do.call(rbind,disp_rows)
rownames(disp) <- NULL
disp$BH_adjusted_P_across_2_phases <-
  p.adjust(disp$Permutation_P_value,method="BH")
aggdisp <- do.call(rbind,agg_disp_rows)
rownames(aggdisp) <- NULL
pca_var <- do.call(rbind,var_rows)
rownames(pca_var) <- NULL
scores_all <- do.call(rbind,scores_rows)
parent_scores_all <- do.call(rbind,parent_scores_rows)
sf_all <- do.call(rbind,sf_rows)

combined <- (plot_list[["Anaerobic"]] + plot_list[["Aerobic"]]) +
  patchwork::plot_layout(guides="collect",widths=c(1,1)) &
  theme(legend.position="right")
parent_combined <- (parent_plot_list[["Anaerobic"]] +
                    parent_plot_list[["Aerobic"]]) +
  patchwork::plot_layout(guides="collect",widths=c(1,1)) &
  theme(legend.position="right")

for (type in c("pdf","png")) {
  ggplot2::ggsave(file.path(OUT,paste0("Figure_RNA_PCA_all_samples.",type)),combined,
    width=14.0,height=5.5,units="in",dpi=350,bg="white",limitsize=FALSE)
  ggplot2::ggsave(file.path(OUT,paste0("Figure_RNA_PCA_parent_means.",type)),parent_combined,
    width=13.0,height=5.1,units="in",dpi=350,bg="white",limitsize=FALSE)
}

s1_main <- data.frame(
  Reactor_phase=main$Reactor_phase,
  Analysis_scope=rep("Overall",nrow(main)),
  Tested_effect=main$Hypothesis,
  Biomass_fraction=rep("All four fractions",nrow(main)),
  Experimental_unit=main$Experimental_unit,
  Number_of_parent_buckets=main$Independent_units,
  Method=main$Test_method,
  Pseudo_F=main$Pseudo_F,
  R_squared=main$R_squared,
  Partial_R_squared=main$Partial_R_squared,
  Permutation_P_value=main$Permutation_P_value,
  BH_adjusted_P_value=main$BH_adjusted_P_within_hypothesis_across_2_phases,
  BH_adjustment_family=rep("Same hypothesis across two phases",nrow(main)),
  Number_of_relabelings_or_random_permutations=main$Number_of_relabelings,
  Permutation_method=main$P_value_method,
  stringsAsFactors=FALSE)

s1_sub <- data.frame(
  Reactor_phase=within$Reactor_phase,
  Analysis_scope=rep("Exploratory: within fraction",nrow(within)),
  Tested_effect=rep("Depth: Top versus Bottom",nrow(within)),
  Biomass_fraction=within$Biomass_fraction,
  Experimental_unit=within$Experimental_unit,
  Number_of_parent_buckets=within$Number_of_independent_units,
  Method=rep("Exact Euclidean PERMANOVA",nrow(within)),
  Pseudo_F=within$PERMANOVA_Pseudo_F,
  R_squared=within$PERMANOVA_R_squared,
  Partial_R_squared=rep(NA_real_,nrow(within)),
  Permutation_P_value=within$PERMANOVA_exact_P_value,
  BH_adjusted_P_value=within$PERMANOVA_BH_adjusted_P_across_8_tests,
  BH_adjustment_family=rep("Eight phase-by-fraction depth PERMANOVA tests",nrow(within)),
  Number_of_relabelings_or_random_permutations=within$Number_of_relabelings,
  Permutation_method=rep("Complete enumeration: 20 distinct 3-versus-3 label allocations",nrow(within)),
  stringsAsFactors=FALSE)
S1 <- rbind(s1_main,s1_sub)

s2_main <- data.frame(
  Reactor_phase=disp$Reactor_phase,
  Analysis_scope=rep("Overall: parent means",nrow(disp)),
  Biomass_fraction=rep("All four fractions averaged",nrow(disp)),
  Method=disp$Test_method,
  Number_of_parent_buckets=disp$Independent_units,
  Pseudo_F=disp$Pseudo_F,
  Permutation_P_value=disp$Permutation_P_value,
  BH_adjusted_P_value=disp$BH_adjusted_P_across_2_phases,
  BH_adjustment_family=rep("Two phase-level depth PERMDISP tests",nrow(disp)),
  Number_of_relabelings=disp$Number_of_relabelings,
  Mean_distance_Top=disp$Mean_distance_to_spatial_median_Top,
  Mean_distance_Bottom=disp$Mean_distance_to_spatial_median_Bottom,
  Mean_distance_for_aggregate=rep(NA_real_,nrow(disp)),
  Median_distance_for_aggregate=rep(NA_real_,nrow(disp)),
  SD_distance_for_aggregate=rep(NA_real_,nrow(disp)),
  stringsAsFactors=FALSE)

s2_sub <- data.frame(
  Reactor_phase=within$Reactor_phase,
  Analysis_scope=rep("Exploratory: within fraction",nrow(within)),
  Biomass_fraction=within$Biomass_fraction,
  Method=rep("Exact spatial-median PERMDISP-style depth diagnostic",nrow(within)),
  Number_of_parent_buckets=within$Number_of_independent_units,
  Pseudo_F=within$PERMDISP_Pseudo_F,
  Permutation_P_value=within$PERMDISP_exact_P_value,
  BH_adjusted_P_value=within$PERMDISP_BH_adjusted_P_across_8_tests,
  BH_adjustment_family=rep("Eight phase-by-fraction PERMDISP diagnostics",nrow(within)),
  Number_of_relabelings=within$Number_of_relabelings,
  Mean_distance_Top=within$PERMDISP_mean_distance_Top,
  Mean_distance_Bottom=within$PERMDISP_mean_distance_Bottom,
  Mean_distance_for_aggregate=rep(NA_real_,nrow(within)),
  Median_distance_for_aggregate=rep(NA_real_,nrow(within)),
  SD_distance_for_aggregate=rep(NA_real_,nrow(within)),
  stringsAsFactors=FALSE)

s2_desc <- data.frame(
  Reactor_phase=aggdisp$Reactor_phase,
  Analysis_scope=rep("Descriptive: parent-centered aggregate profiles",nrow(aggdisp)),
  Biomass_fraction=unname(AGG_LABELS[as.character(aggdisp$Aggregate)]),
  Method=rep("Parent-centered distances to aggregate centroid (descriptive only)",nrow(aggdisp)),
  Number_of_parent_buckets=aggdisp$Number_of_parent_fractions,
  Pseudo_F=rep(NA_real_,nrow(aggdisp)),
  Permutation_P_value=rep(NA_real_,nrow(aggdisp)),
  BH_adjusted_P_value=rep(NA_real_,nrow(aggdisp)),
  BH_adjustment_family=rep("Not applicable: no hypothesis test",nrow(aggdisp)),
  Number_of_relabelings=rep(NA_integer_,nrow(aggdisp)),
  Mean_distance_Top=rep(NA_real_,nrow(aggdisp)),
  Mean_distance_Bottom=rep(NA_real_,nrow(aggdisp)),
  Mean_distance_for_aggregate=aggdisp$Mean_distance_to_group_centroid,
  Median_distance_for_aggregate=aggdisp$Median_distance_to_group_centroid,
  SD_distance_for_aggregate=aggdisp$SD_of_distances,
  stringsAsFactors=FALSE)
S2 <- rbind(s2_main,s2_sub,s2_desc)

get_var <- function(phase, repn, pc_name) {
  hit <- pca_var$Reactor_phase==phase &
    pca_var$PCA_representation==repn & pca_var$PC==pc_name
  if(sum(hit)!=1L) stop("Ambiguous PCA variance lookup: ",phase," ",repn," ",pc_name)
  pca_var$Percent_variance_explained[which(hit)]
}
get_ngenes <- function(phase, repn) {
  ii <- which(pca_var$Reactor_phase==phase & pca_var$PCA_representation==repn)
  if(!length(ii)) stop("Missing PCA feature count")
  unique(pca_var$Number_of_genes_used[ii])
}

S3_samples <- data.frame(
  Reactor_phase=as.character(scores_all$Phase),
  PCA_representation=rep("Individual size-fraction sample PCA",nrow(scores_all)),
  RNA_sample_ID=scores_all$Sample_ID,
  Parent_bucket_ID=as.character(scores_all$Parent),
  Reactor_depth=as.character(scores_all$Depth),
  Biomass_fraction=unname(AGG_LABELS[as.character(scores_all$Aggregate)]),
  PC1_score=scores_all$PC1,
  PC2_score=scores_all$PC2,
  PC1_percent_variance=vapply(as.character(scores_all$Phase),get_var,numeric(1),
      repn="24 individual size-fraction samples",pc_name="PC1"),
  PC2_percent_variance=vapply(as.character(scores_all$Phase),get_var,numeric(1),
      repn="24 individual size-fraction samples",pc_name="PC2"),
  Number_of_expressed_nonconstant_genes=vapply(as.character(scores_all$Phase),get_ngenes,numeric(1),
      repn="24 individual size-fraction samples"),
  DESeq2_poscounts_size_factor=sf_all$DESeq2_poscounts_size_factor[
      match(paste(as.character(scores_all$Phase),scores_all$Sample_ID),
            paste(sf_all$Reactor_phase,sf_all$Sample_ID))],
  stringsAsFactors=FALSE)
if(anyNA(S3_samples$DESeq2_poscounts_size_factor))
  stop("Sample scores and poscounts size factors failed to match")

S3_parent <- data.frame(
  Reactor_phase=as.character(parent_scores_all$Phase),
  PCA_representation=rep("Separate six-parent mean profile PCA",nrow(parent_scores_all)),
  RNA_sample_ID=rep(NA_character_,nrow(parent_scores_all)),
  Parent_bucket_ID=as.character(parent_scores_all$Parent_bucket),
  Reactor_depth=as.character(parent_scores_all$Depth),
  Biomass_fraction=rep("Equal-weight mean of F, SG, MG and LG",nrow(parent_scores_all)),
  PC1_score=parent_scores_all$PC1,
  PC2_score=parent_scores_all$PC2,
  PC1_percent_variance=vapply(as.character(parent_scores_all$Phase),get_var,numeric(1),
      repn="Six equal-weight parent-bucket means",pc_name="PC1"),
  PC2_percent_variance=vapply(as.character(parent_scores_all$Phase),get_var,numeric(1),
      repn="Six equal-weight parent-bucket means",pc_name="PC2"),
  Number_of_expressed_nonconstant_genes=vapply(as.character(parent_scores_all$Phase),get_ngenes,numeric(1),
      repn="Six equal-weight parent-bucket means"),
  DESeq2_poscounts_size_factor=rep(NA_real_,nrow(parent_scores_all)),
  stringsAsFactors=FALSE)
S3 <- rbind(S3_samples,S3_parent)

wb <- openxlsx::createWorkbook()
style_title <- openxlsx::createStyle(fontSize=12,textDecoration="bold",fgFill="#E9F0F7")
style_header <- openxlsx::createStyle(fontSize=10,textDecoration="bold",
                                      fgFill="#D7E5F2",border="Bottom",wrapText=TRUE)
style_notes <- openxlsx::createStyle(fontSize=10,wrapText=TRUE)

add_table_sheet <- function(sheet,title,subtitle,df) {
  df <- as.data.frame(df, stringsAsFactors=FALSE)
  names(df) <- gsub("_", " ", names(df), fixed=TRUE)
  names(df) <- gsub("BH adjusted", "BH-adjusted", names(df), fixed=TRUE)
  names(df) <- gsub("P value", "p-value", names(df), fixed=TRUE)
  names(df) <- gsub("R squared", "R-squared", names(df), fixed=TRUE)
  openxlsx::addWorksheet(wb,sheet)
  n <- max(1,ncol(df))
  openxlsx::writeData(wb,sheet,title,startRow=1,startCol=1)
  openxlsx::writeData(wb,sheet,subtitle,startRow=2,startCol=1)
  if (n>1L) {
    openxlsx::mergeCells(wb,sheet,cols=1:n,rows=1)
    openxlsx::mergeCells(wb,sheet,cols=1:n,rows=2)
  }
  openxlsx::addStyle(wb,sheet,style_title,rows=1,cols=1:n,gridExpand=TRUE)
  openxlsx::addStyle(wb,sheet,style_notes,rows=2,cols=1:n,gridExpand=TRUE)
  openxlsx::setRowHeights(wb,sheet,rows=1,heights=28)
  openxlsx::setRowHeights(wb,sheet,rows=2,heights=56)
  openxlsx::writeData(wb,sheet,df,startRow=4,headerStyle=style_header,
                      withFilter=TRUE,keepNA=FALSE)
  openxlsx::setRowHeights(wb,sheet,rows=4,heights=38)
  openxlsx::freezePane(wb,sheet,firstActiveRow=5,firstActiveCol=3)
  widths <- vapply(names(df),function(nm) {
    if (grepl("hypothesis|effect|method|experimental|permutation|representation|family",nm,ignore.case=TRUE))
      37 else if (grepl("sample|Parent|Aggregate|Fraction|scope",nm,ignore.case=TRUE))
        25 else 21
  },numeric(1))
  openxlsx::setColWidths(wb,sheet,cols=seq_len(n),widths=widths)
  invisible(NULL)
}

add_table_sheet("S1_PERMANOVA",
  "Supplementary Table S1. Parent-aware PERMANOVA of metatranscriptomic profiles across reactor depths and aggregate-size fractions",
  "All tests use Euclidean distances in the full phase-specific VST gene space. Parent-bucket depth tests use six equal-weight bucket means (20 exact label allocations); aggregate tests adjust for six buckets and use 4,999 within-bucket restricted permutations. Exploratory within-fraction depth tests are labelled separately; BH adjustment families are stated for every row.",S1)
add_table_sheet("S2_Dispersion",
  "Supplementary Table S2. Multivariate dispersion diagnostics and descriptive aggregate-specific dispersion in metatranscriptomic profiles",
  "Depth PERMDISP-style diagnostics use spatial medians and exact 20-label permutations, with three parent profiles per depth; limited power. Aggregate dispersion is reported descriptively after parent centering, without inferential p-values. Different methods/units should not be compared as one analysis.",S2)
add_table_sheet("S3_PCA_and_samples",
  "Supplementary Table S3. RNA PCA scores, variance explained, sample design and phase-specific DESeq2 poscounts size factors",
  "Rows represent either original RNA size-fraction samples (48 rows) or equal-weight parent means (12 rows), explicitly marked by PCA representation. Each phase has separate PC axes; the parent-level PCA is also separate from the original-sample PCA. PC1/PC2 coordinates are not directly comparable between representations. Full PC variance spectra are calculated in this analysis.",S3)

excel_file <- file.path(OUT,"RNA_PCA_Supplementary_Tables.xlsx")
openxlsx::saveWorkbook(wb,excel_file,overwrite=TRUE)
})

# Annotated RNA-only/offset supplementary workbooks and RNA DESeq2 figures
local({
DATA <- DATA_DIR
ROOT <- file.path(RESULTS_DIR, "AGS_FIN5")
CAT_FILE <- file.path(DATA, "complete_genecatalogue.tsv")
OUT <- file.path(RESULTS_DIR, "RNA_DESeq2")
FDR_CUT <- 0.05
STRATA <- c("AN_F","AN_S","AN_M","AN_L","AE_F","AE_S","AE_M","AE_L")
FRACTIONS <- c(F="Flocs",S="Small granules",M="Medium granules",L="Large granules")
RNA_COMM_DIR <- file.path(OUT, "RNA", "Community")
RNA_GENUS_DIR <- file.path(OUT, "RNA", "Genus")
SUPP_DIR <- file.path(OUT, "Supplementary_Tables")
for (folder in c(RNA_COMM_DIR, RNA_GENUS_DIR, SUPP_DIR)) {
  dir.create(folder, recursive=TRUE, showWarnings=FALSE)
}

needed <- c("data.table", "writexl", "readxl", "ggplot2")
not_installed <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(not_installed)) stop("Missing R packages: ",paste(not_installed,collapse=", "),
   ". Install using install.packages(c('data.table','writexl','readxl'))")
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
data.table::setDTthreads(1L)
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
if(!file.exists(CAT_FILE)) stop("Catalogue not found: ",CAT_FILE)
if(!dir.exists(ROOT)) stop("AGS_FIN5 results not found: ",ROOT)

gene_products_to_match <- c(
  "Nitrate reductase",
  "Nitrate reductase (Beta subunit)",
  "nitrate reductase (quinone)",
  "Nitrate reductase 1 alpha subunit",
  "Nitrate reductase 1 subunit alpha",
  "nitrate reductase alpha chain",
  "nitrate reductase alpha subunit",
  "nitrate reductase beta chain",
  "nitrate reductase beta subunit",
  "nitrate reductase delta subunit",
  "nitrate reductase molybdenum cofactor assembly chaperone",
  "nitrate reductase subunit alpha",
  "nitrate reductase subunit beta",
  "Nitrate reductase, beta subunit",
  "Nitrate reductase, delta sub-unit",
  "Nitrate reductase, gamma (Cytochrome b(NR)) subunit",
  "Nitrate reductase, gamma subunit",
  "Putative Nitrate reductase, gamma subunit",
  "Respiratory nitrate reductase 1 alpha chain",
  "Respiratory nitrate reductase 1 beta chain",
  "Respiratory nitrate reductase 1 gamma chain",
  "Respiratory nitrate reductase 1 subunit alpha",
  "Respiratory nitrate reductase 1 subunit beta",
  "Respiratory nitrate reductase 2 alpha chain",
  "Respiratory nitrate reductase 2 beta chain",
  "Respiratory nitrate reductase 2 subunit alpha",
  "Respiratory nitrate reductase 2 subunit beta",
  "Respiratory nitrate reductase 2 subunit delta",
  "Respiratory nitrate reductase alpha chain",
  "Respiratory nitrate reductase beta C-terminal domain-containing protein",
  "Respiratory nitrate reductase delta chain",
  "Respiratory nitrate reductase gamma subunit",
  "Respiratory nitrate reductase subunit alpha apoprotein",
  "Respiratory nitrate reductase subunit beta",
  "Respiratory nitrate reductase subunit gamma",
  "Respiratory nitrate reductase, delta subunit",
  "Respiratory nitrate reductase, gamma subunit"
)

nirSK_gene_products <- c(
  "copper-containing nitrite reductase",
  "Cytochrome cd1 nitrite reductase NirS",
  "Dissimilatory nitrite reductase (NO-forming) cytochrome cd1 type apoprotein",
  "Nitrite reductase (Cytochrome cd1) (Cytochromeoxidase) (Hydroxylamine reductase)",
  "Nitrite reductase (NO-forming) / hydroxylamine reductase",
  "Nitrite reductase, copper-containing",
  "Partial nitrite reductase (NO-forming) / hydroxylamine reductase"
)

norBC_Z_gene_products <- c(
  "Nitric oxide reductase",
  "Nitric oxide reductase large subunit",
  "Nitric oxide reductase NorC subunit apoprotein",
  "Nitric oxide reductase norZ",
  "Nitric oxide reductase subunit B",
  "Nitric oxide reductase subunit C",
  "Nitric oxide reductase, cytochrome b subunit",
  "Nitric oxide reductase, cytochrome c-containing subunit",
  "Nitric oxide reductase NorB subunit apoprotein",
  "Nitric-oxide reductase",
  "Nitric-oxide reductase large subunit",
  "Nitric-oxide reductase subunit",
  "Nitric-oxide reductase subunit B",
  "Nitric-oxide reductase subunit C"
)

norD_list <- c(
  "Nitric oxide reductase NorD protein",
  "Nitric oxide reductase activation protein",
  "Nitric oxide reductase activation protein NorD",
  "Nitric oxide reductase D protein",
  "Putative nitric oxide reductase activation protein norD"
)

nosZ_list <- c(
  "Nitrous oxide reductase",
  "Nitrous oxide reductase subunit Z",
  "Nitrous-oxide reductase",
  "Sec-dependent nitrous-oxide reductase",
  "TAT-dependent nitrous-oxide reductase"
)

nosDL_list <- c(
  "Nitrous oxide reductase accessory protein NosL",
  "Nitrous oxide reductase family maturation protein NosD"
)

AMO_list <- c(
  "Ammonia monooxygenase",
  "methane monooxygenase/ammonia monooxygenase subunit A",
  "methane monooxygenase/ammonia monooxygenase subunit B",
  "methane monooxygenase/ammonia monooxygenase subunit C"
)

HAO_list <- c(
  "hydroxylamine oxidation protein HaoB",
  "Hydroxylamine oxidoreductase"
)

NXR_list <- c(
  "Nitrate reductase, beta subunit may be more similar to nitrite oxidoreductase",
  "Nitrite oxidoreductase subunit A",
  "Nitrite oxidoreductase subunit B",
  "Nitrite oxidoreductase, alpha subunit",
  "Nitrite oxidoreductase, beta subunit",
  "Partial nitrate reductase / nitrite oxidoreductase, alpha subunit"
)

PPK_list <- c(
  "ADP/GDP-polyphosphate phosphotransferase",
  "GDP-polyphosphate phosphotransferase",
  "NDP-polyphosphate phosphotransferase 1",
  "Partial polyphosphate kinase",
  "Polyphosphate kinase",
  "polyphosphate kinase 1",
  "polyphosphate kinase 2",
  "Polyphosphate kinase 2 family protein",
  "Polyphosphate kinase 2, PPK2 family",
  "Polyphosphate kinase PPK2B",
  "Polyphosphate kinase-2-related domain-containing protein",
  "Polyphosphate:nucleotide phosphotransferase, PPK2 family",
  "polyphosphate--nucleotide phosphotransferase",
  "PPK2 family polyphosphate:nucleotide phosphotransferase",
  "Putative GDP-polyphosphate phosphotransferase PKK2A",
  "RNA degradosome polyphosphate kinase"
)

PAP_list <- c("polyphosphate:AMP phosphotransferase")

ppgK_list <- c(
  "Polyphosphate glucokinase",
  "Polyphosphate glucokinase (Polyphosphate-glucose phosphotransferase)",
  "Polyphosphate-dependent glucokinase"
)

PIT_list <- c(
  "Inorganic phosphate transporter",
  "Phosphate/sulfate permease",
  "Phosphate permease",
  "Phosphate transporter",
  "putative low-affinity inorganic phosphate transporter",
  "Putative phosphate permease HI_1604"
)

PST_list <- c(
  "Phosphate ABC transporter",
  "Phosphate ABC transporter ATP-binding protein",
  "phosphate ABC transporter ATP-binding protein PstB",
  "Phosphate ABC transporter permease",
  "phosphate ABC transporter permease PstA",
  "phosphate ABC transporter permease subunit PstC",
  "Phosphate ABC transporter substrate-binding protein",
  "phosphate ABC transporter substrate-binding protein PstS",
  "Phosphate import ATP-binding protein PstB",
  "Phosphate import ATP-binding protein PstB 1",
  "Phosphate import ATP-binding protein PstB 2",
  "Phosphate import ATP-binding protein PstB 3",
  "Phosphate transport system permease protein",
  "Phosphate transport system permease protein PstA",
  "Phosphate-binding protein",
  "Phosphate-binding protein PstS",
  "Phosphate transporter (ABC superfamily,peri-bind)",
  "PstS family phosphate ABC transporter substrate-binding protein",
  "Phosphate/phosphite/phosphonate ABC transporter substrate-binding protein"
)

PPX_list <- c(
  "Exopolyphosphatase",
  "Exopolyphosphatase (ExopolyPase Metaphosphatase)",
  "Exopolyphosphatase 1",
  "Exopolyphosphatase/guanosine-5'-triphosphate, 3'-diphosphate pyrophosphatase",
  "Exopolyphosphatase-related protein",
  "Exopolyphosphatase-like enzyme",
  "Partial exopolyphosphatase / guanosine-5'-triphosphate,3'-diphosphate pyrophosphatase",
  "Ppx/GppA family phosphatase",
  "Ppx/GppA phosphatase family protein",
  "Ppx/GppA phosphatase domain-containing protein",
  "Ppx/GppA phosphatase",
  "Ppx/GppA phosphatase family"
)

phaC_list <- c(
  "Poly(3-hydroxyalkanoate) polymerase",
  "Poly(3-hydroxyalkanoate) polymerase 1",
  "Poly(3-hydroxyalkanoate) polymerase subunit PhaC",
  "3-hydroxyalkanoate synthetase",
  "Poly(3-hydroxyalkanoate) synthetase protein",
  "Polyhydroxyalkanoate synthase",
  "Putative polyhydroxyalkanoate synthase",
  "Poly-beta-hydroxybutyrate polymerase N-terminal domain-containing protein",
  "Poly-beta-hydroxybutyrate synthase",
  "Poly-beta-hydroxybutyrate polymerase",
  "Poly-beta-hydroxybutyrate polymerase (PhaC) N-terminus",
  "Alpha/beta hydrolase fold:Poly-beta-hydroxybutyrate polymerase, N-terminal",
  "Bifunctional polyhydroxybutyrate synthase / ABC transporter periplasmic binding protein"
)

nirBD_list <- c(
  "Ferredoxin subunit of nitrite reductase or a ring-hydroxylating dioxygenase",
  "NAD(P)H-nitrite reductase, large subunit",
  "Nitrite reductase large subunit NirB",
  "Nitrite reductase (NAD(P)H)",
  "Nitrite reductase (NAD(P)H), large subunit",
  "Nitrite reductase (NADH) large subunit",
  "Nitrite reductase [NAD(P)H] large subunit",
  "Nitrite reductase large subunit",
  "Nitrite reductase small subunit NirD",
  "Nitrite reductase putative [NAD(P)H] subunit",
  "Nitrite reductase/ring-hydroxylating ferredoxin subunit"
)

NRF_list <- c(
  "ammonia-forming cytochrome c nitrite reductase",
  "Ammonia-forming cytochrome c nitrite reductase subunit c552",
  "cytochrome c nitrite reductase small subunit",
  "nitrite reductase (cytochrome; ammonia-forming)"
)

phaZ_list <- c(
  "poly(3-hydroxyalkanoate) depolymerase",
  "Poly-beta-hydroxyalkanoate depolymerase protein",
  "Polyhydroxyalkanoate depolymerase",
  "Polyhydroxyalkanoate depolymerase, intracellular",
  "Putative polyhydroxyalkanoate depolymerase",
  "Intracellular poly(3-hydroxybutyrate) depolymerase PhaZ",
  "Poly(3-hydroxybutyrate) depolymerase",
  "Polyhydroxybutyrate depolymerase"
)

glgX_list <- c(
  "Glycogen debranching enzyme",
  "Glycogen debranching enzyme GlgX",
  "Glycogen debranching protein",
  "Glycogen debranching protein GlgX",
  "Glycogen debranching enzyme C-terminal domain-containing protein",
  "Glycogen debranching enzyme family protein",
  "Glycogen-binding domain-containing protein",
  "Glycogen-debranching protein",
  "Pullulanase/glycogen debranching enzyme",
  "Putative glycogen debranching enzyme N-terminal domain-containing protein",
  "Glycogen operon protein GlgX",
  "Glycogen operon protein glgX-2",
  "Glycogen operon GlgX-like protein",
  "Glycogen operon protein",
  "Glycogen debranching enzyme N-terminal domain-containing protein",
  "glycogen debranching N-terminal domain-containing protein",
  "Glycogen debranching enzyme (alpha-1,6-glucosidase)"
)

glgP_list <- c(
  "glycogen phosphorylase",
  "glycogen/starch/alpha-glucan phosphorylase",
  "Alpha-1,4 glucan phosphorylase",
  "Alpha-glucan family phosphorylase",
  "Glucan phosphorylase",
  "Starch phosphorylase"
)

glgA_list <- c(
  "Candidate glycogen synthase, Glycosyltransferase Family 3 protein",
  "Glycogen synthase",
  "Glycogen synthase (ADP-glucose)",
  "Glycogen synthase 1",
  "glycogen synthase GlgA",
  "Glycogen synthase, ADP-glucose transglucosylase",
  "Glycogen(Starch) synthase",
  "Glycogen/starch synthase",
  "Similar to glycogen synthase",
  "Capsular glucan synthase",
  "Capsular glucan synthase GlgA",
  "Starch synthase",
  "Starch synthase catalytic domain protein",
  "Starch synthase catalytic domain-containing protein"
)

glgB_list <- c(
  "1,4-alpha-glucan branching enzyme",
  "1,4-alpha-glucan branching enzyme GlgB",
  "1,4-alpha-glucan-branching protein",
  "Alpha-amylase/branching enzyme C-terminal all beta domain-containing protein"
)

glgC_list <- c(
  "Glucose-1-phosphate adenylyltransferase",
  "Glucose-1-phosphate adenylyltransferase 1"
)

glgM_list <- c("Alpha-maltose-1-phosphate synthase")

amyA_list <- c(
  "Alpha amylase catalytic",
  "Alpha amylase catalytic region",
  "Alpha amylase C-terminal domain-containing protein",
  "Alpha amylase family protein",
  "Alpha amylase, catalytic domain",
  "Alpha amylase, catalytic region",
  "Alpha-amylase",
  "Alpha-amylase 1",
  "Alpha-amylase 2",
  "alpha-amylase family glycosyl hydrolase",
  "Alpha-amylase family protein",
  "Bacterial alpha amylase C-terminal domain-containing protein",
  "Glycosidase/amylase (phosphorylase)",
  "Maltose alpha-D-glucosyltransferase/ alpha-amylase"
)

amyB_list <- c("Beta-amylase")

amyM_list <- c("Maltogenic amylase")

MA_list <- c(
  "Cyclomaltodextrinase / maltogenic alpha-amylase / neopullulanase"
)

P_GROUPS <- c("PIT", "PST", "PPK", "ppgK", "PAP", "PPX",
              "phaC", "phaZ", "glgA", "glgP", "glgX", "amyA")
N_GROUPS <- c("NXR", "narGHIJ", "nirSK", "norBC_Z", "nosZ")
GROUPS <- c(P_GROUPS,N_GROUPS)
match_lists <- list(
  narGHIJ=gene_products_to_match,
  nirSK=nirSK_gene_products,
  norBC_Z=norBC_Z_gene_products,
  norD=norD_list,
  nosZ=nosZ_list,
  nosDL=nosDL_list,
  AMO=AMO_list,
  HAO=HAO_list,
  NXR=NXR_list,
  PPK=PPK_list,
  PAP=PAP_list,
  ppgK=ppgK_list,
  PIT=PIT_list,
  PST=PST_list,
  PPX=PPX_list,
  phaC=phaC_list,
  nirBD=nirBD_list,
  NRF=NRF_list,
  phaZ=phaZ_list,
  glgX=glgX_list,
  glgP=glgP_list,
  glgA=glgA_list,
  glgB=glgB_list,
  glgC=glgC_list,
  glgM=glgM_list,
  amyA=amyA_list,
  amyB=amyB_list,
  amyM=amyM_list,
  MA=MA_list
)

PAO <- c("Phosphoribacter","Accumulibacter","Tetrasphaera",
         "Lutibacillus","Phycicoccus","Azonexus")
GAO <- c("Competibacter","Contendobacter",
         "Defluviicoccus","Micropruina","Propionivibrio","Propionicimonas")
NIT <- c("Nitrosomonas","Nitrospira")
TARGET_GENUS <- unique(c(PAO,GAO,NIT,"Cellvibrio"))
SHOW_GENE <- c(PIT="pit",PST="pst",PPK="ppk",ppgK="ppgK",PAP="pap",
  PPX="ppx",phaC="phaC",phaZ="phaZ",glgA="glgA",glgP="glgP",
  glgX="glgX",amyA="amyA",NXR="nxr",
  narGHIJ="narGHIJ",nirSK="nirSK",norBC_Z="norBCZ",nosZ="nosZ")

mag_key <- function(stratum, mag) paste(stratum,mag,sep="\037")
require_cols <- function(file, cols) {
  if(!file.exists(file)) stop("Missing input file: ",file)
  found <- names(data.table::fread(file,nrows=0L,showProgress=FALSE))
  missing <- setdiff(cols,found)
  if(length(missing)) stop("Missing columns in ",file,": ",paste(missing,collapse=", "))
}
clean_genus <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^g__", "", x, ignore.case=TRUE)
  x <- sub("^(Ca\\.|Candidatus)[[:space:]]+", "", x, ignore.case=TRUE)
  x <- sub("(_A|[[:space:]]+A)$", "", x, ignore.case=TRUE)
  x <- trimws(x)
  x[!is.na(x) & grepl("^Competibacter([_ ][A-Z])?$",x,ignore.case=TRUE)] <- "Competibacter"
  x[is.na(x) | !nzchar(x) | tolower(x) %in% c("na","unclassified")] <- "Unclassified"
  x
}

CA_GENERA <- c("Phosphoribacter", "Accumulibacter", "Lutibacillus",
               "Competibacter", "Contendobacter", "Defluviicoccus")

canonical_genus_parts <- function(x) {
  x <- trimws(sub("^g__", "", as.character(x)))
  ca_supplied <- grepl("^(Ca[.]|Candidatus)[[:space:]]+", x, ignore.case=TRUE)
  x <- sub("^(Ca[.]|Candidatus)[[:space:]]+", "", x, ignore.case=TRUE)
  clade <- if (grepl("_[A-Z]$", x)) sub("^.*_([A-Z])$", "\\1", x) else ""
  base <- sub("_[A-Z]$", "", x)
  ca <- ca_supplied || base %in% CA_GENERA
  list(base=base, suffix=clade, ca=ca)
}

genus_plotmath_one <- function(x) {
  a <- canonical_genus_parts(x)
  quoted <- function(z) deparse(z, width.cutoff=500L)
  if (a$ca) {
    result <- paste0('italic("Ca.")~', quoted(a$base))
  } else {
    result <- paste0("italic(", quoted(a$base), ")")
  }
  if (nzchar(a$suffix)) result <- paste0(result, "~", quoted(a$suffix))
  result
}
genus_plotmath_labels <- function(xs) {
  parse(text=vapply(xs, genus_plotmath_one, character(1)))
}
genus_caption_one <- function(x) {
  a <- canonical_genus_parts(x)
  main <- if (a$ca) paste0("*Ca.* ", a$base) else paste0("*", a$base, "*")
  if (nzchar(a$suffix)) paste(main, a$suffix) else main
}

check_unique <- function(keys, what) {
  if(anyNA(keys) || anyDuplicated(keys)) {
    bad <- if(anyNA(keys)) "Missing key" else keys[anyDuplicated(keys)]
    stop(what,": duplicate or missing comparison-specific feature key: ",bad)
  }
}

cat("Reading MAG taxonomy and curated functional-gene annotations...\n")
cat_header <- names(data.table::fread(CAT_FILE,sep="\t",nrows=0L,
  showProgress=FALSE,nThread=1L))
catcols <- c("dbAcession","geneProduct","GTDB-Genus")
if(length(setdiff(catcols,cat_header)))
  stop("Catalogue is missing required columns: ",
       paste(setdiff(catcols,cat_header),collapse=", "))
optional_gene_columns <- c("geneName","gene_name","GeneName",
  "geneSymbol","gene_symbol","GeneSymbol","gene_symbol_original",
  "Gene name","Gene Symbol","gene_name_original")
original_symbol_col <- optional_gene_columns[
  optional_gene_columns %in% cat_header]
original_symbol_col <- if(length(original_symbol_col)) original_symbol_col[1L] else NA_character_
catcols <- unique(c(catcols,if(!is.na(original_symbol_col)) original_symbol_col))
cat_all <- data.table::fread(CAT_FILE,sep="\t",select=catcols,
  showProgress=FALSE,nThread=1L,na.strings=c("","NA"))
cat_all[,Gene:=trimws(as.character(dbAcession))]
cat_all[,Product_original:=trimws(as.character(geneProduct))]
cat_all[,Product:=tolower(Product_original)]
cat_all[is.na(Product),Product:=""]
cat_all[,GTDB_genus_original:=trimws(as.character(`GTDB-Genus`))]
cat_all[,Genus:=clean_genus(`GTDB-Genus`)]
cat_all[,Gene_symbol_original:=if(!is.na(original_symbol_col))
  trimws(as.character(get(original_symbol_col))) else NA_character_]
cat_all <- cat_all[!is.na(Gene)&nzchar(Gene)]
cat_all[,Group:=""]
for(g in names(match_lists)) {
  vals <- tolower(trimws(as.character(match_lists[[g]])))
  cat_all[Group=="" & Product %chin% vals,Group:=g]
}
anno <- cat_all[Group %chin% GROUPS,.(Gene,Group,Genus)]
if(!nrow(anno)) stop("No functional genes matched the ORIGINAL curated product lists")
conflict <- anno[,.(N=uniqueN(Group)),by=Gene][N>1L]
if(nrow(conflict)) stop("Gene assigned to multiple plotted groups: ",conflict$Gene[1L])
anno <- unique(anno,by="Gene")
anno[,Genus:=clean_genus(Genus)]
check_unique(anno$Gene,"Functional gene catalogue")

cat_all[,MAG:=ifelse(grepl(":",Gene,fixed=TRUE),sub("^.*:","",Gene),NA_character_)]
mag_candidates <- unique(cat_all[!is.na(MAG)&nzchar(MAG)&Genus!="Unclassified",
  .(MAG,Gene,Genus)])
mag_votes <- mag_candidates[,.(N_genes=.N),by=.(MAG,Genus)]
data.table::setorder(mag_votes,MAG,-N_genes,Genus)
mag_conflicts <- mag_votes[,.(N_genera=.N),by=MAG][N_genera>1L]
if(nrow(mag_conflicts)) {
  warning(nrow(mag_conflicts)," MAGs have conflicting genus labels in the catalogue. ",
    "The most frequent label was selected; review MAG_genus_conflicts_review.csv")
}
mag_tax <- mag_votes[,head(.SD,1L),by=MAG][,.(MAG,Genus)]
mag_tax[,Genus:=clean_genus(Genus)]
check_unique(mag_tax$MAG,"MAG genus mapping")
comp_audit <- cat_all[grepl("competibacter", GTDB_genus_original, ignore.case=TRUE),
  .(Gene_annotations=.N, Distinct_genes=uniqueN(Gene),
    Distinct_MAGs=uniqueN(MAG[!is.na(MAG)])),
  by=.(Original_GTDB_genus=GTDB_genus_original,
       Genus_used_for_RNA_and_MAG_figures=Genus)]
if(any(comp_audit$Genus_used_for_RNA_and_MAG_figures != "Competibacter"))
  stop("Competibacter normalization did not consolidate all source names. Review taxonomy mapping.")
if(any(grepl("(^|[ _])Competibacter_A$",c(anno$Genus,mag_tax$Genus),ignore.case=TRUE)))
  stop("Unmerged Competibacter_A remains in RNA or MAG taxonomy")
message("Competibacter source groups consolidated: ",
  paste(unique(comp_audit$Original_GTDB_genus),collapse=", "),
  " -> Competibacter (RNA and MAG figures)")

read_fraction <- function(st) {
  ph <- if(substr(st,1L,2L)=="AN") "Anaerobic" else "Aerobic"
  agg <- unname(FRACTIONS[substr(st,4L,4L)])
  paths <- setNames(lapply(c("R","D","O"),function(model)
    file.path(ROOT,st,model,"res.csv")),c("R","D","O"))
  for(model in c("R","D"))
    require_cols(paths[[model]],c("Feature","log2FoldChange","padj",
      "baseMean","lfcSE","stat","pvalue"))
  if(!file.exists(paths[["O"]])) message("Offset fit not available for ",st)
  if(file.exists(paths[["O"]]))
    require_cols(paths[["O"]],c("Feature","log2FoldChange","padj",
      "Carrier_MAG","RNA_only_log2FC"))
  v <- lapply(paths,function(path) if(file.exists(path))
    data.table::fread(path,nThread=1L,showProgress=FALSE) else NULL)
  for(model in names(v)) if(!is.null(v[[model]])) {
    v[[model]][,`:=`(Fraction=st,Phase=ph,Aggregate=agg,Assay=model)]
    check_unique(mag_key(v[[model]]$Fraction,v[[model]]$Feature),
      paste(st,model))
  }
  v
}
files <- lapply(STRATA,read_fraction)
r_all <- rbindlist(lapply(files,`[[`,"R"),use.names=TRUE,fill=TRUE)
d_all <- rbindlist(lapply(files,`[[`,"D"),use.names=TRUE,fill=TRUE)
o_list <- Filter(Negate(is.null),lapply(files,`[[`,"O"))
o_all <- if(length(o_list)) rbindlist(o_list,use.names=TRUE,fill=TRUE) else data.table()
rm(files,o_list); gc(verbose=FALSE)

rk <- mag_key(r_all$Fraction,r_all$Feature)
dk <- mag_key(d_all$Fraction,d_all$Feature)
check_unique(rk,"All RNA-only fits")
check_unique(dk,"All MAG DNA-only fits")
if(nrow(o_all)) {
  ok <- mag_key(o_all$Fraction,o_all$Feature)
  check_unique(ok,"All DNA-offset fits")
  ix <- match(ok,rk)
  if(anyNA(ix)) stop("Offset result contains RNA genes missing from corresponding RNA-only result")
  delta <- abs(o_all$RNA_only_log2FC-r_all$log2FoldChange[ix])
  if(any(is.finite(delta)&delta>1e-6))
    stop("Mismatch of RNA-only log2FC in offset results: check that AGS_FIN5 files come from the same run")
}

d_all[,Genus:=clean_genus(mag_tax$Genus[match(Feature,mag_tax$MAG)])]
d_all[is.na(Genus)|!nzchar(Genus),Genus:="Unclassified"]

TAX_FILE <- file.path(DATA,"metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx")
rank_out_names <- c("MAG_kingdom","MAG_phylum","MAG_class","MAG_order",
                    "MAG_family","MAG_GTDB_genus","MAG_species",
                    "MAG_curated_genus","MAG_MIMAG_quality")
all_mag_ids <- unique(c(as.character(d_all$Feature),
  as.character(r_all$Carrier_MAG), as.character(o_all$Carrier_MAG),
  as.character(mag_tax$MAG)))
all_mag_ids <- all_mag_ids[!is.na(all_mag_ids) & nzchar(all_mag_ids)]
mag_annotation <- data.table::data.table(MAG=all_mag_ids)
for(nm in rank_out_names) mag_annotation[,(nm):=NA_character_]
if(file.exists(TAX_FILE)) {
  meta_mag <- data.table::as.data.table(readxl::read_excel(TAX_FILE,
    .name_repair="minimal"))
  if(!"OTU" %in% names(meta_mag)) stop("MAG classification file lacks OTU: ",TAX_FILE)
  meta_mag[,MAG:=trimws(as.character(OTU))]
  if(anyNA(meta_mag$MAG) || anyDuplicated(meta_mag$MAG))
    stop("MAG classification file has missing or duplicate OTU identifiers")
  xlsx_cols <- c(MAG_kingdom="Kingdom", MAG_phylum="Phylum",
    MAG_class="Class", MAG_order="Order", MAG_family="Family",
    MAG_GTDB_genus="Genus_old", MAG_species="Species",
    MAG_curated_genus="Genus", MAG_MIMAG_quality="MIMAG")
  nmatch <- sum(mag_annotation$MAG %in% meta_mag$MAG)
  message("MAG taxonomy lookup matched ",nmatch," / ",nrow(mag_annotation),
    " MAGs from the gene catalogue")
  tax_ix <- match(mag_annotation$MAG,meta_mag$MAG)
  for(outnm in names(xlsx_cols)) {
    src <- unname(xlsx_cols[[outnm]])
    if(src %in% names(meta_mag))
      mag_annotation[,(outnm):=as.character(meta_mag[[src]][tax_ix])]
  }
  if(nmatch==0L) warning("No MAG IDs match the MAG taxonomy workbook; ",
                         "GTDB ranks will be missing. Check MAG identifiers.")
} else {
  warning("MAG taxonomy workbook not found: ",TAX_FILE,
          ". Falling back to catalogue-based genus classification only.")
}
mag_annotation[,MAG_genus_for_figures:=mag_tax$Genus[
  match(MAG,mag_tax$MAG)]]
mag_annotation[,Genus_disagreement:=!is.na(MAG_curated_genus) &
  nzchar(MAG_curated_genus) &
  clean_genus(MAG_curated_genus)!=clean_genus(MAG_genus_for_figures)]
if(any(mag_annotation$Genus_disagreement,na.rm=TRUE)) {
  warning("MAG genus discrepancies found between MAG taxonomy and gene catalogue; ",
    "review Supplement_MAG_genus_disagreements_REVIEW.csv. Both source labels are retained.")
}

group_description <- c(
  PIT="Low-affinity phosphate transport / phosphate permease annotation",
  PST="Phosphate-specific ABC transport system (Pst components)",
  PPK="Polyphosphate kinase / polyphosphate:nucleotide phosphotransferases",
  ppgK="Polyphosphate-dependent glucokinase",
  PAP="Polyphosphate:AMP phosphotransferase",
  PPX="Exopolyphosphatase / Ppx-GppA-related proteins",
  phaC="Polyhydroxyalkanoate polymerase / synthase annotations",
  phaZ="Polyhydroxyalkanoate depolymerase annotations",
  glgA="Glycogen/starch synthase-related annotations",
  glgP="Glycogen/starch/alpha-glucan phosphorylase annotations",
  glgX="Glycogen debranching-related annotations",
  amyA="Alpha-amylase-related annotations",
  AMO="Ammonia/methane monooxygenase-related annotations; specificity unresolved",
  HAO="Hydroxylamine oxidoreductase-related annotations",
  NXR="Nitrite oxidoreductase-related annotations",
  narGHIJ="Respiratory nitrate reductase and associated subunits/chaperones",
  nirSK="NO-forming nitrite reductases; nirS/nirK family, not one gene",
  norBC_Z="Nitric oxide reductase catalytic/accessory subunits; norB/C/Z family",
  nosZ="Nitrous oxide reductase",
  norD="Nitric oxide reductase maturation / NorD accessory protein",
  nosDL="Nitrous oxide reductase maturation / NosD and NosL",
  nirBD="NAD(P)H-dependent ammonium-producing nitrite reductase-related proteins",
  NRF="Cytochrome c nitrite reductase / ammonia-forming nitrite reduction",
  glgB="Glucan branching enzyme-related annotations",
  glgC="Glucose-1-phosphate adenylyltransferase-related annotations",
  glgM="Alpha-maltose-1-phosphate synthase",
  amyB="Beta-amylase",
  amyM="Maltogenic amylase",
  MA="Cyclomaltodextrinase/maltogenic amylase/neopullulanase family"
)
stopifnot(all(names(match_lists) %in% names(group_description)))
group_class <- function(g) {
  out <- rep(NA_character_,length(g))
  out[g %in% c(P_GROUPS,"glgB","glgC","glgM","amyB","amyM","MA")] <-
    "Phosphate, polyphosphate, PHA or carbohydrate storage/metabolism"
  out[g %in% c(N_GROUPS,"AMO","HAO","norD","nosDL","nirBD","NRF")] <-
    "Nitrogen transformations or associated proteins"
  out
}

explicit_symbols <- c("narG","narH","narI","narJ","nirS","nirK",
  "norB","norC","norZ","norD","nosZ","nosD","nosL",
  "nxrA","nxrB","amoA","amoB","amoC","haoA","haoB",
  "pstA","pstB","pstC","pstS","ppk1","ppk2","ppgK",
  "phaC","phaZ","glgA","glgP","glgX","glgB","glgC",
  "glgM","amyA","amyB","amyM","nrfA","nrfB","nirB","nirD")
extract_explicit_symbol <- function(product) {
  if(is.na(product)||!nzchar(product)) return(NA_character_)
  matches <- explicit_symbols[vapply(explicit_symbols,function(sym)
    grepl(paste0("(?<![A-Za-z0-9])",sym,"(?![A-Za-z0-9])"),
      product,perl=TRUE,ignore.case=TRUE),logical(1))]
  if(length(matches)==1L) return(matches)
  if(length(matches)>1L) return(NA_character_)
  p <- tolower(product)
  if(grepl("copper-containing nitrite reductase|nitrite reductase, copper-containing",p))
    return("nirK")
  if(grepl("cytochrome cd1 nitrite reductase",p))
    return("nirS")
  if(grepl("^nitrite oxidoreductase( subunit a|, alpha subunit)$",p)) return("nxrA")
  if(grepl("^nitrite oxidoreductase( subunit b|, beta subunit)$",p)) return("nxrB")
  if(grepl("^nitric oxide reductase subunit b$",p)) return("norB")
  if(grepl("^nitric oxide reductase subunit c$",p)) return("norC")
  return(NA_character_)
}

unique_nonempty <- function(x) {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & nzchar(x)]
  x
}
consensus_one <- function(x) {
  x <- unique_nonempty(x)
  if(length(x)==1L) x else NA_character_
}
# Annotate only accessions represented in the DESeq2 results; retain all source
# catalogue rows for those accessions so conflicting annotations stay visible.
result_genes <- unique(c(as.character(r_all$Feature), as.character(o_all$Feature)))
result_genes <- result_genes[!is.na(result_genes) & nzchar(result_genes)]
cat_for_results <- unique(cat_all[Gene %chin% result_genes,
  .(Gene, Product_original, Gene_symbol_original, Group, GTDB_genus_original)])
gene_annotation <- cat_for_results[,.(
  Gene_product_original=consensus_one(Product_original),
  Gene_symbol_original=consensus_one(Gene_symbol_original),
  User_curated_gene_group=consensus_one(Group),
  Gene_catalogue_GTDB_genus=consensus_one(GTDB_genus_original),
  N_distinct_products=length(unique_nonempty(Product_original)),
  N_distinct_curated_groups=length(unique_nonempty(Group)),
  N_distinct_catalogue_genera=length(unique_nonempty(GTDB_genus_original))
),by=Gene]
check_unique(gene_annotation$Gene,"Gene annotation lookup")
gene_annotation[,`:=`(
  User_curated_group_description=unname(group_description[User_curated_gene_group]),
  User_curated_category=group_class(User_curated_gene_group),
  In_final_gene_figures=User_curated_gene_group %chin% GROUPS
)]
# The same protein description can occur in many genes; resolve it only once.
unique_products <- unique(gene_annotation$Gene_product_original)
product_symbols <- vapply(unique_products, extract_explicit_symbol, character(1))
gene_annotation[, Specific_gene_symbol_from_product :=
  product_symbols[match(Gene_product_original, unique_products)]]
gene_annotation[,Specific_symbol_status:=data.table::fifelse(
  !is.na(Specific_gene_symbol_from_product),
  "Explicit in product or uniquely specified enzyme/subunit",
  "Not resolved to a specific gene from product")]
conflicted <- gene_annotation[N_distinct_products>1L |
  N_distinct_curated_groups>1L | N_distinct_catalogue_genera>1L]
if(nrow(conflicted)) {
  warning(nrow(conflicted)," gene accessions have conflicting catalogue annotations; ",
    "conflicting catalogue annotations leave ambiguous fields blank")
}

COLNAMES_ANNOTATION <- c(
  Gene_product_original="Gene product (original catalogue annotation)",
  Gene_symbol_original="Gene name or symbol (original catalogue, if supplied)",
  Specific_gene_symbol_from_product="Specific gene symbol (supported by product description)",
  Specific_symbol_status="Specific gene symbol assignment status",
  User_curated_gene_group="User-curated gene category (original matching group)",
  User_curated_group_description="User-curated group biological description",
  User_curated_category="Broad functional category",
  In_final_gene_figures="Gene group included in final figures",
  Gene_catalogue_GTDB_genus="GTDB genus of gene (original catalogue)",
  MAG_kingdom="MAG GTDB domain/kingdom",
  MAG_phylum="MAG GTDB phylum",
  MAG_class="MAG GTDB class",
  MAG_order="MAG GTDB order",
  MAG_family="MAG GTDB family",
  MAG_GTDB_genus="MAG GTDB genus (original rank)",
  MAG_species="MAG GTDB species",
  MAG_curated_genus="MAG curated genus (MAG taxonomy file)",
  MAG_genus_for_figures="MAG genus used in figures (gene-catalogue mapping)",
  MAG_MIMAG_quality="MAG quality class (MIMAG taxonomy file)",
  Genus_disagreement="Gene catalogue / MAG taxonomy genus disagreement"
)
COLNAMES_COMMON <- c(
  Phase="Reactor phase",
  Aggregate="Aggregate size fraction",
  Feature="Feature identifier (gene accession in S1/S3; MAG ID in S2)",
  Genus="MAG genus (existing analysis assignment)",
  Carrier_MAG="Carrier MAG identifier",
  Gene_quality="Gene quality category (original analysis)",
  MAG_quality="Carrier MAG quality category (original analysis)",
  baseMean="DESeq2 mean normalized count",
  log2FoldChange="Estimated log2 fold change (Top vs Bottom)",
  lfcSE="Standard error of log2 fold change",
  stat="Wald test statistic",
  pvalue="Unadjusted Wald test P value",
  padj="Benjamini-Hochberg adjusted P value",
  Significant="Significant at BH FDR below 0.05",
  Direction="Direction of estimated change",
  Raw_T="Total raw reads in three Top samples",
  Raw_B="Total raw reads in three Bottom samples",
  N_T_passing_threshold="Top samples meeting read count threshold (0 to 3)",
  N_B_passing_threshold="Bottom samples meeting read count threshold (0 to 3)",
  N_all_passing_threshold="Total samples meeting read count threshold (0 to 6)",
  Filter_count_threshold="Read count threshold applied to this feature",
  Dispersion="DESeq2 estimated negative binomial dispersion"
)
COLNAMES_OFFSET <- c(
  DNA_min_raw="Minimum raw carrier MAG DNA reads (six samples)",
  Flag_DNA_min_below10="Carrier MAG DNA minimum below 10 reads (QC flag)",
  DNA_max_min="Maximum to minimum normalized carrier MAG DNA count ratio",
  DNA_B_norm="Mean normalized carrier MAG DNA counts at Bottom",
  DNA_T_norm="Mean normalized carrier MAG DNA counts at Top",
  DNA_log2FC_descriptive="Descriptive normalized MAG DNA log2 ratio (Top vs Bottom)",
  Flag_DNA_range50="MAG DNA normalized abundance range exceeds 50-fold (QC flag)",
  RNA_only_log2FC="Corresponding RNA-only DESeq2 log2 fold change",
  RNA_only_padj="Corresponding RNA-only DESeq2 BH adjusted P value",
  MAG_DNA_log2FC="Corresponding MAG DNA-only DESeq2 log2 fold change",
  MAG_DNA_padj="Corresponding MAG DNA-only DESeq2 BH adjusted P value"
)

make_data_table <- function(tab,model) {
  gene_idx <- if(model!="DNA") match(as.character(tab$Feature),
    gene_annotation$Gene) else integer(0L)
  mid <- if(model=="DNA") as.character(tab$Feature) else
    as.character(tab$Carrier_MAG)
  mid[is.na(mid) | !nzchar(mid)] <- NA_character_
  mag_idx <- match(mid,mag_annotation$MAG)
  tab2 <- data.table::copy(tab)
  if(model!="DNA") {
    gene_fields <- c("Gene_product_original","Gene_symbol_original",
      "Specific_gene_symbol_from_product","Specific_symbol_status",
      "User_curated_gene_group","User_curated_group_description",
      "User_curated_category","In_final_gene_figures",
      "Gene_catalogue_GTDB_genus")
    for(f in gene_fields) tab2[,(f):=gene_annotation[[f]][gene_idx]]
  }
  mag_fields <- c(rank_out_names,"MAG_genus_for_figures","Genus_disagreement")
  for(f in mag_fields) tab2[,(f):=mag_annotation[[f]][mag_idx]]
  if(model=="DNA") {
    if(!"Carrier_MAG" %in% names(tab2)) tab2[,Carrier_MAG:=as.character(Feature)]
  }
  leading <- c("Phase","Aggregate","Feature","Carrier_MAG",
    if(model!="DNA") c("Gene_product_original","Gene_symbol_original",
      "Specific_gene_symbol_from_product","Specific_symbol_status",
      "User_curated_gene_group","User_curated_group_description",
      "User_curated_category","In_final_gene_figures",
      "Gene_catalogue_GTDB_genus"),
    "MAG_genus_for_figures","MAG_GTDB_genus","MAG_curated_genus",
    "MAG_kingdom","MAG_phylum","MAG_class","MAG_order","MAG_family",
    "MAG_species","Genus_disagreement","MAG_MIMAG_quality","Genus",
    "Gene_quality","MAG_quality")
  stats <- c("baseMean","log2FoldChange","lfcSE","stat","pvalue",
    "padj","Significant","Direction","Raw_T","Raw_B",
    "N_T_passing_threshold","N_B_passing_threshold",
    "N_all_passing_threshold","Filter_count_threshold","Dispersion",
    if(model=="OFFSET") names(COLNAMES_OFFSET))
  selected <- unique(intersect(c(leading,stats),names(tab2)))
  x <- as.data.frame(tab2[,..selected],check.names=FALSE)
  keys <- c(COLNAMES_COMMON,COLNAMES_ANNOTATION,COLNAMES_OFFSET)
  names(x) <- unname(keys[names(x)])
  if(nrow(x)!=nrow(tab) ||
     !identical(as.character(tab$Feature),as.character(x[[
       "Feature identifier (gene accession in S1/S3; MAG ID in S2)"]])))
    stop("Supplement annotation altered test result row identity/order: ",model)
  x
}
notes <- function(id,title,filter_text,model_note) {
  data.frame(
    Item=c("Supplementary table","Analysis","Study design","Comparison",
      "Read-count prefilter","Normalization","Statistical testing",
      "Multiple testing","Biological interpretation","Results included",
      "Missing values","Annotations / gene products",
      "Specific gene symbol","User-curated gene category",
      "MAG taxonomy","MAG-level results","AMO/HAO plot exclusion"),
    Description=c(id,title,
      "Three independent Top and three independent Bottom biological parent samples; separate fits for each reactor phase and aggregate size fraction.",
      "Positive log2 fold change indicates higher estimated abundance at Top; negative indicates higher estimated abundance at Bottom.",
      filter_text,
      "DESeq2 poscounts size factors were calculated after each assay-specific prefilter, within phase and aggregate fraction.",
      "Negative binomial generalized linear model with Depth predictor; two-sided Wald tests.",
      "Benjamini-Hochberg correction within each phase-by-fraction model; significant if adjusted P < 0.05.",
      model_note,
      "Every tested feature is included (significant and nonsignificant). Offset results follow the original carrier-MAG coverage rule.",
      "Missing values are unknown/not applicable; never substitute zero, nonsignificance, or unverified gene assignments.",
      "Original geneProduct text from complete_genecatalogue.tsv, matched exactly on dbAcession (gene accession). Conflicting catalogue records are audited; no guessing.",
      "Specific gene symbol is filled only when explicit in the original product description or confidently specific to an enzyme/subunit. Broad categories (e.g., narGHIJ, nirSK, norBC_Z) are NOT individual-gene identities. The original catalogue symbol, if present, is retained separately.",
      "User-curated category comes from the supplied ordered gene-product matching lists. It is a category based on annotation text, not an orthology-confirmed gene name or expression model parameter. Some unassigned genes have blank categories.",
      "MAG lineage and MIMAG quality come from metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx, keyed by MAG/OTU, when present. The original catalogue genus and figure genus are shown separately; discordances are audited.",
      "DNA-only S2 is a MAG-level statistical result; there is no biologically valid single gene product/name or user-curated gene category for the whole MAG, so those fields are not fabricated.",
      "AMO and HAO were excluded from final figures, NOT from gene catalogue annotations or underlying DESeq2 tables."),
    stringsAsFactors=FALSE)
}
# A completed table is reusable only when its DESeq2 inputs, catalogue,
# GTDB taxonomy, annotation definitions, and exporter version are unchanged.
file_stamps <- function(files) {
  files <- unique(files[file.exists(files)])
  info <- file.info(files)
  data.frame(file = normalizePath(files, winslash = "/", mustWork = TRUE),
             size = as.numeric(info$size),
             modified = as.numeric(info$mtime), stringsAsFactors = FALSE)
}
rna_result_files <- unlist(lapply(STRATA, function(st)
  file.path(ROOT, st, c("R", "D", "O"), "res.csv")), use.names = FALSE)
TABLE_SIGNATURE <- list(
  exporter = "github-rna-supplementary-v2",
  sources = file_stamps(c(CAT_FILE, TAX_FILE, rna_result_files)),
  gene_groups = match_lists, group_descriptions = group_description,
  explicit_symbols = explicit_symbols, groups_plotted = GROUPS)

is_up_to_date <- function(output, extras = character()) {
  if (TABLE_FORCE_REBUILD || !file.exists(output) ||
      !all(file.exists(extras))) return(FALSE)
  state <- paste0(output, ".inputs.rds")
  if (!file.exists(state)) return(FALSE)
  old <- tryCatch(readRDS(state), error = function(e) NULL)
  identical(old, TABLE_SIGNATURE)
}

write_excel <- function(tab,model,path,title,filter_text,interpretation) {
  csv_path <- sub("\\.xlsx$", ".csv", path)
  csv_info <- sub("\\.csv$", "_Table_information.csv", csv_path)
  csv_groups <- sub("\\.csv$", "_Curated_gene_groups.csv", csv_path)
  dest <- if (TABLE_EXPORT_FORMAT == "xlsx") path else csv_path
  extras <- if (TABLE_EXPORT_FORMAT == "csv")
    c(csv_info, if (model != "DNA") csv_groups) else character()
  if (is_up_to_date(dest, extras)) {
    message("SUPPLEMENT: unchanged, skipping ", basename(dest))
    return(invisible(NULL))
  }

  start <- proc.time()[["elapsed"]]
  x <- make_data_table(tab, model)
  info <- notes(basename(path), title, filter_text, interpretation)
  if (TABLE_EXPORT_FORMAT == "csv") {
    # CSV preserves the complete Results columns and avoids slow XLSX serialization.
    data.table::fwrite(x, csv_path, na = "", nThread = 1L)
    data.table::fwrite(info, csv_info, na = "", nThread = 1L)
    if (model != "DNA") {
      data.table::fwrite(data.frame(
        `User-curated group`=names(group_description),
        `Functional description`=unname(group_description),
        `Broad category`=group_class(names(group_description)),
        `Included in final gene figures`=names(group_description) %in% GROUPS,
        check.names=FALSE), csv_groups, na="", nThread=1L)
    }
  } else {
    max_data <- 1048575L
    indices <- split(seq_len(nrow(x)), ceiling(seq_len(nrow(x))/max_data))
    if (!length(indices)) indices <- list(integer())
    wb <- setNames(lapply(indices, function(idx) x[idx,,drop=FALSE]),
      if (length(indices)==1L) "Results" else paste0("Results_",seq_along(indices)))
    wb[["Table_information"]] <- info
    if (model != "DNA") {
      wb[["Curated_gene_groups"]] <- data.frame(
        `User-curated group`=names(group_description),
        `Functional description`=unname(group_description),
        `Broad category`=group_class(names(group_description)),
        `Included in final gene figures`=names(group_description) %in% GROUPS,
        check.names=FALSE)
    }
    tmp <- tempfile(pattern="table_", tmpdir=dirname(path), fileext=".xlsx")
    on.exit(if (file.exists(tmp)) unlink(tmp), add=TRUE)
    writexl::write_xlsx(wb, tmp, format_headers=TRUE)
    if (file.exists(path)) unlink(path)
    if (!file.rename(tmp,path)) stop("Unable to move completed workbook to ",path)
  }
  # Record completion only after the full table has been successfully written.
  saveRDS(TABLE_SIGNATURE, paste0(dest, ".inputs.rds"))
  message("SUPPLEMENT: ", basename(dest), " (", nrow(x), " rows; ",
          round(proc.time()[["elapsed"]]-start, 1), " s)")
  invisible(NULL)
}
message("Annotated RNA supplementary tables: ", toupper(TABLE_EXPORT_FORMAT),
        "; force rebuild = ", TABLE_FORCE_REBUILD)
write_excel(r_all,"RNA",file.path(SUPP_DIR,"Supp_S1_RNA_only.xlsx"),
  "Supplementary Table S1. RNA-only differential transcript abundance (DESeq2), reactor Top versus Bottom, separately by phase and aggregate fraction.",
  "At least 10 RNA reads in two Top or two Bottom biological samples.",
  "Gene-level RNA read count differences; not corrected for carrier-MAG DNA abundance.")
if(nrow(o_all)) {
  write_excel(o_all,"OFFSET",file.path(SUPP_DIR,"Supp_S3_RNA_DNA_offset.xlsx"),
    "Supplementary Table S3. RNA differential transcript abundance relative to carrier-MAG DNA abundance (fixed DNA-offset DESeq2), reactor Top versus Bottom.",
    "RNA filter identical to Table S1, and at least one carrier-MAG DNA read in ALL six matched DNA samples.",
    "A fixed carrier-MAG DNA offset assumes proportional RNA scaling with estimated DNA abundance. A significant effect represents a DNA-relative transcript difference; it does not establish causal gene regulation. DNA counts near one read may be unstable.")
} else {
  message("No successful offset fit found; RNA-offset table omitted")
}

prepare_plot_data <- function() {
  r <- r_all[Feature %chin% anno$Gene & is.finite(log2FoldChange) &
    is.finite(padj) & padj<FDR_CUT]
  o <- if(nrow(o_all)) o_all[Feature %chin% anno$Gene &
    is.finite(log2FoldChange)&is.finite(padj)&padj<FDR_CUT] else data.table()
  if(!nrow(r) && !nrow(o)) return(data.table())
  if(nrow(r)) {
    ix <- match(r$Feature,anno$Gene)
    r[,`:=`(Group=anno$Group[ix],Genus=anno$Genus[ix],
      FC=log2FoldChange,Ref_RNA_FC=log2FoldChange,Method="RNA only")]
  }
  if(nrow(o)) {
    ix <- match(o$Feature,anno$Gene)
    o[,`:=`(Group=anno$Group[ix],Genus=anno$Genus[ix],
      FC=log2FoldChange,Ref_RNA_FC=RNA_only_log2FC,Method="RNA + MAG DNA offset")]
  }
  v <- rbindlist(list(r,o),use.names=TRUE,fill=TRUE)
  dv <- d_all[,.(Fraction,Carrier_MAG=Feature,MAG_FC=log2FoldChange,MAG_FDR=padj)]
  check_unique(mag_key(dv$Fraction,dv$Carrier_MAG),"MAG lookup")
  m <- match(mag_key(v$Fraction,v$Carrier_MAG),mag_key(dv$Fraction,dv$Carrier_MAG))
  v[,`:=`(MAG_FC=dv$MAG_FC[m], MAG_FDR=dv$MAG_FDR[m])]
  v[,MAG_status:=fifelse(is.na(MAG_FC)|is.na(MAG_FDR),
    "MAG DNA estimate/FDR unavailable",
    fifelse(MAG_FDR>=FDR_CUT,"MAG DNA not statistically significant",
      fifelse(sign(MAG_FC)==sign(Ref_RNA_FC),
        "MAG DNA significant, concordant direction",
        "MAG DNA significant, opposite direction")))]
  v[,Genus:=clean_genus(Genus)]
  v[,Family:=ifelse(Group %chin% P_GROUPS,"PAO_GAO","Nitrogen")]
  v[,Method:=factor(Method,levels=c("RNA only","RNA + MAG DNA offset"))]
  v[,Group:=factor(Group,levels=GROUPS)]
  v[,Aggregate:=factor(Aggregate,levels=unname(FRACTIONS))]
  v[]
}
plot_dat <- prepare_plot_data()

MODEL_FILL <- c("RNA only"="#B8C9D9","RNA + MAG DNA offset"="#F0CAA4")
MODEL_DOT <- c("RNA only"="#517FA9","RNA + MAG DNA offset"="#D78D43")

plot_theme <- function() {
  ggplot2::theme_bw(base_family="sans",base_size=20) +
    ggplot2::theme(
      plot.title=element_blank(),plot.subtitle=element_blank(),plot.caption=element_blank(),
      axis.title.x=element_text(size=24,face="bold",margin=margin(t=8)),
      axis.title.y=element_text(size=24,face="bold",margin=margin(r=10)),
      axis.text.x=element_text(size=24,face="bold.italic",colour="#252525"),
      axis.text.y=element_text(size=22,face="bold",colour="#252525"),
      legend.title=element_text(size=22,face="bold"),
      legend.text=element_text(size=22,face="plain"),
      legend.position="right",legend.justification="center",
      legend.key.width=grid::unit(.30,"in"),
      legend.key.height=grid::unit(.42,"in"),
      legend.spacing.y=grid::unit(.12,"in"),
      legend.margin=margin(0,0,0,0),
      panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
      panel.border=element_rect(colour="#9FA4AB",linewidth=.85),
      panel.spacing.y=grid::unit(.088,"in"), # 60% less than 0.22 in fig5
      strip.background=element_blank(),
      strip.placement="outside",
      strip.text.x=element_text(size=24,face="bold",hjust=0,
                                margin=margin(t=3,b=2,l=0)),
      plot.margin=margin(7,7,7,7)
    )
}
panels_of <- function(d) {
  aggs <- unname(FRACTIONS)
  used <- aggs[aggs %in% as.character(unique(d$Aggregate))]
  if(!length(used)) stop("No aggregate panels")
  labels <- if(length(used)>1)paste0("(",LETTERS[seq_along(used)],")") else ""
  names(labels) <- used
  list(used=used,labels=labels)
}

panel_axis_data <- function(v) {
  lim <- v[,.(lo=min(0,FC),hi=max(0,FC)),by=Panel]
  lim[,span:=pmax(hi-lo,0.25)]
  lim[,pad:=pmax(0.06*span,0.12)]
  lim[,`:=`(lower=lo-pad,upper=hi+pad)]
  limits_data <- data.table::rbindlist(list(
    lim[,.(Panel,limit=lower)],
    lim[,.(Panel,limit=upper)]
  ))
  grid_data <- lim[,{
    ticks <- pretty(c(lower,upper),n=5)
    .(yintercept=ticks[ticks>lower & ticks<upper])
  },by=Panel]
  list(limits=limits_data,grid=grid_data)
}

plot_rna <- function(data,order,name,title,community=FALSE) {
  v <- data.table::copy(data)
  v <- v[is.finite(FC)&!is.na(Group)&!is.na(Aggregate)]
  used <- order[order %in% as.character(unique(v$Group))]
  if(!length(used)) return(invisible(FALSE))
  v <- v[as.character(Group) %chin% used]
  pp <- panels_of(v)
  v[,Panel:=factor(pp$labels[as.character(Aggregate)],levels=unique(unname(pp$labels)))]
  v[,GeneIndex:=match(as.character(Group),used)]
  v[,BoxX:=GeneIndex+ifelse(Method=="RNA only",-.19,.19)]
  v[,ModelN:=.N,by=.(Panel,Group,Method)]
  boxes <- v[ModelN>=2]
  alts <- data.frame(idx=seq_along(used))
  alts <- alts[alts$idx %% 2L == 0L,,drop=FALSE]
  yax <- panel_axis_data(v)
  p <- ggplot(v,aes(x=BoxX,y=FC)) +
    geom_rect(data=alts,aes(xmin=idx-.5,xmax=idx+.5,ymin=-Inf,ymax=Inf),
      inherit.aes=FALSE,fill="#F1F3F5",colour=NA) +
    geom_hline(data=yax$grid,aes(yintercept=yintercept),
      inherit.aes=FALSE,colour="#DEE0E3",linewidth=.24) +
    geom_hline(yintercept=0,linetype="dashed",colour="#6B7076",linewidth=.65) +
    geom_blank(data=yax$limits,aes(x=1,y=limit),inherit.aes=FALSE) +
    geom_boxplot(data=boxes,aes(group=interaction(Panel,Group,Method),fill=Method),
      width=.32,position="identity",outlier.shape=NA,linewidth=.85,colour="#2D3136") +
    geom_point(aes(colour=Method),
      position=position_jitter(width=.04,height=0,seed=42L),size=2.5,alpha=.90) +
    facet_wrap(~Panel,ncol=1,strip.position="top",drop=TRUE,
      scales="free_y") +
    scale_y_continuous(expand=expansion(mult=0)) +
    scale_fill_manual(values=MODEL_FILL,guide="none",drop=FALSE) +
    scale_colour_manual(values=MODEL_DOT,breaks=names(MODEL_DOT),drop=FALSE,
      name="DESeq2 results:",
      labels=c("RNA only", "RNA+MAG offset")) +
    scale_x_continuous(breaks=seq_along(used),labels=unname(SHOW_GENE[used]),
      limits=c(.5,length(used)+.5),expand=expansion(mult=0)) +
    coord_cartesian(clip="on") +
    labs(x=NULL,y=if (all(as.character(v$Phase)=="Aerobic"))
      "RNA log2 fold change\n(Top versus Bottom)" else
      "RNA log2 fold change (Top versus Bottom)") +
    guides(colour=guide_legend(override.aes=list(size=5,alpha=1))) +
    plot_theme() +
    theme(
      axis.text.x=element_text(size=if(community) 23 else if(length(used)>=9L) 20 else 22,
                               face="bold",colour="#252525",margin=margin(t=6)),
      plot.margin=margin(9,14,9,14)
    )
  nh <- length(pp$used)
  crowded <- grepl("Competibacter|Contendobacter|Accumulibacter|Azonexus|Phosphoribacter",
                   name, ignore.case=TRUE)
  w <- if (community) max(12.5,min(19,length(used)*0.95+5.5)) else
       max(10.7,min(21.5,6.8 + 1.04*length(used) + (if(crowded) 1.4 else 0)))
  h <- nh*(if(community) 2.8 else 2.0)+2.0
  if(nh==4L) h <- 1.30*h
  if(length(used)>=6L) w <- 1.25*w
  dest <- if(community) RNA_COMM_DIR else RNA_GENUS_DIR
  ggsave(file.path(dest,paste0(name,".pdf")),p,width=w,height=h,units="in",
    device="pdf",bg="white",limitsize=FALSE)
  ggsave(file.path(dest,paste0(name,".png")),p,width=w,height=h,units="in",
    dpi=350,bg="white",limitsize=FALSE)
  message("FIGURE: ",name)
  invisible(TRUE)
}

if(nrow(plot_dat)) {
  for(ph in c("Anaerobic","Aerobic")) {
    tag <- if(ph=="Anaerobic") "AN" else "AE"
    plot_rna(plot_dat[Phase==ph&Family=="PAO_GAO"],P_GROUPS,
      paste0(tag,"_P_COMM"),paste(ph,"PAO/GAO community"),community=TRUE)
    plot_rna(plot_dat[Phase==ph&Family=="Nitrogen"],N_GROUPS,
      paste0(tag,"_N_COMM"),paste(ph,"nitrogen community"),community=TRUE)
    for(gen in PAO) plot_rna(plot_dat[Phase==ph&Family=="PAO_GAO"&Genus==gen],
      P_GROUPS,paste0(tag,"_P_",gen),paste(ph,genus_caption_one(gen),"PAO genes"))
    for(gen in GAO) plot_rna(plot_dat[Phase==ph&Family=="PAO_GAO"&Genus==gen],
      P_GROUPS,paste0(tag,"_G_",gen),paste(ph,genus_caption_one(gen),"GAO genes"))
    for(gen in NIT) plot_rna(plot_dat[Phase==ph&Family=="Nitrogen"&Genus==gen],
      N_GROUPS,paste0(tag,"_N_",gen),paste(ph,genus_caption_one(gen),"nitrogen genes"))
    plot_rna(plot_dat[Phase==ph&Genus=="Cellvibrio"],GROUPS,
      paste0(tag,"_Cellvibrio"),paste(ph,genus_caption_one("Cellvibrio"),"genes"))
  }
}
})

