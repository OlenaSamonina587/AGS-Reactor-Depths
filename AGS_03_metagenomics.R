# 03_metagenomics.R
# Fits MAG-only DESeq2 contrasts and generates GTDB-based abundance heatmaps, Bray-Curtis PCoA, parent-aware genus forest plots, parent-blocked aggregate-size PERMANOVA/PCoA, pairwise MAG-level DESeq2 and annotated metagenomic supplementary tables.

DATA_DIR <- normalizePath(Sys.getenv("AGS_DATA_DIR", unset = "."), winslash = "/", mustWork = TRUE)
RESULTS_DIR <- file.path(DATA_DIR, "results")
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

# Large-table export options (unrelated to the statistical methods or figures).
TABLE_EXPORT_FORMAT <- tolower(Sys.getenv("AGS_TABLE_EXPORT_FORMAT", unset = "xlsx"))
TABLE_FORCE_REBUILD <- tolower(Sys.getenv("AGS_FORCE_TABLE_REBUILD", unset = "false")) == "true"
if (!TABLE_EXPORT_FORMAT %in% c("xlsx", "csv")) stop("AGS_TABLE_EXPORT_FORMAT must be xlsx or csv")

# MAG-only DESeq2 contrasts
local({
required <- c("readxl", "DESeq2", "S4Vectors", "data.table")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
DATA_FILE <- file.path(DATA_DIR, "metag_otutable_GTDB_filtered_bacteria.xlsx")
META_FILE <- file.path(DATA_DIR, "metag_metadata_GTDB1.xlsx")
DESEQ_DIR <- file.path(RESULTS_DIR, "AGS_FIN5")
dir.create(DESEQ_DIR, showWarnings = FALSE, recursive = TRUE)
ct <- as.data.frame(readxl::read_excel(DATA_FILE, .name_repair = "minimal"), check.names = FALSE)
md <- as.data.frame(readxl::read_excel(META_FILE, .name_repair = "minimal"), check.names = FALSE)
ids <- trimws(as.character(ct[[1L]]))
mat <- as.matrix(ct[-1L]); suppressWarnings(storage.mode(mat) <- "numeric")
rownames(mat) <- ids
if (anyNA(mat) || any(mat < 0) || any(mat != round(mat))) stop("DNA counts must be nonnegative integers")
mat <- mat[!tolower(rownames(mat)) %in% c("unmapped", "unassigned"), , drop = FALSE]
storage.mode(mat) <- "integer"
if (anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat))) stop("Duplicate MAG or sample identifiers")
if (!all(c("Sample_name", "Phase", "Layer", "Aggregate") %in% names(md))) stop("Missing DNA metadata columns")
md$Sample_name <- trimws(as.character(md$Sample_name))
md$Phase <- trimws(as.character(md$Phase))
md$Depth <- trimws(as.character(md$Layer))
md$Aggregate <- trimws(as.character(md$Aggregate))
agg_map <- c("1_Floc"="Floc","2_Small"="Small","3_Medium"="Medium","4_Large"="Large")
md$Aggregate <- unname(agg_map[md$Aggregate])
if(anyNA(md$Aggregate))stop("Unrecognized aggregate codes")
if (!setequal(md$Sample_name, colnames(mat))) stop("DNA count columns/metadata mismatch")
phases <- c("Anaerobic","Aerobic"); aggs <- c("Floc","Small","Medium","Large")
# Avoid refitting unchanged MAG-only contrasts when regenerating tables/figures.
source_info <- file.info(c(DATA_FILE, META_FILE))
fit_signature <- list(code="github-mag-deseq2-v2",
  files=normalizePath(c(DATA_FILE, META_FILE),winslash="/",mustWork=TRUE),
  size=as.numeric(source_info$size), modified=as.numeric(source_info$mtime),
  DESeq2=as.character(utils::packageVersion("DESeq2")), alpha=0.05,
  filter="DNA >=1 read in >=2 Top AND >=2 Bottom; poscounts")
for (ph in phases) for (ag in aggs) {
  st <- paste0(if(ph=="Anaerobic")"AN" else "AE","_",
               switch(ag,Floc="F",Small="S",Medium="M",Large="L"))
  folder <- file.path(DESEQ_DIR,st,"D")
  res_path <- file.path(folder,"res.csv")
  state_path <- file.path(folder,"github_mag_fit.inputs.rds")
  prior <- if (file.exists(state_path)) tryCatch(readRDS(state_path),error=function(e)NULL) else NULL
  if (!TABLE_FORCE_REBUILD && file.exists(res_path) && identical(prior,fit_signature)) {
    message("Reusing unchanged MAG-only DESeq2: ",st)
    next
  }
  idx <- which(md$Phase==ph & md$Aggregate==ag)
  obs <- md[idx, , drop=FALSE]
  if(nrow(obs)!=6L || sum(obs$Depth=="Top")!=3L || sum(obs$Depth=="Bottom")!=3L)stop("Invalid contrast: ",ph," ",ag)
  obs <- obs[order(factor(obs$Depth, levels=c("Bottom","Top")), obs$Sample_name), , drop=FALSE]
  m <- mat[,obs$Sample_name, drop=FALSE]
  keep <- rowSums(m[,obs$Depth=="Top",drop=FALSE]>=1L)>=2L &
          rowSums(m[,obs$Depth=="Bottom",drop=FALSE]>=1L)>=2L
  m <- m[keep, , drop=FALSE]
  if(nrow(m)<2)stop("Insufficient MAGs for ",ph," ",ag)
  coldata <- S4Vectors::DataFrame(Depth=factor(obs$Depth,levels=c("Bottom","Top")),row.names=colnames(m))
  dds <- DESeq2::DESeqDataSetFromMatrix(m, colData=coldata, design=~Depth)
  dds <- DESeq2::estimateSizeFactors(dds,type="poscounts")
  sf <- as.numeric(DESeq2::sizeFactors(dds)); sf <- sf/exp(mean(log(sf)))
  DESeq2::sizeFactors(dds) <- sf
  dds <- DESeq2::DESeq(dds,test="Wald",fitType="parametric",parallel=FALSE,minReplicatesForReplace=Inf,quiet=TRUE)
  res <- as.data.frame(DESeq2::results(dds,contrast=c("Depth","Top","Bottom"),alpha=0.05,
                            independentFiltering=TRUE,parallel=FALSE))
  res$Feature <- rownames(res)
  res$Phase <- ph;res$Aggregate <- ag;res$Assay <- "D"
  res$Direction <- ifelse(is.na(res$log2FoldChange),"NA",ifelse(res$log2FoldChange>0,"Top",ifelse(res$log2FoldChange<0,"Bottom","Zero")))
  res$Significant <- !is.na(res$padj) & res$padj<0.05
  res$Filter_count_threshold <- 1L
  res$N_B_passing_threshold <- rowSums(m[,1:3,drop=FALSE]>=1L)
  res$N_T_passing_threshold <- rowSums(m[,4:6,drop=FALSE]>=1L)
  res$N_all_passing_threshold <- res$N_B_passing_threshold+res$N_T_passing_threshold
  res$Raw_B <- rowSums(m[,1:3,drop=FALSE]);res$Raw_T <- rowSums(m[,4:6,drop=FALSE])
  res$Dispersion <- DESeq2::dispersions(dds)
  res$Carrier_MAG <- res$Feature
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  data.table::fwrite(res,res_path,na="")
  saveRDS(fit_signature,state_path)
  message("MAG-only DESeq2 completed: ",st)
}
})

# MAG genus forest, Bray-Curtis PCoA, GTDB/MIMAG and community supplementary tables
local({
DATA_DIR <- DATA_DIR
COUNT_FILE <- file.path(DATA_DIR, "metag_otutable_GTDB_filtered_bacteria.xlsx")
TAX_FILE <- file.path(DATA_DIR, "metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx")
META_FILE <- file.path(DATA_DIR, "metag_metadata_GTDB1.xlsx")
OUT_DIR <- file.path(RESULTS_DIR, "MAG_Forest_PCoA")

FONT_FAMILY <- "Times New Roman"  # Requested publication font, used in all figures and Excel sheets.
SEED <- 20261122L
FDR_ALPHA <- 0.05
MIN_GENUS_READS_ALL_48 <- 30L
MIN_DETECTED_PARENTS_ALL_12 <- 3L
RUN_01PCT_PCOA_SENSITIVITY <- TRUE
DRAW_DESCRIPTIVE_ELLIPSES <- TRUE
LABEL_FRACTION_BUCKETS <- FALSE  # TRUE prints bucket codes for 24 points/panel
FIGURE_DPI <- 450L

DEPTH_SHAPES <- c(Top = 16, Bottom = 17)
LOCATION_LABELS <- c(Top = "Top (4.5 m)", Bottom = "Bottom (0.5 m)")
AGGREGATE_COLORS <- c(
  "Flocs" = "#4B8CFF", "Small granules" = "#00A835",
  "Medium granules" = "#E53E3E", "Large granules" = "#FF8C00"
)
FOREST_RATIO <- "Top/Bottom"
FOREST_BLUE <- "#1565C0"
FOREST_RED  <- "#C62828"

FOREST_FINAL_NAMES <- c(
  "Micropruina", "Tetrasphaera", "Ca. Lutibacillus",
  "Ca. Phosphoribacter", "Propionicimonas", "Ca. Contendobacter",
  "Phycicoccus", "Ca. Competibacter",
  "Propionivibrio", "Ca. Accumulibacter", "Azonexus",
  "Nitrosomonas", "Nitrospira", "Cellvibrio"
)

packages <- c("readxl", "openxlsx", "ggplot2", "vegan", "patchwork", "ggtext", "cowplot")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Required R package is missing: ", p)
}
for (f in c(COUNT_FILE, TAX_FILE, META_FILE))
  if (!file.exists(f)) stop("Missing input file: ", f)
set.seed(SEED)
if (.Platform$OS.type == "windows") {
  try(grDevices::windowsFonts(
    "Times New Roman" = grDevices::windowsFont("Times New Roman")),
    silent = TRUE)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
FIG_DIR <- file.path(OUT_DIR, "Figures_PDF_PNG")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
log_msg <- function(...) {
  s <- paste0(..., collapse = "")
  message(s)
}

save_plot <- function(p, stem, width, height) {
  ggplot2::ggsave(file.path(FIG_DIR, paste0(stem, ".pdf")), p,
                  width = width, height = height, units = "in", limitsize = FALSE,
                  device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf")
  ggplot2::ggsave(file.path(FIG_DIR, paste0(stem, ".png")), p,
                  width = width, height = height, units = "in", dpi = FIGURE_DPI,
                  bg = "white", limitsize = FALSE)

}

save_excel <- function(filename, sheets) {
  wb <- openxlsx::createWorkbook()
  openxlsx::modifyBaseFont(wb, fontSize = 11, fontName = FONT_FAMILY)
  for (nm in names(sheets)) {
    sheet_name <- substr(gsub("[^[:alnum:]_]", "_", nm), 1L, 31L)
    d <- as.data.frame(sheets[[nm]], stringsAsFactors = FALSE,
                       check.names = FALSE)
    if (!ncol(d)) d <- data.frame(Note = "No results")
    openxlsx::addWorksheet(wb, sheet_name, gridLines = FALSE)
    openxlsx::writeData(wb, sheet_name, d, withFilter = nrow(d) > 0)
    openxlsx::freezePane(wb, sheet_name, firstRow = TRUE)
    hdr <- openxlsx::createStyle(fontName = FONT_FAMILY, fontColour = "#FFFFFF", fgFill = "#17324D",
                                 textDecoration = "bold", wrapText = TRUE)
    openxlsx::addStyle(wb, sheet_name, hdr, rows = 1L,
                       cols = seq_len(ncol(d)), gridExpand = TRUE)
    widths <- vapply(names(d), function(s) min(40, max(14, nchar(s) + 1)),
                     numeric(1))
    openxlsx::setColWidths(wb, sheet_name, seq_len(ncol(d)), widths = widths)
  }
  openxlsx::saveWorkbook(wb, file.path(OUT_DIR, filename), overwrite = TRUE)
  log_msg("Saved workbook: ", filename)
}

ct <- as.data.frame(readxl::read_excel(COUNT_FILE, .name_repair = "minimal"),
                    check.names = FALSE)
tax <- as.data.frame(readxl::read_excel(TAX_FILE, .name_repair = "minimal"),
                     check.names = FALSE)
md <- as.data.frame(readxl::read_excel(META_FILE, .name_repair = "minimal"),
                    check.names = FALSE)
stopifnot("OTU" %in% names(ct),
          all(c("OTU", "Genus_old", "Genus") %in% names(tax)),
          all(c("Sample_name", "Phase", "Layer", "Aggregate") %in% names(md)))

MAG_ids <- trimws(as.character(ct$OTU))
samples <- setdiff(names(ct), "OTU")
if (anyNA(MAG_ids) || anyDuplicated(MAG_ids) || anyDuplicated(samples))
  stop("Non-unique or missing MAG/sample identifiers.")
if (anyDuplicated(as.character(tax$OTU))) stop("Duplicate MAGs in taxonomy.")
if (!all(MAG_ids %in% as.character(tax$OTU))) stop("MAGs missing taxonomy.")
if (!setequal(samples, as.character(md$Sample_name)) ||
    anyDuplicated(as.character(md$Sample_name)))
  stop("Metadata and count-matrix sample identifiers do not match uniquely.")

X <- as.matrix(ct[, samples, drop = FALSE])
suppressWarnings(storage.mode(X) <- "numeric")
if (any(!is.finite(X)) || any(X < 0) ||
    any(abs(X - round(X)) > 1e-8))
  stop("Count matrix must contain finite nonnegative whole-number reads.")
mag_counts <- matrix(X, nrow = length(MAG_ids), ncol = length(samples),
                     dimnames = list(MAG_ids, samples))
all_mapped <- colSums(mag_counts)
if (any(all_mapped <= 0)) stop("At least one sample has no MAG mapped reads.")

md <- md[match(samples, as.character(md$Sample_name)), , drop = FALSE]
md$Sample_name <- as.character(md$Sample_name)
md$Phase <- trimws(as.character(md$Phase))
md$Depth <- trimws(as.character(md$Layer))
md$Aggregate <- sub("^[0-9]+_", "", trimws(as.character(md$Aggregate)))
md$Aggregate[md$Aggregate == "Floc"] <- "Flocs"
md$Aggregate <- factor(md$Aggregate,
                       levels = c("Flocs", "Small", "Medium", "Large"))
md$Aggregate_full <- factor(
  as.character(md$Aggregate),
  levels = c("Flocs", "Small", "Medium", "Large"),
  labels = names(AGGREGATE_COLORS))
md$BucketCode <- sub("\\..*$", "", md$Sample_name)
md$ParentID <- paste(md$Phase, md$Depth, md$BucketCode, sep = "_")
rownames(md) <- md$Sample_name
if (anyNA(md$Aggregate) ||
    !all(md$Phase %in% c("Anaerobic", "Aerobic")) ||
    !all(md$Depth %in% c("Top", "Bottom")))
  stop("Unexpected phase/depth/aggregate values.")
if (ncol(mag_counts) != 48L ||
    !all(table(md$Phase, md$Depth, md$Aggregate) == 3L) ||
    length(unique(md$ParentID)) != 12L ||
    !all(table(md$ParentID, md$Aggregate) == 1L))
  stop("Expected 48 samples, 12 parents and 4 fractions per parent.")
parent_md <- unique(md[, c("ParentID", "BucketCode", "Phase", "Depth")])
parent_md <- parent_md[match(unique(md$ParentID), parent_md$ParentID),,
                       drop = FALSE]
rownames(parent_md) <- parent_md$ParentID
log_msg("Validated: ", nrow(mag_counts), " MAGs, ", ncol(mag_counts),
        " fraction samples, ", nrow(parent_md), " parents.")

tax <- tax[match(MAG_ids, as.character(tax$OTU)), , drop = FALSE]
tax$Genus_old <- trimws(as.character(tax$Genus_old))
tax$Genus <- trimws(as.character(tax$Genus))
valid_rank <- !is.na(tax$Genus_old) &
  grepl("^g__[^[:space:]]+", tax$Genus_old) &
  !(tolower(tax$Genus_old) %in% c("g__na", "g__n/a", "g__unknown",
                                 "g__unclassified"))
valid_curated <- !is.na(tax$Genus) & nzchar(tax$Genus) &
  !(tolower(tax$Genus) %in% c("na", "n/a", "unknown", "unclassified")) &
  !(tax$Genus %in% MAG_ids)
assigned <- valid_rank & valid_curated
if (!any(assigned)) stop("No reliable genus-rank assignments in taxonomy.")
old_by_name <- split(tax$Genus_old[assigned], tax$Genus[assigned])
collisions <- names(old_by_name)[vapply(old_by_name,
  function(z) length(unique(z)) > 1L, logical(1))]
name_by_old <- split(tax$Genus[assigned], tax$Genus_old[assigned])
if (any(vapply(name_by_old, function(z) length(unique(z)) > 1L,
               logical(1))))
  stop("A GTDB genus has multiple curated final names; resolve taxonomy.")
genus_name <- ifelse(assigned,
  ifelse(tax$Genus %in% collisions,
         paste0(tax$Genus, " [GTDB:", sub("^g__", "", tax$Genus_old), "]"),
         tax$Genus), NA_character_)
map_check <- unique(data.frame(Original = tax$Genus_old[assigned],
                               Display = genus_name[assigned]))
if (anyDuplicated(map_check$Original) || anyDuplicated(map_check$Display))
  stop("Non-unique mapping between original GTDB ranks and displayed genera.")

genus_counts <- rowsum(mag_counts[assigned, , drop = FALSE],
                       group = genus_name[assigned], reorder = TRUE)
if (any(colSums(genus_counts) > all_mapped))
  stop("Genus counts cannot exceed all-MAG mapped reads.")
G <- nrow(genus_counts)
genus_prop <- sweep(genus_counts, 2L, all_mapped, "/")
mag_prop <- sweep(mag_counts, 2L, all_mapped, "/")
genus_map <- unique(data.frame(
  Genus = genus_name[assigned], GTDB_genus = tax$Genus_old[assigned],
  Final_curated_name = tax$Genus[assigned], stringsAsFactors = FALSE))
genus_map <- genus_map[order(genus_map$Genus),, drop = FALSE]
log_msg("GTDB genus groups: ", G, "; assigned MAGs: ", sum(assigned),
        "; not genus-assigned (kept in denominators/PCoA): ", sum(!assigned),
        ".")

required_tax_ranks <- c("OTU", "Kingdom", "Phylum", "Class", "Order", "Family",
                        "Genus_old", "Species", "MIMAG", "Genus")
missing_tax_ranks <- setdiff(required_tax_ranks, names(tax))
if (length(missing_tax_ranks))
  stop("Taxonomy file lacks required columns: ",
       paste(missing_tax_ranks, collapse = ", "))
if (!identical(trimws(as.character(tax$OTU)), MAG_ids))
  stop("Taxonomy MAG identifiers became misaligned during lookup")

clean_tax_value <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | !nzchar(x) |
    tolower(x) %in% c("na", "n/a", "none", "null", "unknown", "unclassified")] <- NA_character_
  x
}
collapse_distinct <- function(x) {
  x <- clean_tax_value(x)
  x <- sort(unique(x[!is.na(x)]))
  if (!length(x)) NA_character_ else paste(x, collapse = "; ")
}
n_distinct_nonmissing <- function(x) {
  x <- clean_tax_value(x)
  length(unique(x[!is.na(x)]))
}

mag_membership <- data.frame(
  Genus = genus_name[assigned],
  MAG_ID = MAG_ids[assigned],
  Final_curated_genus = tax$Genus[assigned],
  GTDB_Kingdom = clean_tax_value(tax$Kingdom[assigned]),
  GTDB_Phylum = clean_tax_value(tax$Phylum[assigned]),
  GTDB_Class = clean_tax_value(tax$Class[assigned]),
  GTDB_Order = clean_tax_value(tax$Order[assigned]),
  GTDB_Family = clean_tax_value(tax$Family[assigned]),
  GTDB_Genus = clean_tax_value(tax$Genus_old[assigned]),
  GTDB_Species = clean_tax_value(tax$Species[assigned]),
  MIMAG_quality = clean_tax_value(tax$MIMAG[assigned]),
  stringsAsFactors = FALSE
)
mag_membership <- mag_membership[order(mag_membership$Genus,
                                       mag_membership$MAG_ID), , drop = FALSE]
rownames(mag_membership) <- NULL
if (nrow(mag_membership) != sum(assigned) ||
    anyNA(mag_membership$MAG_ID) || anyDuplicated(mag_membership$MAG_ID) ||
    !setequal(mag_membership$Genus, rownames(genus_counts)))
  stop("MAG membership does not match the genus groups used by the forest")

by_genus <- split(mag_membership, mag_membership$Genus)
genus_tax_summary <- do.call(rbind, lapply(by_genus, function(z) {
  q <- ifelse(is.na(z$MIMAG_quality), "Missing", z$MIMAG_quality)
  qc <- sort(table(q))
  ranks <- c("GTDB_Kingdom", "GTDB_Phylum", "GTDB_Class", "GTDB_Order",
             "GTDB_Family", "GTDB_Genus")
  data.frame(
    Genus = z$Genus[1L],
    Final_curated_genus = collapse_distinct(z$Final_curated_genus),
    GTDB_Kingdom = collapse_distinct(z$GTDB_Kingdom),
    GTDB_Phylum = collapse_distinct(z$GTDB_Phylum),
    GTDB_Class = collapse_distinct(z$GTDB_Class),
    GTDB_Order = collapse_distinct(z$GTDB_Order),
    GTDB_Family = collapse_distinct(z$GTDB_Family),
    GTDB_Genus = collapse_distinct(z$GTDB_Genus),
    GTDB_Species = collapse_distinct(z$GTDB_Species),
    n_distinct_GTDB_species = n_distinct_nonmissing(z$GTDB_Species),
    n_MAGs = nrow(z),
    Constituent_MAG_IDs = paste(z$MAG_ID, collapse = "; "),
    MIMAG_quality_codes_and_counts = paste(
      paste0(names(qc), ": ", as.integer(qc)), collapse = "; "),
    MIMAG_HQ_n = sum(q == "HQ"),
    MIMAG_MQ_n = sum(q == "MQ"),
    MIMAG_LQ_n = sum(q == "LQ"),
    MIMAG_other_or_missing_n = sum(!(q %in% c("HQ", "MQ", "LQ"))),
    Conflicting_higher_rank_assignments = any(vapply(
      z[ranks], n_distinct_nonmissing, integer(1)) > 1L),
    stringsAsFactors = FALSE
  )
}))
rownames(genus_tax_summary) <- NULL
genus_tax_summary <- genus_tax_summary[
  match(rownames(genus_counts), genus_tax_summary$Genus), , drop = FALSE]
if (anyNA(genus_tax_summary$Genus) ||
    !identical(genus_tax_summary$Genus, rownames(genus_counts)) ||
    sum(genus_tax_summary$n_MAGs) != sum(assigned))
  stop("Genus taxonomy summary does not match the MAG count grouping")
if (any(nchar(genus_tax_summary$Constituent_MAG_IDs) > 32000L))
  stop("A genus MAG-ID list exceeds the Excel cell limit; export it in chunks")
if (any(genus_tax_summary$Conflicting_higher_rank_assignments))
  warning("Conflicting higher-rank GTDB labels within some genus groups. ",
          "Review the MAG-level classification worksheet before publication.")
log_msg("Taxonomy/MIMAG: ", nrow(mag_membership),
        " genus-assigned MAGs across ", nrow(genus_tax_summary),
        " distinct resolved GTDB genus groups.")

parent_ids <- as.character(parent_md$ParentID)
parent_genus <- vapply(parent_ids, function(pid) {
  jj <- which(md$ParentID == pid)
  if (length(jj) != 4L) stop("Parent lacks four aggregate fractions: ", pid)
  rowMeans(genus_prop[, jj, drop = FALSE])
}, FUN.VALUE = numeric(G))
rownames(parent_genus) <- rownames(genus_prop)
colnames(parent_genus) <- parent_ids
if (any(!is.finite(parent_genus)) || any(parent_genus < 0))
  stop("Invalid parent proportions.")

keep_genus <- rowSums(genus_counts) >= MIN_GENUS_READS_ALL_48 &
  rowSums(parent_genus > 0) >= MIN_DETECTED_PARENTS_ALL_12

boot_index <- as.matrix(expand.grid(a = 1:3, b = 1:3, c = 1:3))
bootstrap_3v3 <- function(top, bottom) {
  means_top <- apply(boot_index, 1L, function(ix) mean(top[ix]))
  means_bottom <- apply(boot_index, 1L, function(ix) mean(bottom[ix]))
  rr <- as.vector(outer(means_top, means_bottom, function(t,b) log2(t/b)))
  frac <- mean(is.finite(rr))
  if (!all(is.finite(rr)))
    return(c(low = NA_real_, high = NA_real_, finite_fraction = frac))
  c(low = unname(stats::quantile(rr, .025, names = FALSE)),
    high = unname(stats::quantile(rr, .975, names = FALSE)),
    finite_fraction = frac)
}

parent_genus_test <- function(genus, ph) {
  ti <- which(parent_md$Phase == ph & parent_md$Depth == "Top")
  bi <- which(parent_md$Phase == ph & parent_md$Depth == "Bottom")
  if (length(ti) != 3L || length(bi) != 3L)
    stop("Expected three Top and Bottom parents per phase.")
  top <- as.numeric(parent_genus[genus, ti]) * 100
  bottom <- as.numeric(parent_genus[genus, bi]) * 100
  mt <- mean(top); mb <- mean(bottom)
  ratio_TB <- if (mt > 0 && mb > 0) log2(mt/mb) else NA_real_
  testable <- isTRUE(keep_genus[genus]) &&
    (stats::var(top) + stats::var(bottom) > 1e-16)
  wp <- wt <- wdf <- ci1 <- ci2 <- NA_real_
  if (testable) {
    fit <- tryCatch(stats::t.test(top, bottom, alternative = "two.sided",
                                   var.equal = FALSE), error = function(e) NULL)
    if (!is.null(fit)) {
      wp <- unname(fit$p.value)
      wt <- unname(fit$statistic)
      wdf <- unname(fit$parameter)
      ci1 <- unname(fit$conf.int[1L])
      ci2 <- unname(fit$conf.int[2L])
    }
  }
  bt <- if (is.finite(ratio_TB)) {
    suppressWarnings(bootstrap_3v3(top, bottom))
  } else c(low = NA_real_, high = NA_real_, finite_fraction = NA_real_)
  loo <- c(vapply(1:3, function(i) {
    if (mean(top[-i]) > 0 && mb > 0) log2(mean(top[-i])/mb) else NA_real_
  }, numeric(1)), vapply(1:3, function(i) {
    if (mt > 0 && mean(bottom[-i]) > 0) log2(mt/mean(bottom[-i])) else NA_real_
  }, numeric(1)))
  status <- if (!keep_genus[genus]) "Filtered_low_information" else
    if (is.na(wp)) "Welch_not_estimable" else
    if (!is.finite(ratio_TB)) "Ratio_undefined_one_depth_mean_zero" else "Tested"
  data.frame(Genus = genus, Phase = ph,
    Mean_Top_pct = mt, Mean_Bottom_pct = mb,
    log2_Top_over_Bottom = ratio_TB,
    log2_Bottom_over_Top = if (is.finite(ratio_TB)) -ratio_TB else NA_real_,
    Welch_mean_difference_Top_minus_Bottom_pct = mt-mb,
    Welch_diff_CI95_low_pct = ci1, Welch_diff_CI95_high_pct = ci2,
    Welch_t = wt, Welch_df = wdf, Welch_pvalue = wp,
    Boot_CI95_Top_over_Bottom_low = unname(bt["low"]),
    Boot_CI95_Top_over_Bottom_high = unname(bt["high"]),
    Boot_fraction_finite = unname(bt["finite_fraction"]),
    Detected_Top_parents_n3 = sum(top>0),
    Detected_Bottom_parents_n3 = sum(bottom>0),
    Leave_one_parent_out_direction_consistent =
      if (is.finite(ratio_TB) && all(is.finite(loo)))
        all(sign(loo) == sign(ratio_TB)) else NA,
    Test_status = status, stringsAsFactors = FALSE)
}

log_msg("Calculating all-genus parent-aware ratios, Welch tests and bootstrap...")
rows <- vector("list", 2L * nrow(genus_prop))
k <- 0L
for (ph in c("Anaerobic", "Aerobic")) for (genus in rownames(genus_prop)) {
  k <- k + 1L
  rows[[k]] <- parent_genus_test(genus, ph)
}
S3 <- do.call(rbind, rows)
rownames(S3) <- NULL
S3$BH_FDR_within_phase <- NA_real_
for (ph in c("Anaerobic", "Aerobic")) {
  ix <- which(S3$Phase == ph & is.finite(S3$Welch_pvalue))
  S3$BH_FDR_within_phase[ix] <- stats::p.adjust(S3$Welch_pvalue[ix],
                                                method = "BH")
}
S3$Significant_BH_FDR_0_05 <- !is.na(S3$BH_FDR_within_phase) &
  S3$BH_FDR_within_phase < FDR_ALPHA
S3$Boot_CI95_Bottom_over_Top_low <- -S3$Boot_CI95_Top_over_Bottom_high
S3$Boot_CI95_Bottom_over_Top_high <- -S3$Boot_CI95_Top_over_Bottom_low
S3$n_MAGs_assigned_to_genus <- as.integer(table(genus_name[assigned])[
  S3$Genus])
S3$GTDB_genus <- genus_map$GTDB_genus[match(S3$Genus, genus_map$Genus)]
S3$Total_reads_all_48 <- rowSums(genus_counts)[S3$Genus]
S3$Detected_parents_all_12 <- rowSums(parent_genus>0)[S3$Genus]
tax_idx <- match(S3$Genus, genus_tax_summary$Genus)
if (anyNA(tax_idx) ||
    !identical(as.integer(S3$n_MAGs_assigned_to_genus),
               as.integer(genus_tax_summary$n_MAGs[tax_idx])))
  stop("Taxonomy MAG totals do not equal the genus MAG totals in Table S3")
S3$Final_curated_genus <- genus_tax_summary$Final_curated_genus[tax_idx]
for (col in c("GTDB_Kingdom", "GTDB_Phylum", "GTDB_Class", "GTDB_Order",
              "GTDB_Family", "GTDB_Species", "n_distinct_GTDB_species",
              "Constituent_MAG_IDs", "MIMAG_quality_codes_and_counts",
              "MIMAG_HQ_n", "MIMAG_MQ_n", "MIMAG_LQ_n",
              "MIMAG_other_or_missing_n", "Conflicting_higher_rank_assignments")) {
  S3[[col]] <- genus_tax_summary[[col]][tax_idx]
}
S3 <- S3[, c("Genus", "Final_curated_genus", "GTDB_Kingdom",
  "GTDB_Phylum", "GTDB_Class", "GTDB_Order", "GTDB_Family",
  "GTDB_genus", "GTDB_Species", "n_distinct_GTDB_species",
  "n_MAGs_assigned_to_genus", "Constituent_MAG_IDs",
  "MIMAG_quality_codes_and_counts", "MIMAG_HQ_n", "MIMAG_MQ_n",
  "MIMAG_LQ_n", "MIMAG_other_or_missing_n",
  "Conflicting_higher_rank_assignments", "Phase",
  "Test_status", "Mean_Top_pct", "Mean_Bottom_pct",
  "log2_Top_over_Bottom", "log2_Bottom_over_Top",
  "Boot_CI95_Top_over_Bottom_low", "Boot_CI95_Top_over_Bottom_high",
  "Boot_CI95_Bottom_over_Top_low", "Boot_CI95_Bottom_over_Top_high",
  "Boot_fraction_finite", "Welch_mean_difference_Top_minus_Bottom_pct",
  "Welch_diff_CI95_low_pct", "Welch_diff_CI95_high_pct",
  "Welch_t", "Welch_df", "Welch_pvalue", "BH_FDR_within_phase",
  "Significant_BH_FDR_0_05", "Detected_Top_parents_n3",
  "Detected_Bottom_parents_n3", "Detected_parents_all_12",
  "Total_reads_all_48", "Leave_one_parent_out_direction_consistent")]
log_msg("Overall tests fitted: ", sum(is.finite(S3$Welch_pvalue)),
        "; BH-significant within phases: ",
        sum(S3$Significant_BH_FDR_0_05), ".")

perm_stat <- function(D, group) {
  dm <- as.matrix(D)
  n <- nrow(dm)
  H <- diag(n) - matrix(1/n, n, n)
  Gm <- H %*% (-0.5*dm^2) %*% H
  xx <- stats::model.matrix(~factor(group, levels=c("Bottom", "Top")))
  PP <- xx %*% solve(crossprod(xx)) %*% t(xx)
  ssT <- sum(diag(Gm)); ssM <- sum(diag(PP %*% Gm))
  ssE <- ssT-ssM
  if (ssT < 1e-12 || ssE < 1e-12)
    return(c(R2 = NA_real_, pseudoF = NA_real_))
  c(R2 = ssM/ssT, pseudoF = (ssM/(ncol(xx)-1))/(ssE/(n-ncol(xx))))
}

community_stats <- function(mat, m6, phase, scope, variant) {
  if (ncol(mat) != 6L ||
      sum(m6$Depth == "Top") != 3L || sum(m6$Depth == "Bottom") != 3L)
    stop("Community test needs six independent parents (3 per depth).")
  D <- vegan::vegdist(t(mat), method="bray")
  grp <- as.character(m6$Depth)
  obs <- perm_stat(D, grp)
  perms <- utils::combn(1:6, 3)
  all_F <- apply(perms, 2, function(i) {
    perm_grp <- rep("Bottom", 6L)
    perm_grp[i] <- "Top"
    perm_stat(D, perm_grp)["pseudoF"]
  })
  p_exact <- if (is.finite(obs["pseudoF"]))
    mean(all_F >= obs["pseudoF"] - 1e-10, na.rm = TRUE) else NA_real_
  dispersion_F <- function(g) {
    bd <- suppressWarnings(vegan::betadisper(D,
      group=factor(g,levels=c("Bottom","Top")), type="centroid",
      bias.adjust=FALSE))
    as.numeric(stats::anova(bd)[1L, "F value"])
  }
  bd <- suppressWarnings(vegan::betadisper(D,
     group=factor(grp,levels=c("Bottom","Top")), type="centroid",
     bias.adjust=FALSE))
  disp_obs <- dispersion_F(grp)
  disp_all <- apply(perms, 2, function(i) {
    perm_grp <- rep("Bottom",6L); perm_grp[i] <- "Top"
    tryCatch(dispersion_F(perm_grp), error=function(e) NA_real_)
  })
  disp_exact <- if (is.finite(disp_obs) && any(is.finite(disp_all)))
    mean(disp_all[is.finite(disp_all)] >= disp_obs - 1e-10) else NA_real_
  set.seed(SEED + if (phase=="Anaerobic") 1L else 2L)
  perm_bd <- tryCatch(vegan::permutest(bd, permutations=999),
                      error=function(e) NULL)
  disp_residual_p <- if (!is.null(perm_bd))
    as.numeric(perm_bd$tab[1L,"Pr(>F)"]) else NA_real_
  distances <- tapply(bd$distances, grp, mean)
  data.frame(Phase=phase, Version=variant, Unit=scope,
    Independent_parents_Top=3L, Independent_parents_Bottom=3L,
    PERMANOVA_Bray_R2 = unname(obs["R2"]),
    PERMANOVA_pseudoF = unname(obs["pseudoF"]),
    PERMANOVA_exact_p = unname(p_exact),
    Exact_label_allocations= ncol(perms),
    PERMDISP_centroid_F = disp_obs,
    PERMDISP_permutest_p_999 = disp_residual_p,
    PERMDISP_exact_label_p_exploratory = disp_exact,
    Mean_centroid_distance_Top = as.numeric(distances["Top"]),
    Mean_centroid_distance_Bottom = as.numeric(distances["Bottom"]),
    stringsAsFactors=FALSE)
}

pcoa_scores <- function(mat, m, version, scope) {
  DD <- vegan::vegdist(t(mat), method="bray")
  oo <- stats::cmdscale(DD, eig=TRUE, add=FALSE, k=2L)
  pp <- as.matrix(oo$points)
  eig <- oo$eig[oo$eig > 1e-10]
  if (length(eig) < 2L) stop("Too few nonzero ordination dimensions.")
  scores <- data.frame(Version=version, Scope=scope,
     Sample_or_parent=colnames(mat), Phase=as.character(m$Phase),
     Depth=as.character(m$Depth), BucketCode=as.character(m$BucketCode),
     Aggregate=if ("Aggregate_full" %in% names(m))
       as.character(m$Aggregate_full) else "Overall parent",
     PCoA1=pp[,1], PCoA2=pp[,2],
     PCoA1_explained_pct=100*eig[1]/sum(eig),
     PCoA2_explained_pct=100*eig[2]/sum(eig),
     stringsAsFactors=FALSE)
  scores
}

log_msg("Computing unfiltered and 0.1%-filtered PCoA + parent-level tests...")
S4_list <- list(); indiv_list <- list(); parent_list <- list()
versions <- if (RUN_01PCT_PCOA_SENSITIVITY)
  c("Unfiltered", "Filtered_0p1pct") else "Unfiltered"
for (ver in versions) for (ph in c("Anaerobic", "Aerobic")) {
  ii <- which(md$Phase==ph)
  sub <- mag_prop[, ii, drop=FALSE]
  if (ver=="Filtered_0p1pct") {
    keep <- rowSums(sub >= 0.001) > 0L
    sub <- sub[keep, , drop=FALSE]
    if (nrow(sub) < 2L || any(colSums(sub)<=0))
      stop("Filtering removed all count signal in ",ph)
    sub <- sweep(sub,2L,colSums(sub),"/")
  }
  m24 <- md[ii,,drop=FALSE]
  indiv_list[[paste(ver,ph,sep="_")]] <- pcoa_scores(sub,m24,ver,
                                                       "Individual_24_fractions")
  pidx <- which(parent_md$Phase==ph)
  par6 <- vapply(as.character(parent_md$ParentID[pidx]),function(pid) {
    jj <- which(m24$ParentID==pid)
    rowMeans(sub[, jj, drop=FALSE])
  }, FUN.VALUE=numeric(nrow(sub)))
  colnames(par6) <- as.character(parent_md$ParentID[pidx])
  rownames(par6) <- rownames(sub)
  pm <- parent_md[pidx,,drop=FALSE]
  parent_list[[paste(ver,ph,sep="_")]] <- pcoa_scores(par6,pm,ver,
                                                       "Overall_6_parents")
  S4_list[[paste(ver,ph,"Parent",sep="_")]] <-
    community_stats(par6,pm,ph,"Overall_6_parents",ver)
  for (agg in levels(md$Aggregate)) {
    j <- which(m24$Aggregate==agg)
    if (length(j)!=6L) stop("Unexpected size of aggregate group.")
    S4_list[[paste(ver,ph,agg,sep="_")]] <-
      community_stats(sub[,j,drop=FALSE],m24[j,,drop=FALSE],
                      ph,paste0(agg,"_6_parents"),ver)
  }
}
S4 <- do.call(rbind,S4_list); rownames(S4) <- NULL
PCOA_individual <- do.call(rbind,indiv_list); rownames(PCOA_individual) <- NULL
PCOA_parent <- do.call(rbind,parent_list); rownames(PCOA_parent) <- NULL

methods_overall <- data.frame(
  Topic=c("Biological unit","Sample denominator","Taxonomy","Parent construction",
    "Overall effect","Forest axis","Statistical test","FDR","Bootstrap interval",
    "Zero handling","Pre-filter","Interpretation", "MAG identity",
    "MAG quality", "Species and heterogeneous lineages", "Selected forest groups"),
  Explanation=c(
    "Three independent parent mixed-liquor buckets per depth per phase; four fractions from each parent.",
    "Numerator: mapped reads summed over genuine GTDB-assigned MAGs within a genus; denominator: ALL MAG-mapped reads in that sample, including unassigned MAGs.",
    "Full GTDB classification is copied from the input taxonomy table (Kingdom, Phylum, Class, Order, Family, original GTDB Genus, Species). Distinct original GTDB genus groups are tested separately. When several original GTDB groups share one curated name, the forest selects the group with the most mapped reads and identifies it in the selected-genus and mapping sheets. Species labels and higher-rank conflicts are not silently resolved.",
    "Equal arithmetic mean of Flocs, Small, Medium and Large fraction proportions within each parent; no biomass weights.",
    "log2(mean parent abundance at Top / mean parent abundance at Bottom); reverse sign is also supplied.",
    "Figure forest uses log2(Top / Bottom), so positive is Top (blue) and negative is Bottom (red).",
    "Two-sided Welch t-test on untransformed parent relative-abundance percentages, 3 vs 3; assumptions are fragile at n=3.",
    "BH correction independently for all estimable genus p-values within each phase.",
    "Exploratory percentile bootstrap over all 729 ordered 3-parent-vs-3-parent resamples, with replacement; not an FDR-adjusted hypothesis test.",
    "No replacement of zeros. When one depth mean is zero, finite log2 ratio is undefined; Welch may remain estimable.",
    paste0("At least ", MIN_GENUS_READS_ALL_48, " total reads across 48 samples AND detection in ", MIN_DETECTED_PARENTS_ALL_12, " of 12 parents, prespecified before depth tests."),
    "Read representation among MAG-mapped reads, NOT cells or biomass-weighted whole-reactor abundance; only one sampling event/reaction system.",
    "Constituent_MAG_IDs lists the exact count-table MAGs used for each resolved GTDB genus group. Genus_MAG_membership supplies one row per MAG and the complete original taxonomy.",
    "MIMAG quality codes (e.g., HQ/MQ/LQ) are taken directly from the source taxonomy file. The summary reports counts by category, without recomputing completeness/contamination or upgrading quality labels.",
    "Multiple species assigned within a genus are joined with semicolons in the summary; the per-MAG sheet gives the exact species. Conflicting higher-rank labels are flagged for review.",
    "Selected_genera contains only the exact resolved GTDB genus groups plotted in the forest, not every GTDB group sharing a figure display name. See the Selected_genera and Genus_taxonomy_summary worksheets for the final taxon selection.")
)
methods_community <- data.frame(
 Topic=c("Input","Unfiltered","Filtered sensitivity","Parent profile",
         "PCoA","PERMANOVA","PERMDISP","Descriptive ellipses",
         "Small-sample limitation","Phase interpretation"),
 Explanation=c(
   "Bray-Curtis computed from within-sample MAG read proportions; all 2,356 MAGs, regardless of genus assignment.",
   "Primary analysis uses all MAGs without a 0.1% filter.",
   "For optional sensitivity, per phase keep MAGs reaching 0.1% in at least one fraction sample; renormalize each retained sample; recompute ordinations and tests.",
   "Each of six parent profiles per phase is the equal mean of its four fraction relative-MAG profiles.",
   "Phase-specific Bray-Curtis PCoA using cmdscale(add=FALSE), as in supplied design; axis percentages use positive eigenvalue inertia. Negative eigenvalues are possible.",
   "Exact depth label test enumerating all choose(6,3)=20 allocations of three Top and three Bottom original parents; unmodified Bray-Curtis distances.",
   "vegan betadisper(group centroid), F statistic and 999 residual permutations, with supplementary exact-label exploratory p-value.",
   "User-designed stat_ellipse(type=norm, level=0.95) curves based on three replicates; visually descriptive, NOT reliable 95% confidence regions.",
   "No statistically significant PERMANOVA p below 0.05 is possible under balanced 3 vs 3 exact two-group label test with symmetric F statistic; interpret R2 descriptively.",
   "Significant in one phase and not another is not a formal Phase x Depth interaction test.")
)

save_excel("Table_S4_Community_PCoA_PERMANOVA.xlsx", list(
  Community_tests=S4, Methods=methods_community))

selected_rows <- lapply(FOREST_FINAL_NAMES, function(final) {
  candidates <- genus_map$Genus[genus_map$Final_curated_name == final]
  if (length(candidates) == 0L) {
    log_msg("Absent curated forest genus (skipping): ", final)
    return(NULL)
  }
  read_totals <- rowSums(genus_counts)[candidates]
  chosen <- candidates[which.max(read_totals)]
  if (length(candidates) > 1L) {
    log_msg("Curated forest genus ", final, " maps to ", length(candidates),
            " GTDB groups. Using ", chosen, " (highest mapped reads); ",
            "not pooling GTDB genera.")
  }
  data.frame(
    Genus = chosen,
    Final_name_for_figure = final,
    Original_GTDB_genus = genus_map$GTDB_genus[
      match(chosen, genus_map$Genus)],
    Candidate_GTDB_genus_groups = length(candidates),
    Total_MAG_mapped_reads_selected = unname(read_totals[which.max(read_totals)]),
    stringsAsFactors = FALSE
  )
})
selection <- do.call(rbind, Filter(Negate(is.null), selected_rows))
if (is.null(selection) || !nrow(selection))
  stop("No functional genus name matched the curated taxonomy.")
if (anyDuplicated(selection$Genus) ||
    anyDuplicated(selection$Final_name_for_figure))
  stop("Nonunique genus mapping for selected forest figure.")

selected_names <- as.character(selection$Final_name_for_figure)
forest <- S3[S3$Genus %in% selection$Genus, , drop = FALSE]
forest$Final_name_for_figure <- selection$Final_name_for_figure[
  match(forest$Genus, selection$Genus)]
forest$Original_GTDB_genus <- selection$Original_GTDB_genus[
  match(forest$Genus, selection$Genus)]
forest$Forest_log2FC_Top_vs_Bottom <- forest$log2_Top_over_Bottom
forest$Forest_CI_low <- forest$Boot_CI95_Top_over_Bottom_low
forest$Forest_CI_high <- forest$Boot_CI95_Top_over_Bottom_high
forest$Depth_enrichment <- ifelse(
  is.na(forest$Forest_log2FC_Top_vs_Bottom), NA_character_,
  ifelse(forest$Forest_log2FC_Top_vs_Bottom > 0, "Higher at Top",
         ifelse(forest$Forest_log2FC_Top_vs_Bottom < 0,
                "Higher at Bottom", "No difference")))
forest$Depth_enrichment <- factor(
  forest$Depth_enrichment,
  levels = c("Higher at Top", "Higher at Bottom", "No difference"))
forest$Final_name_for_figure <- factor(
  forest$Final_name_for_figure, levels = rev(selected_names))

forest_selected_table <- S3[S3$Genus %in% selection$Genus, , drop = FALSE]
if (nrow(forest_selected_table) != 2L * nrow(selection))
  stop("Forest selected Table S3 rows do not match one row per genus×phase")
selected_idx <- match(forest_selected_table$Genus, selection$Genus)
forest_selected_table$Final_name_for_figure <-
  selection$Final_name_for_figure[selected_idx]
forest_selected_table$Alternative_GTDB_groups_sharing_curated_name <-
  selection$Candidate_GTDB_genus_groups[selected_idx] - 1L
forest_selected_table <- forest_selected_table[
  order(match(forest_selected_table$Final_name_for_figure, FOREST_FINAL_NAMES),
        match(forest_selected_table$Phase, c("Anaerobic", "Aerobic"))),,
  drop = FALSE]
selected_membership <- mag_membership[
  mag_membership$Genus %in% selection$Genus, , drop = FALSE]

save_excel("Table_S3_Overall_ParentAware_Genera.xlsx", list(
  All_genera = S3,
  Selected_genera = forest_selected_table,
  Genus_taxonomy_summary = genus_tax_summary,
  Genus_MAG_membership = mag_membership,
  Selected_forest_MAGs = selected_membership,
  Methods = methods_overall
))


FOREST_POINT_COLORS <- c(
  "Higher at Top" = FOREST_BLUE,
  "Higher at Bottom" = FOREST_RED,
  "No difference" = "#555555"
)

format_genus_markdown <- function(z) {
  z <- as.character(z)
  ifelse(grepl("^Ca\\. ", z),
         paste0("<i>Ca.</i> ", sub("^Ca\\. ", "", z)),
         paste0("<i>", z, "</i>"))
}
forest_y_labels <- stats::setNames(format_genus_markdown(selected_names),
                                  selected_names)

make_forest <- function(phase, tag) {
  d <- forest[forest$Phase == phase, , drop = FALSE]
  d$Final_name_for_figure <- factor(as.character(d$Final_name_for_figure),
                                    levels = rev(selected_names))
  ptd <- d[is.finite(d$Forest_log2FC_Top_vs_Bottom), , drop = FALSE]
  cid <- ptd[is.finite(ptd$Forest_CI_low) &
               is.finite(ptd$Forest_CI_high), , drop = FALSE]
  ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "#333333", linewidth = 0.55) +
    ggplot2::geom_segment(
      data = cid,
      ggplot2::aes(x = Forest_CI_low, xend = Forest_CI_high,
                   y = Final_name_for_figure, yend = Final_name_for_figure),
      color = "#686868", linewidth = 0.7, inherit.aes = FALSE) +
    ggplot2::geom_segment(
      data = cid,
      ggplot2::aes(x = Forest_CI_low, xend = Forest_CI_low,
                   y = as.numeric(Final_name_for_figure) - .12,
                   yend = as.numeric(Final_name_for_figure) + .12),
      color = "#686868", linewidth = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_segment(
      data = cid,
      ggplot2::aes(x = Forest_CI_high, xend = Forest_CI_high,
                   y = as.numeric(Final_name_for_figure) - .12,
                   yend = as.numeric(Final_name_for_figure) + .12),
      color = "#686868", linewidth = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_point(
      data = ptd,
      ggplot2::aes(x = Forest_log2FC_Top_vs_Bottom,
                   y = Final_name_for_figure, colour = Depth_enrichment),
      shape = 16, size = 3.4, inherit.aes = FALSE) +
    ggplot2::scale_colour_manual(
      values = FOREST_POINT_COLORS,
      breaks = c("Higher at Top", "Higher at Bottom"),
      name = "Location-related comparison:",
      labels = c("Higher at Top (4.5 m)", "Higher at Bottom (0.5 m)"),
      drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 3.4))) +
    ggplot2::scale_y_discrete(
      limits = rev(selected_names), labels = forest_y_labels, drop = FALSE,
      expand = ggplot2::expansion(add = 0.55)) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(.055, .08))) +
    ggplot2::labs(
      x = expression(log[2] * " mean relative abundance ratio (Top / Bottom)"),
      y = NULL, tag = tag) +
    ggplot2::theme_classic(base_size = 12, base_family = FONT_FAMILY) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT_FAMILY),
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_blank(),
      plot.tag = ggplot2::element_text(size = 24, face = "bold",
                                      family = FONT_FAMILY),
      plot.tag.position = c(-0.015, 1.02),
      panel.border = ggplot2::element_rect(
        color = "black", fill = NA, linewidth = 0.8),
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 16, color = "black",
                                         family = FONT_FAMILY),
      axis.text.y = ggtext::element_markdown(size = 15, color = "black",
                                            family = FONT_FAMILY),
      axis.title.x = ggplot2::element_text(size = 18, color = "black",
                                          family = FONT_FAMILY),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 17, face = "bold",
                                           family = FONT_FAMILY),
      legend.text = ggplot2::element_text(size = 15, family = FONT_FAMILY),
      plot.margin = ggplot2::margin(t = 24, r = 8, b = 8, l = 18))
}

p_forest_an <- make_forest("Anaerobic", "(A)")
p_forest_ae <- make_forest("Aerobic", "(B)")
p_forest <- (p_forest_an | patchwork::plot_spacer() | p_forest_ae) +
  patchwork::plot_layout(guides = "collect", widths = c(1, 0.10, 1))
p_forest <- p_forest & ggplot2::theme(legend.position = "right")
save_plot(p_forest, "Figure_1_Overall_genus_forest_AN_AE",
          width = 18, height = max(7.0, 2.6 + length(selected_names) * .37))

AGGREGATE_CODES <- c(
  "Flocs" = "F", "Small granules" = "SG",
  "Medium granules" = "MG", "Large granules" = "LG")
agg_cols <- c(F = "#4B8CFF", SG = "#00A835",
              MG = "#E53E3E", LG = "#FF8C00")
depth_shapes <- c(Top = 16, Bottom = 17)   # Exactly the supplied code
point_size <- 5.2

lookup_stat <- function(phase, version) {
  tt <- S4[S4$Phase == phase & S4$Version == version &
             S4$Unit == "Overall_6_parents", , drop = FALSE]
  if (nrow(tt) != 1L) stop("Missing independent-parent community result.")
  tt
}

stat_label <- function(phase, version) {
  x <- lookup_stat(phase, version)
  paste0("PERMANOVA R² = ", sprintf("%.3f", x$PERMANOVA_Bray_R2),
         ", p = ", sprintf("%.2f", x$PERMANOVA_exact_p),
         "\nPERMDISP p = ",
         sprintf("%.2f", x$PERMDISP_exact_label_p_exploratory))
}

pcoa_theme_original <- function() {
  ggplot2::theme_minimal(base_size = 12, base_family = FONT_FAMILY) +
    ggplot2::theme(
      text = ggplot2::element_text(family = FONT_FAMILY),
      plot.title = ggplot2::element_blank(),
      plot.tag = ggplot2::element_text(size = 24, face = "bold",
                                      family = FONT_FAMILY),
      plot.tag.position = c(-0.02, 0.96),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5, size = 12, face = "bold", family = FONT_FAMILY,
        color = "black", margin = ggplot2::margin(b = 8)),
      legend.position = "none",
      panel.border = ggplot2::element_rect(
        colour = "black", fill = NA, linewidth = 0.8),
      plot.margin = ggplot2::margin(t = 20, r = 10, b = 10, l = 25),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(
        size = 16, colour = "black", face = "bold", family = FONT_FAMILY),
      axis.ticks = ggplot2::element_line(colour = "black"),
      axis.title = ggplot2::element_text(
        size = 18, face = "bold", family = FONT_FAMILY))
}

add_pcoa_stats <- function(p, phase, version) {
  p + ggplot2::labs(subtitle = stat_label(phase, version))
}

plot_pcoa_triplicates <- function(phase, version) {
  d <- PCOA_individual[PCOA_individual$Phase == phase &
                         PCOA_individual$Version == version, , drop = FALSE]
  if (nrow(d) != 24L) stop("Expecting 24 fraction samples per phase.")
  d$Aggregate <- factor(AGGREGATE_CODES[d$Aggregate],
                        levels = c("F", "SG", "MG", "LG"))
  d$Depth <- factor(d$Depth, levels = c("Top", "Bottom"))
  varexp <- c(d$PCoA1_explained_pct[1], d$PCoA2_explained_pct[1])

  p <- ggplot2::ggplot(
    d, ggplot2::aes(x = PCoA1, y = PCoA2, colour = Aggregate)) +
    ggplot2::geom_point(
      ggplot2::aes(shape = Depth),
      size = point_size, alpha = 0.85, stroke = 0.4) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = interaction(Aggregate, Depth),
                   linetype = Depth),
      type = "norm", level = 0.95, alpha = 0.4, linewidth = 0.6) +
    ggplot2::scale_colour_manual(
      values = agg_cols,
      name = "Aggregate size:",
      labels = c(F = "Flocs", SG = "Small granules",
                 MG = "Medium granules", LG = "Large granules")) +
    ggplot2::scale_shape_manual(
      values = depth_shapes, name = "Sampling locations:",
      labels = LOCATION_LABELS) +
    ggplot2::scale_linetype_manual(
      values = c(Top = "solid", Bottom = "dashed"),
      name = "Sampling locations:", labels = LOCATION_LABELS) +
    ggplot2::labs(
      x = sprintf("PCo1 (%.1f%%)", varexp[1]),
      y = sprintf("PCo2 (%.1f%%)", varexp[2]),
      tag = if (phase == "Anaerobic") "(A)" else "(B)") +
    pcoa_theme_original()
  add_pcoa_stats(p, phase, version)
}

plot_pcoa_parents <- function(phase, version) {
  d <- PCOA_parent[PCOA_parent$Phase == phase &
                    PCOA_parent$Version == version, , drop = FALSE]
  if (nrow(d) != 6L) stop("Expecting 6 independent parents per phase.")
  d$Depth <- factor(d$Depth, levels = c("Top", "Bottom"))
  varexp <- c(d$PCoA1_explained_pct[1], d$PCoA2_explained_pct[1])

  p <- ggplot2::ggplot(d, ggplot2::aes(x = PCoA1, y = PCoA2,
                                      colour = Depth)) +
    ggplot2::geom_point(
      ggplot2::aes(shape = Depth),
      size = point_size, alpha = 0.85, stroke = 0.4) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = Depth, linetype = Depth),
      type = "norm", level = 0.95, alpha = 0.4, linewidth = 0.6) +
    ggplot2::scale_colour_manual(
      values = c(Top = FOREST_BLUE, Bottom = FOREST_RED),
      name = "Sampling locations:", labels = LOCATION_LABELS) +
    ggplot2::scale_shape_manual(
      values = depth_shapes, name = "Sampling locations:",
      labels = LOCATION_LABELS) +
    ggplot2::scale_linetype_manual(
      values = c(Top = "solid", Bottom = "dashed"),
      name = "Sampling locations:", labels = LOCATION_LABELS) +
    ggplot2::labs(
      x = sprintf("PCo1 (%.1f%%)", varexp[1]),
      y = sprintf("PCo2 (%.1f%%)", varexp[2]),
      tag = if (phase == "Anaerobic") "(A)" else "(B)") +
    pcoa_theme_original()
  add_pcoa_stats(p, phase, version)
}

extract_one_legend <- function(p) {
  legend_source <- p +
    ggplot2::guides(linetype = "none") +
    ggplot2::theme(
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold", size = 17,
                                           family = FONT_FAMILY),
      legend.text = ggplot2::element_text(size = 15,
                                          family = FONT_FAMILY))
  key <- cowplot::get_legend(legend_source)
  if (is.null(key)) stop("Cannot extract PCoA legend from first panel.")
  key
}

assemble_with_one_legend <- function(left, right) {
  legend_grob <- extract_one_legend(left)
  left <- left + ggplot2::theme(legend.position = "none")
  right <- right + ggplot2::theme(legend.position = "none")
  (left | patchwork::plot_spacer() | right | patchwork::plot_spacer() |
     patchwork::wrap_elements(full = legend_grob)) +
    patchwork::plot_layout(widths = c(1, 0.06, 1, 0.015, 0.54))
}

for (ver in versions) {
  suffix <- if (ver == "Unfiltered") "unfiltered" else "0p1_filtered"
  p1 <- plot_pcoa_triplicates("Anaerobic", ver)
  p2 <- plot_pcoa_triplicates("Aerobic", ver)
  combined_individual <- assemble_with_one_legend(p1, p2)
  save_plot(combined_individual,
            paste0("Figure_2_PCoA_individual_", suffix),
            width = 14.0, height = 5.5)

  q1 <- plot_pcoa_parents("Anaerobic", ver)
  q2 <- plot_pcoa_parents("Aerobic", ver)
  combined_parent <- assemble_with_one_legend(q1, q2)
  save_plot(combined_parent,
            paste0("Figure_3_PCoA_parent_level_", suffix),
            width = 13.0, height = 5.1)
}
})

# MAG genus mapped-read abundance heatmaps (ampvis2)
local({
required_packages <- c("readxl", "dplyr", "ampvis2", "ggplot2", "ggh4x", "ggtext")
not_installed <- required_packages[!vapply(required_packages,
                                           requireNamespace, logical(1),
                                           quietly = TRUE)]
if (length(not_installed)) {
  stop("Install missing packages before running: ",
       paste(not_installed, collapse = ", "),
       "\nFor ampvis2, see its official installation instructions if not on CRAN.")
}

input_dir <- DATA_DIR
output_dir <- file.path(RESULTS_DIR, "MAG_Heatmaps")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

counts_file <- file.path(input_dir, "metag_otutable_GTDB_filtered_bacteria.xlsx")
tax_file    <- file.path(input_dir, "metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx")
meta_file   <- file.path(input_dir, "metag_metadata_GTDB1.xlsx")
for (f in c(counts_file, tax_file, meta_file)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

relative_abundance_low  <- "#FEFAFA"
relative_abundance_high <- "#c1121f"
function_cols <- c(
  AOB = "#FFD700", NOB = "#fb8c00", PAO = "#A0522D",
  GAO = "#43a047", Other = "#9E9E9E"
)
function_levels <- names(function_cols)
aggregate_levels <- c("Flocs", "Small granules", "Medium granules", "Large granules")

selected_curated <- c(
  "Nitrosomonas", "Nitrospira",
  "Ca. Phosphoribacter", "Ca. Accumulibacter", "Tetrasphaera",
  "Ca. Lutibacillus", "Phycicoccus", "Azonexus",
  "Ca. Competibacter", "Ca. Contendobacter", "Ca. Defluviicoccus",
  "Micropruina", "Propionivibrio", "Propionicimonas"
)

otutable <- as.data.frame(readxl::read_excel(counts_file, .name_repair = "minimal"),
                         check.names = FALSE)
taxonomy <- as.data.frame(readxl::read_excel(tax_file, .name_repair = "minimal"),
                         check.names = FALSE)
metadata <- as.data.frame(readxl::read_excel(meta_file, .name_repair = "minimal"),
                         check.names = FALSE)

stopifnot("OTU" %in% names(otutable),
          all(c("OTU", "Genus", "Genus_old") %in% names(taxonomy)),
          all(c("Sample_name", "Phase", "Layer", "Aggregate") %in% names(metadata)))

otu_ids <- trimws(as.character(otutable$OTU))
sample_ids <- setdiff(names(otutable), "OTU")
if (anyDuplicated(otu_ids) || anyNA(otu_ids) || anyDuplicated(sample_ids))
  stop("Duplicated or missing OTU / sample identifiers.")
if (anyDuplicated(as.character(taxonomy$OTU)))
  stop("Duplicated OTUs in taxonomy.")
if (!setequal(sample_ids, as.character(metadata$Sample_name)))
  stop("Count matrix sample columns do not match Sample_name in metadata.")

taxonomy <- taxonomy[match(otu_ids, as.character(taxonomy$OTU)), , drop = FALSE]
metadata <- metadata[match(sample_ids, as.character(metadata$Sample_name)), , drop = FALSE]
if (anyNA(taxonomy$OTU) || anyNA(metadata$Sample_name))
  stop("A required MAG or sample is missing after alignment.")

otutable$OTU <- otu_ids
taxonomy$OTU <- otu_ids
raw_counts <- as.matrix(otutable[, sample_ids, drop = FALSE])
suppressWarnings(storage.mode(raw_counts) <- "numeric")
if (anyNA(raw_counts) || any(!is.finite(raw_counts)) ||
    any(raw_counts < 0) || any(raw_counts != round(raw_counts)))
  stop("The OTU table must contain nonnegative integer mapped-read counts.")
rownames(raw_counts) <- otu_ids
if (any(colSums(raw_counts) <= 0)) stop("One sample has zero mapped reads.")

old <- trimws(as.character(taxonomy$Genus_old))
curated <- trimws(as.character(taxonomy$Genus))
valid_rank <- !is.na(old) & grepl("^g__[^[:space:]]+", old) &
  !(tolower(old) %in% c("g__na", "g__n/a", "g__unknown", "g__unclassified"))
valid_curated <- !is.na(curated) & nzchar(curated) &
  !(tolower(curated) %in% c("na", "n/a", "unknown", "unclassified")) &
  !(curated %in% otu_ids)
assigned <- valid_rank & valid_curated
if (!any(assigned)) stop("No genuine GTDB genus classifications found.")

rank_by_curated <- split(old[assigned], curated[assigned])
ambiguous_names <- names(rank_by_curated)[vapply(
  rank_by_curated, function(x) length(unique(x)) > 1L, logical(1))]

COMBINE_CURATED <- "Ca. Competibacter"
need_suffix <- assigned & curated %in% setdiff(ambiguous_names, COMBINE_CURATED)
genus_key <- curated
genus_key[need_suffix] <- paste0(
  curated[need_suffix],
  " [GTDB:", sub("^g__", "", old[need_suffix]), "]")
genus_key[!assigned] <- paste0("Unclassified_MAG_", otu_ids[!assigned])
if (anyNA(genus_key) || any(!nzchar(genus_key)))
  stop("Invalid display genus generated.")
taxonomy$Genus <- genus_key

assigned_map <- unique(data.frame(
  Genus = genus_key[assigned],
  Final_curated_name = curated[assigned],
  Original_GTDB_genus = old[assigned],
  stringsAsFactors = FALSE))
if (anyDuplicated(assigned_map$Original_GTDB_genus)) {
  stop("One original GTDB genus maps to multiple curated labels.")
}
merged_names <- unique(assigned_map$Genus[duplicated(assigned_map$Genus)])
if (length(setdiff(merged_names, COMBINE_CURATED))) {
  stop("Unexpected genus merging: ",
       paste(setdiff(merged_names, COMBINE_CURATED), collapse = ", "))
}
cat("Competibacter merge:",
    paste(unique(assigned_map$Original_GTDB_genus[
      assigned_map$Genus == COMBINE_CURATED]), collapse = ", "),
    "->", COMBINE_CURATED, "\n")

metadata$Layer <- trimws(as.character(metadata$Layer))
metadata$Phase <- trimws(as.character(metadata$Phase))
if (!all(metadata$Layer %in% c("Top", "Bottom")) ||
    !all(metadata$Phase %in% c("Anaerobic", "Aerobic")))
  stop("Unexpected Layer or Phase in metadata.")

metadata$aggregate <- dplyr::recode(
  trimws(as.character(metadata$Aggregate)),
  "1_Floc" = "Flocs", "2_Small" = "Small granules",
  "3_Medium" = "Medium granules", "4_Large" = "Large granules",
  .default = NA_character_)
if (anyNA(metadata$aggregate)) stop("Unexpected Aggregate levels in metadata.")
metadata$Layer <- factor(metadata$Layer, levels = c("Top", "Bottom"))
metadata$condition <- factor(metadata$Phase,
                             levels = c("Anaerobic", "Aerobic"))
metadata$aggregate <- factor(metadata$aggregate, levels = aggregate_levels)

metag_data <- ampvis2::amp_load(
  otutable = otutable,
  taxonomy = taxonomy,
  metadata = metadata
)
metag_data$metadata$Layer <- factor(
  as.character(metag_data$metadata$Layer), levels = c("Top", "Bottom"))
metag_data$metadata$condition <- factor(
  as.character(metag_data$metadata$condition),
  levels = c("Anaerobic", "Aerobic"))
metag_data$metadata$aggregate <- factor(
  as.character(metag_data$metadata$aggregate), levels = aggregate_levels)

genus_counts <- rowsum(raw_counts[assigned, , drop = FALSE],
                       group = genus_key[assigned], reorder = TRUE)
all_mag_totals <- colSums(raw_counts)
genus_pct <- sweep(genus_counts, 2L, all_mag_totals, "/") * 100
names_for_curated <- split(assigned_map$Genus, assigned_map$Final_curated_name)

select_functional_names <- function() {
  selections <- unlist(lapply(selected_curated, function(nm) {
    if (!nm %in% names(names_for_curated)) {
      warning("Selected genus not found: ", nm)
      return(character())
    }
    sort(unique(names_for_curated[[nm]]))
  }), use.names = FALSE)
  unique(selections)
}

get_function <- function(genera) {
  key <- assigned_map$Final_curated_name[
    match(genera, assigned_map$Genus)]
  out <- ifelse(key == "Nitrosomonas", "AOB",
         ifelse(key %in% c("Nitrospira", "Nitrotoga"), "NOB",
         ifelse(key %in% c("Ca. Phosphoribacter", "Ca. Accumulibacter",
                             "Tetrasphaera", "Ca. Lutibacillus",
                             "Phycicoccus", "Azonexus"), "PAO",
         ifelse(key %in% c("Ca. Competibacter", "Ca. Contendobacter",
                             "Ca. Defluviicoccus", "Micropruina",
                             "Propionivibrio", "Propionicimonas"), "GAO",
                "Other"))))
  out[is.na(out)] <- "Other"
  unname(out)
}

rank_top20 <- function(phase) {
  ss <- as.character(metadata$Sample_name[metadata$Phase == phase])
  scores <- rowMeans(genus_pct[, ss, drop = FALSE])
  head(names(sort(scores, decreasing = TRUE)), 20L)
}

rank_exports <- lapply(c("Anaerobic", "Aerobic"), function(phase) {
  ss <- as.character(metadata$Sample_name[metadata$Phase == phase])
  vals <- rowMeans(genus_pct[, ss, drop = FALSE])
  out <- data.frame(Phase = phase, Genus = names(vals),
                    Mean_relative_abundance_pct = unname(vals),
                    Function = get_function(names(vals)),
                    stringsAsFactors = FALSE)
  out <- out[order(-out$Mean_relative_abundance_pct, out$Genus), , drop = FALSE]
  out$Rank <- seq_len(nrow(out))
  out[, c("Phase", "Rank", "Genus", "Function", "Mean_relative_abundance_pct")]
})

escape_html <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

format_genus_black <- function(nm) {
  if (grepl("^Ca\\. ", nm)) {
    paste0("<i>Ca.</i> ", escape_html(sub("^Ca\\. ", "", nm)))
  } else {
    core <- sub(" \\[GTDB:.*$", "", nm)
    suffix <- substring(nm, nchar(core) + 1L)
    paste0("<i>", escape_html(core), "</i>", escape_html(suffix))
  }
}

inline_genus_labels <- function(breaks, lookup, dot_size_pt = 19) {
  vapply(as.character(breaks), function(raw) {
    trailing_dash <- grepl("[[:space:]]+-$", raw)
    genus <- trimws(sub("[[:space:]]+-$", "", raw))
    function_name <- lookup[[genus]]
    if (is.null(function_name) || is.na(function_name)) function_name <- "Other"
    dot <- paste0(
      "<sub><span style='color:", function_cols[[function_name]],
      ";font-size:", sprintf("%.1fpt", dot_size_pt),
      "'>&#9679;</span></sub>"
    )
    paste0("<span style='color:#000000'>", format_genus_black(genus),
           "</span>&nbsp;", dot, if (trailing_dash) " -" else "")
  }, character(1))
}

make_amp_heatmap <- function(phase, genus_names, kind) {
  if (!length(genus_names)) stop("No genera selected for ", kind, " ", phase)
  group_lookup <- setNames(get_function(genus_names), genus_names)
  phase_data <- ampvis2::amp_filter_samples(
    metag_data, condition == phase)

  legend_levels <- if (identical(kind, "functional")) {
    setdiff(function_levels, "Other")
  } else {
    function_levels
  }

  legend_data <- data.frame(
    x = rep(1, length(legend_levels)),
    Genus = rep(genus_names[[1]], length(legend_levels)),
    Function = factor(legend_levels, levels = legend_levels),
    stringsAsFactors = FALSE)

  p <- ampvis2::amp_heatmap(
    phase_data,
    group_by = "Layer",
    facet_by = "aggregate",
    tax_aggregate = "Genus",
    tax_show = genus_names,
    tax_empty = "remove",
    normalise = TRUE,
    round = 2,
    plot_values = TRUE,
    plot_values_size = 3,
    showRemainingTaxa = FALSE,
    min_abundance = 0.1,
    plot_legend = TRUE
  ) +
    ggplot2::scale_fill_gradient(
      low = relative_abundance_low,
      high = relative_abundance_high,
      name = "Relative Abundance (%)"
    ) +
    ggh4x::facet_nested(
      . ~ aggregate,
      scales = "free_x",
      space = "free_x",
      nest_line = ggplot2::element_line(linetype = 1)
    ) +
    ggplot2::coord_cartesian(
      clip = "off", expand = FALSE, ylim = c(0.5, NA)
    ) +
    ggplot2::theme(
      legend.position = "right",
      legend.box = "vertical",
      legend.box.just = "left",
      legend.title = ggplot2::element_text(face = "bold", size = 10),
      legend.text = ggplot2::element_text(size = 9.5),
      axis.text.x = ggplot2::element_text(
        angle = 90, vjust = 0.5, hjust = 1, size = 9),
      axis.text.y = ggtext::element_markdown(size = 9, color = "black"),
      strip.text = ggplot2::element_text(size = 9, face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey92"),
      plot.margin = ggplot2::margin(5, 5, 5, 5)
    ) +
    ggplot2::geom_point(
      data = legend_data,
      ggplot2::aes(x = x, y = Genus, colour = Function),
      inherit.aes = FALSE, alpha = 0, size = 5, show.legend = TRUE
    ) +
    ggplot2::scale_color_manual(
      values = function_cols[legend_levels],
      breaks = legend_levels,
      limits = legend_levels,
      drop = FALSE,
      name = "Functional associations:"
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_colorbar(order = 1),
      colour = ggplot2::guide_legend(
        order = 2, override.aes = list(alpha = 1, shape = 16, size = 5)
      )
    ) +
    ggplot2::scale_y_discrete(
      labels = function(br) inline_genus_labels(br, group_lookup, dot_size_pt = 19)
    )

  return(p)
}

save_heatmap <- function(p, basename, height_in) {
  ggplot2::ggsave(file.path(output_dir, paste0(basename, ".png")),
                  plot = p, width = 9.0, height = height_in,
                  dpi = 300, bg = "white", limitsize = FALSE)
  ggplot2::ggsave(file.path(output_dir, paste0(basename, ".pdf")),
                  plot = p, width = 9.0, height = height_in,
                  device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE)
}

functional_names <- select_functional_names()
if (length(functional_names) < 10L)
  warning("Fewer than 10 of the selected functional genera were found.")

for (phase in c("Anaerobic", "Aerobic")) {
  ph <- tolower(phase)
  top20 <- rank_top20(phase)
  cat("\n", phase, " top 20:\n", paste(top20, collapse = ", "), "\n")

  p_fun <- make_amp_heatmap(phase, functional_names, "functional")
  save_heatmap(p_fun, paste0("heatmap_", ph, "_functional_genera"),
               height_in = 5.5)

  p_top <- make_amp_heatmap(phase, top20, "top20")
  save_heatmap(p_top, paste0("heatmap_", ph, "_top20_genera"),
               height_in = 7.1)
}

cat("\nFinished. Four heatmaps (PNG and PDF) saved to:\n", output_dir, "\n")
cat("The numerical heatmap labels come directly from ampvis2.\n")
cat("All functional dots are INLINE with genus names; no enrichment legend.\n")
cat("Legend order: Relative Abundance above Functional associations.\n")
})

# MAG-only DESeq2 annotated supplementary table and MAG differential-abundance figures
local({
if (!requireNamespace("writexl", quietly=TRUE)) stop("Install writexl before running this script")
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
DATA <- DATA_DIR
ROOT <- file.path(RESULTS_DIR,"AGS_FIN5")
OUT <- file.path(RESULTS_DIR,"MAG_DESeq2")
MAG_TOP_DIR <- file.path(OUT,"Top20")
MAG_FUNCTIONAL_DIR <- file.path(OUT,"Functional")
SUPP_DIR <- file.path(OUT,"Supplementary_Tables")
for(folder in c(MAG_TOP_DIR,MAG_FUNCTIONAL_DIR,SUPP_DIR))dir.create(folder,recursive=TRUE,showWarnings=FALSE)
FDR_CUT <- 0.05
TOP_N_GENERA <- 20L
STRATA <- c("AN_F","AN_S","AN_M","AN_L","AE_F","AE_S","AE_M","AE_L")
FRACTIONS <- c(F="Flocs",S="Small granules",M="Medium granules",L="Large granules")
PAO <- c("Phosphoribacter","Accumulibacter","Tetrasphaera","Lutibacillus","Phycicoccus","Azonexus")
GAO <- c("Competibacter","Contendobacter","Defluviicoccus","Micropruina","Propionivibrio","Propionicimonas")
NIT <- c("Nitrosomonas","Nitrospira")
TARGET_GENUS <- unique(c(PAO,GAO,NIT,"Cellvibrio"))
clean_genus <- function(x) {
  x <- trimws(as.character(x)); x <- sub("^g__","",x,ignore.case=TRUE)
  x <- sub("^(Ca\\.|Candidatus)[[:space:]]+","",x,ignore.case=TRUE)
  x <- sub("(_A|[[:space:]]+A)$","",x,ignore.case=TRUE)
  x[is.na(x)|!nzchar(x)|tolower(x)%in%c("na","unclassified")] <- "Unclassified"
  x
}
mag_key <- function(stratum,mag)paste(stratum,mag,sep="\037")
check_unique <- function(keys,what)if(anyNA(keys)||anyDuplicated(keys))stop("Duplicate/missing ",what)
CAT_FILE <- file.path(DATA,"complete_genecatalogue.tsv")
# Cache the catalogue-derived MAG voting map; unchanged annotations reproduce
# the original assignments without rereading and regrouping every gene.
map_state <- file.path(OUT,"mag_genus_map.inputs.rds")
cat_details <- file.info(CAT_FILE)
map_signature <- list(version="github-mag-map-v2",
  path=normalizePath(CAT_FILE,winslash="/",mustWork=TRUE),
  size=as.numeric(cat_details$size), modified=as.numeric(cat_details$mtime))
map_saved <- if (file.exists(map_state)) tryCatch(readRDS(map_state),error=function(e)NULL) else NULL
if (!TABLE_FORCE_REBUILD && is.list(map_saved) &&
    identical(map_saved$signature,map_signature) &&
    data.table::is.data.table(map_saved$map)) {
  mag_tax <- map_saved$map
} else {
  cat_all <- data.table::fread(CAT_FILE,sep="\t",select=c("dbAcession","GTDB-Genus"),showProgress=FALSE)
  cat_all[,Gene:=trimws(as.character(dbAcession))]
  cat_all[,MAG:=ifelse(grepl(":",Gene,fixed=TRUE),sub("^.*:","",Gene),NA_character_)]
  cat_all[,Genus:=clean_genus(`GTDB-Genus`)]
  mag_candidates <- unique(cat_all[!is.na(MAG)&nzchar(MAG)&Genus!="Unclassified",.(MAG,Gene,Genus)])
  mag_votes <- mag_candidates[,.(N_genes=.N),by=.(MAG,Genus)]
  setorder(mag_votes,MAG,-N_genes,Genus)
  mag_tax <- mag_votes[,head(.SD,1L),by=MAG][,.(MAG,Genus)]
  saveRDS(list(signature=map_signature,map=mag_tax),map_state)
  rm(cat_all,mag_candidates,mag_votes)
}
check_unique(mag_tax$MAG,"MAG classification")
read_D <- function(st) {
  f <- file.path(ROOT,st,"D","res.csv")
  if(!file.exists(f))stop("Missing MAG DESeq2 results: ",f)
  x <- fread(f,showProgress=FALSE)
  x[,`:=`(Fraction=st,Phase=if(substr(st,1L,2L)=="AN")"Anaerobic" else "Aerobic",
    Aggregate=unname(FRACTIONS[substr(st,4L,4L)]),Assay="D")]
  x
}
d_all <- rbindlist(lapply(STRATA,read_D),use.names=TRUE,fill=TRUE)
d_all[,Genus:=clean_genus(mag_tax$Genus[match(Feature,mag_tax$MAG)])]
d_all[is.na(Genus),Genus:="Unclassified"]

tax_file <- file.path(DATA,"metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx")
tax <- as.data.table(readxl::read_excel(tax_file,.name_repair="minimal"))
stopifnot("OTU" %in% names(tax),!anyDuplicated(as.character(tax$OTU)))
idx <- match(d_all$Feature,as.character(tax$OTU))
lookup <- c(MAG_kingdom="Kingdom", MAG_phylum="Phylum", MAG_class="Class",
  MAG_order="Order", MAG_family="Family", MAG_GTDB_genus="Genus_old",
  MAG_species="Species", MAG_curated_genus="Genus", MAG_MIMAG_quality="MIMAG")
res <- copy(d_all)
for (nm in names(lookup)) {
  origin <- unname(lookup[nm]); res[,(nm):=if(origin %in% names(tax))as.character(tax[[origin]][idx]) else NA_character_]
}
res[,MAG_genus_for_figures:=Genus]
selected <- c("Phase","Aggregate","Feature","Carrier_MAG","MAG_genus_for_figures","MAG_GTDB_genus",
 "MAG_curated_genus","MAG_kingdom","MAG_phylum","MAG_class","MAG_order","MAG_family",
 "MAG_species","MAG_MIMAG_quality","Genus","baseMean","log2FoldChange","lfcSE","stat",
 "pvalue","padj","Significant","Direction","Raw_T","Raw_B","N_T_passing_threshold",
 "N_B_passing_threshold","N_all_passing_threshold","Filter_count_threshold","Dispersion")
res <- as.data.frame(res[,..selected],check.names=FALSE)
names(res)[names(res)=="Feature"] <- "Feature identifier (MAG ID)"
names(res)[names(res)=="Genus"] <- "MAG genus (existing analysis assignment)"
names(res)[names(res)=="MAG_MIMAG_quality"] <- "MAG quality class (MIMAG taxonomy file)"
names(res)[names(res)=="log2FoldChange"] <- "Estimated log2 fold change (Top vs Bottom)"
names(res)[names(res)=="padj"] <- "Benjamini-Hochberg adjusted P value"
max_rows <- 1048575L
ranges <- split(seq_len(nrow(res)),ceiling(seq_len(nrow(res))/max_rows))
if(!length(ranges))ranges <- list(integer(0))
sheets <- setNames(lapply(ranges,function(k)res[k,,drop=FALSE]), if(length(ranges)==1L)"Results" else paste0("Results_",seq_along(ranges)))
sheets[["Table_information"]] <- data.frame(Item=c("Analysis","Unit","Design","Multiple testing","Taxonomy"),
 Description=c("MAG-only DESeq2","Individual MAG per phase and fraction","3 Top versus 3 Bottom parent buckets; MAG reads >=1 in >=2 samples of each location","BH FDR within each of eight models","GTDB ranks and MIMAG quality matched by MAG ID"))
table_xlsx <- file.path(SUPP_DIR,"Supp_S2_MAG_DNA_only.xlsx")
table_csv <- sub("\\.xlsx$",".csv",table_xlsx)
table_csv_info <- sub("\\.csv$","_Table_information.csv",table_csv)
table_dest <- if (TABLE_EXPORT_FORMAT=="xlsx") table_xlsx else table_csv
result_files <- file.path(ROOT,STRATA,"D","res.csv")
source_files <- c(CAT_FILE,tax_file,result_files)
info <- file.info(source_files)
table_signature <- list(version="github-mag-supplement-v2",
  source=normalizePath(source_files,winslash="/",mustWork=TRUE),
  size=as.numeric(info$size),modified=as.numeric(info$mtime),
  export_format=TABLE_EXPORT_FORMAT)
state_file <- paste0(table_dest,".inputs.rds")
old_state <- if (file.exists(state_file)) tryCatch(readRDS(state_file),error=function(e)NULL) else NULL
missing_related <- TABLE_EXPORT_FORMAT=="csv" && !file.exists(table_csv_info)
if (!TABLE_FORCE_REBUILD && file.exists(table_dest) &&
    !missing_related && identical(old_state,table_signature)) {
  message("MAG supplement unchanged: skipping ",basename(table_dest))
} else if (TABLE_EXPORT_FORMAT=="csv") {
  data.table::fwrite(res,table_csv,na="",nThread=1L)
  data.table::fwrite(sheets[["Table_information"]],table_csv_info,na="",nThread=1L)
  saveRDS(table_signature,state_file)
} else {
  tmp <- tempfile("mag_table_",tmpdir=SUPP_DIR,fileext=".xlsx")
  writexl::write_xlsx(sheets,tmp)
  if (file.exists(table_xlsx)) unlink(table_xlsx)
  if (!file.rename(tmp,table_xlsx)) stop("Could not finalize MAG workbook")
  saveRDS(table_signature,state_file)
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

MAG_FILL <- "#E6A0AB"
MAG_DOT <- "#A52F4F"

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

mag_sig <- d_all[is.finite(log2FoldChange)&is.finite(padj)&padj<FDR_CUT]
mag_sig <- mag_sig[Genus!="Unclassified"]
mag_sig[,Genus:=clean_genus(Genus)]
mag_sig[,Aggregate:=factor(Aggregate,levels=unname(FRACTIONS))]
check_unique(mag_key(mag_sig$Fraction,mag_sig$Feature),"Significant MAGs")

plot_mag <- function(data,order,name,title,folder,keep_empty=TRUE) {
  v <- data.table::copy(data)
  v <- v[is.finite(log2FoldChange)&!is.na(Aggregate)]
  if(!nrow(v)) return(invisible(FALSE))
  used <- unique(order)
  if(!length(used)) return(invisible(FALSE))
  v <- v[Genus %chin% used]
  if(!nrow(v)) return(invisible(FALSE))
  if(!keep_empty) used <- used[used %chin% unique(v$Genus)]
  if(!length(used)) return(invisible(FALSE))
  check_unique(mag_key(v$Fraction,v$Feature),paste0("MAG figure ",name))
  v[,FC:=log2FoldChange]
  v[,GenusGroup:=factor(Genus,levels=used)]
  v[,BoxX:=match(Genus,used)]
  pp <- panels_of(v)
  v[,Panel:=factor(pp$labels[as.character(Aggregate)],levels=unique(unname(pp$labels)))]
  v[,PlotN:=.N,by=.(Panel,GenusGroup)]
  boxes <- v[PlotN>=2L]
  alts <- data.frame(idx=seq_along(used))
  alts <- alts[alts$idx%%2L==0L,,drop=FALSE]
  yax <- panel_axis_data(v)
  p <- ggplot(v,aes(x=BoxX,y=FC)) +
    geom_rect(data=alts,aes(xmin=idx-.5,xmax=idx+.5,ymin=-Inf,ymax=Inf),
      inherit.aes=FALSE,fill="#F1F3F5",colour=NA) +
    geom_hline(data=yax$grid,aes(yintercept=yintercept),
      inherit.aes=FALSE,colour="#DEE0E3",linewidth=.24) +
    geom_hline(yintercept=0,linetype="dashed",colour="#6B7076",linewidth=.65) +
    geom_blank(data=yax$limits,aes(x=1,y=limit),inherit.aes=FALSE) +
    geom_boxplot(data=boxes,aes(group=interaction(Panel,GenusGroup)),
      fill=MAG_FILL,width=.55,position="identity",outlier.shape=NA,
      linewidth=.85,colour="#303B38") +
    geom_point(colour=MAG_DOT,
      position=position_jitter(width=.08,height=0,seed=42L),
      size=2.9,alpha=.89) +
    facet_wrap(~Panel,ncol=1,strip.position="top",drop=TRUE,
      scales="free_y") +
    scale_y_continuous(expand=expansion(mult=0)) +
    scale_x_continuous(breaks=seq_along(used),labels=genus_plotmath_labels(used),
      limits=c(.50,length(used)+.55),expand=expansion(mult=0)) +
    coord_cartesian(clip="on") +
    labs(x=NULL,y=if (all(as.character(v$Phase)=="Aerobic"))
      "MAG log2 fold change\n(Top versus Bottom)" else
      "MAG log2 fold change (Top versus Bottom)") +
    plot_theme() +
    theme(
      legend.position="none",
      axis.text.x=element_text(size=if(length(used)>12L) 17 else 19,
                               face="plain",angle=50,hjust=1,vjust=1,
                               margin=margin(t=12)),
      plot.margin=margin(t=10,r=18,b=40,l=24))
  nh <- length(pp$used)
  w <- max(12.0,min(23.0,7.0+length(used)*.82))
  h <- nh*2.8+if(length(used)>=15L) 5.0 else 4.0
  ggsave(file.path(folder,paste0(name,".pdf")),p,width=w,height=h,units="in",
    device="pdf",bg="white",limitsize=FALSE)
  ggsave(file.path(folder,paste0(name,".png")),p,width=w,height=h,units="in",
    dpi=350,bg="white",limitsize=FALSE)
  message("FIGURE: ",name)
  invisible(TRUE)
}

cat("Ranking MAG genera by raw relative mapped-read abundance...\n")
ct_raw <- as.data.frame(readxl::read_excel(file.path(DATA,"metag_otutable_GTDB_filtered_bacteria.xlsx"),.name_repair="minimal"),check.names=FALSE)
raw_counts <- as.matrix(ct_raw[-1L]);suppressWarnings(storage.mode(raw_counts)<-"numeric")
rownames(raw_counts) <- trimws(as.character(ct_raw[[1L]]))
raw_counts <- raw_counts[!tolower(rownames(raw_counts))%in%c("unmapped","unassigned"),,drop=FALSE]
md <- as.data.frame(readxl::read_excel(file.path(DATA,"metag_metadata_GTDB1.xlsx"),.name_repair="minimal"),check.names=FALSE)
md$Phase <- trimws(as.character(md$Phase));md$Sample_name <- trimws(as.character(md$Sample_name))
if(anyDuplicated(md$Sample_name)||!all(md$Sample_name%in%colnames(raw_counts)))stop("MAG sample metadata mismatch")
pairs <- data.table::data.table(Phase=md$Phase,DNA=md$Sample_name)
lib <- colSums(raw_counts)
if (any(!is.finite(lib) | lib <= 0))
  stop("One or more DNA samples have zero mapped MAG counts")

mag_genus <- mag_tax$Genus[match(rownames(raw_counts),mag_tax$MAG)]
mag_genus[is.na(mag_genus) | !nzchar(mag_genus)] <- "Unclassified"
rel_mag <- sweep(raw_counts,2L,lib,"/") * 100
rel_by_genus <- rowsum(rel_mag,group=mag_genus,reorder=FALSE)
if(any(abs(colSums(rel_by_genus)-100)>1e-6))
  stop("Relative MAG read percentages do not sum to 100% per sample")
annotated_read_pct <- if ("Unclassified" %in% rownames(rel_by_genus))
  100-as.numeric(rel_by_genus["Unclassified",]) else rep(100,ncol(rel_by_genus))
if (mean(annotated_read_pct) < 75) warning(
  "More than 25% of MAG-mapped reads lack a genus in the gene catalogue; ",
  "review genus ranking coverage before interpreting Top20 figures")
rm(raw_counts,rel_mag); gc(verbose=FALSE)

ranks <- rbindlist(lapply(c("Anaerobic","Aerobic"),function(ph) {
  sample_ids <- pairs[Phase == ph, DNA]
  rr <- data.table(Phase=ph,
    Genus=rownames(rel_by_genus),
    Mean_relative_MAG_mapped_read_percent=rowMeans(rel_by_genus[,sample_ids,drop=FALSE]))
  rr <- rr[Genus != "Unclassified"]
  setorder(rr,-Mean_relative_MAG_mapped_read_percent,Genus)
  rr[,Abundance_rank:=seq_len(.N)]
  rr[,N_MAGs_assigned_to_genus:=vapply(Genus,function(g)sum(mag_genus==g),integer(1))]
  rr[,N_significant_MAG_comparison_hits:=vapply(Genus,function(g)
    nrow(mag_sig[Phase==ph & Genus==g]),integer(1))]
  rr[]
}),use.names=TRUE)
eligible_ranks <- ranks[N_significant_MAG_comparison_hits > 0L]
eligible_ranks[,Eligible_abundance_rank:=seq_len(.N),by=Phase]

cat("Creating separate anaerobic and aerobic MAG-only figures...\n")
for (ph in c("Anaerobic","Aerobic")) {
  tag <- if(ph=="Anaerobic") "AN" else "AE"
  sig_phase <- mag_sig[Phase==ph]

  phase_eligible <- eligible_ranks[Phase==ph]
  top20 <- head(phase_eligible$Genus, TOP_N_GENERA)
  mag_dat <- sig_phase[Genus %chin% top20]
  if(nrow(mag_dat)) {
    plot_mag(mag_dat,top20,paste0(tag,"_MAG_Top20"),
      paste(ph,"Top 20 abundance-ranked genera with significant MAG DNA results"),
      folder=MAG_TOP_DIR,keep_empty=FALSE)
  } else {
    message("No genus with a BH-significant MAG in ",ph,
            "; Top20 figure omitted.")
  }

  fun_order <- head(phase_eligible[Genus %chin% TARGET_GENUS,Genus],TOP_N_GENERA)
  fun_dat <- sig_phase[Genus %chin% fun_order]
  if(nrow(fun_dat)) plot_mag(fun_dat,fun_order,paste0(tag,"_MAG_Functional"),
    paste(ph,"functional MAG genera ranked by relative mapped-read abundance"),
    folder=MAG_FUNCTIONAL_DIR,keep_empty=FALSE)

  for(fam in list(list(name="PAO_GAO",genera=c(PAO,GAO)),
                  list(name="Nitrifiers",genera=NIT))) {
    group_order <- phase_eligible[Genus %chin% fam$genera,Genus]
    d <- sig_phase[Genus %chin% group_order]
    if(nrow(d)) plot_mag(d,group_order,
      paste0(tag,"_MAG_Functional_",fam$name),
      paste(ph,fam$name,"MAG genera ranked by relative mapped-read abundance"),
      folder=MAG_FUNCTIONAL_DIR,keep_empty=FALSE)
  }
}
})

# Aggregate-size MAG DESeq2, restricted PERMANOVA and PCoA (Table S7; Fig. S4)
local({
###############################################################################
# AGS: individual MAG aggregate-size comparisons, parent-blocked
# Anaerobic: Top separately, Bottom separately (3 matched parents each)
# Aerobic: Top + Bottom, 6 matched parents; parent IDs include depth
# 3 common DESeq2 Wald fits (18 contrasts); 4 directional IUTs per MAG per scope
# 3 omnibus + 18 pairwise Bray-Curtis PERMANOVA tests, within-parent permutations
# No genus aggregation, no CLR, no inference of absolute biomass abundance.
###############################################################################

# Repository-integrated module: run by sourcing 03_metagenomics.R.
# The analysis runs inside one function; errors stop all downstream steps.
# Input/output paths and table format are inherited from the repository script.
run_aggregate_size_analysis <- function(data_dir, results_dir, table_export_format) {
# ---------------------------- 1. SETTINGS -----------------------------------
DATA_DIR <- data_dir
COUNT_FILE <- file.path(DATA_DIR, "metag_otutable_GTDB_filtered_bacteria.xlsx")
TAX_FILE   <- file.path(DATA_DIR, "metag_taxonomy_GTDB_Q1_bacteria_updated_OS_final.xlsx")
META_FILE  <- file.path(DATA_DIR, "metag_metadata_GTDB1.xlsx")
OUT_DIR    <- file.path(results_dir, "MAG_Aggregate_IUT_PERMANOVA")
AUTO_INSTALL <- FALSE  # Match repository convention: install dependencies separately.
ALPHA <- 0.05
SEED <- 20261130L
N_PERM <- 4999L
MIN_COUNT <- 1L
MIN_PRESENT <- 2L
# EITHER: >=1 read in >=2 samples in at least one fraction (default).
# BOTH: same threshold in at least two fractions, for sensitivity.
# EITHER retains single-fraction MAGs, a central biological question here.
# Choose before looking at results; use a separate OUT_DIR for sensitivity runs.
MAG_FILTER <- "EITHER"  # or "BOTH"
FIT_TYPE <- "parametric"
SAVE_FITS <- FALSE
FIGURE_DPI <- 450L
SAVE_INDIVIDUAL_PCOA <- TRUE
# Primary multiplicity correction; Holm is always also reported.
IUT_ADJUST <- "BH"  # or "holm" for family-wise error control
stopifnot(IUT_ADJUST %in% c("BH", "holm"))
# Pool curated Competibacter labels only in genus REPORTS, matching your heatmaps.
# Individual MAGs are always tested separately.
POOL_COMPETIBACTER_IN_REPORTS <- TRUE
FRACTIONS <- c("Flocs", "Small", "Medium", "Large")
stopifnot(MAG_FILTER %in% c("BOTH", "EITHER"), MIN_PRESENT >= 1L,
          MIN_PRESENT <= 3L, MIN_COUNT >= 1L, N_PERM >= 1L)

# ---------------------------- 2. PACKAGES -----------------------------------
cran <- c("readxl", if (table_export_format == "xlsx") "openxlsx")
for (p in cran) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (!AUTO_INSTALL) stop("Missing package: ", p)
    install.packages(p, repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace(p, quietly = TRUE)) stop("Cannot load package: ", p)
}
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  if (!AUTO_INSTALL) stop("Missing Bioconductor package DESeq2")
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("DESeq2", ask = FALSE, update = FALSE)
}
if (!requireNamespace("DESeq2", quietly = TRUE)) stop("Cannot load DESeq2")
suppressPackageStartupMessages(library(DESeq2))
set.seed(SEED)
for (f in c(COUNT_FILE, TAX_FILE, META_FILE))
  if (!file.exists(f)) stop("Missing input file: ", f)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(OUT_DIR, "analysis_log.txt")
writeLines(paste("Started", Sys.time()), log_file)
# Remove stale completion marker if this corrected script is run again.
if (file.exists(file.path(OUT_DIR, "ANALYSIS_COMPLETE.txt")))
  unlink(file.path(OUT_DIR, "ANALYSIS_COMPLETE.txt"))
log_msg <- function(...) {
  s <- paste0(..., collapse = "")
  message(s); cat(s, "\n", file = log_file, append = TRUE)
}
write_csv <- function(x, stem) {
  utils::write.csv(x, file.path(OUT_DIR, paste0(stem, ".csv")),
                   row.names = FALSE, na = "")
}
read_xlsx <- function(path) as.data.frame(readxl::read_excel(path,
  .name_repair = "minimal"), check.names = FALSE, stringsAsFactors = FALSE)
assert_unique <- function(x, name) {
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x))
    stop("Missing, empty or duplicated ", name)
}

# ---------------------------- 3. INPUTS -------------------------------------
ct <- read_xlsx(COUNT_FILE); tax <- read_xlsx(TAX_FILE); md <- read_xlsx(META_FILE)
for (d in list(ct, tax, md)) assert_unique(names(d), "input column names")
stopifnot("OTU" %in% names(ct), "OTU" %in% names(tax),
          all(c("Sample_name", "Phase", "Layer", "Aggregate") %in% names(md)))
ids <- trimws(as.character(ct$OTU))
samples <- setdiff(names(ct), "OTU")
assert_unique(ids, "MAG IDs"); assert_unique(samples, "count sample IDs")
tax$OTU <- trimws(as.character(tax$OTU)); assert_unique(tax$OTU, "taxonomy MAG IDs")
md$Sample_name <- trimws(as.character(md$Sample_name))
assert_unique(md$Sample_name, "metadata sample IDs")
if (!setequal(samples, md$Sample_name)) stop("Count and metadata sample IDs differ")
if (!all(ids %in% tax$OTU)) stop("Some count MAG IDs are missing from taxonomy")
X <- as.matrix(ct[, samples, drop = FALSE]); suppressWarnings(storage.mode(X) <- "double")
if (any(!is.finite(X)) || any(X < 0) || any(X != round(X)) ||
    any(X > .Machine$integer.max)) stop("MAG counts must be nonnegative integers")
storage.mode(X) <- "integer"; dimnames(X) <- list(ids, samples)
if (any(colSums(X) <= 0)) stop("A sample has zero total mapped MAG reads")
md <- md[match(samples, md$Sample_name), , drop = FALSE]
md$Phase <- trimws(as.character(md$Phase))
md$Depth <- trimws(as.character(md$Layer))
md$Aggregate <- sub("^[0-9]+_", "", trimws(as.character(md$Aggregate)))
md$Aggregate[md$Aggregate == "Floc"] <- "Flocs"
md$Aggregate <- factor(md$Aggregate, levels = FRACTIONS)
# EXACT same parent-ID convention as the previous PCoA/forest R script.
md$BucketCode <- sub("\\..*$", "", md$Sample_name)
md$ParentID <- paste(md$Phase, md$Depth, md$BucketCode, sep = "_")
rownames(md) <- md$Sample_name
if (anyNA(md$Aggregate) || anyNA(md$Phase) || anyNA(md$Depth) ||
    !all(md$Phase %in% c("Anaerobic", "Aerobic")) ||
    !all(md$Depth %in% c("Top", "Bottom"))) stop("Unexpected phase, depth or fraction labels")
stopifnot(ncol(X) == 48L, length(unique(md$ParentID)) == 12L,
          all(table(md$Phase, md$Depth, md$Aggregate) == 3L),
          all(table(md$ParentID, md$Aggregate) == 1L))
if (nrow(X) != 2356L) warning("Expected 2356 MAGs from manuscript; input contains ", nrow(X))
tax <- tax[match(ids, tax$OTU), , drop = FALSE]
# Prefix all taxonomy columns so no annotation can overwrite a statistical field.
ann <- tax[, setdiff(names(tax), "OTU"), drop = FALSE]
names(ann) <- paste0("Tax_", names(ann)); rownames(ann) <- ids
# Use every MAG in Bray-Curtis and relative abundance denominators, including
# unclassified MAGs. DESeq2 filtering does NOT change this denominator.
P <- sweep(X, 2L, colSums(X), "/")
write_csv(data.frame(md[, c("Sample_name", "Phase", "Depth", "Aggregate",
                          "BucketCode", "ParentID")], Total_MAG_reads = colSums(X)),
          "00_sample_parent_audit")
log_msg("Validated ", nrow(X), " MAGs; 48 fraction samples; 12 parents.")

# ---------------------------- 4. DESIGN -------------------------------------
scopes <- list(
  Anaerobic_Top    = md$Phase == "Anaerobic" & md$Depth == "Top",
  Anaerobic_Bottom = md$Phase == "Anaerobic" & md$Depth == "Bottom",
  Aerobic_Combined = md$Phase == "Aerobic"
)
pairs <- combn(FRACTIONS, 2L, simplify = FALSE)
get_cd <- function(scope, groups) {
  z <- md[scopes[[scope]] & as.character(md$Aggregate) %in% groups,
          c("Sample_name", "Phase", "Depth", "ParentID", "Aggregate"), drop = FALSE]
  z$Aggregate <- factor(as.character(z$Aggregate), levels = groups)
  z$ParentID <- factor(z$ParentID)
  z <- z[order(z$ParentID, z$Aggregate), , drop = FALSE]
  stopifnot(all(table(z$ParentID, z$Aggregate) == 1L),
            nlevels(z$ParentID) == (if (scope == "Aerobic_Combined") 6L else 3L))
  z
}
add_annotation <- function(d) {
  stopifnot(all(d$MAG_ID %in% ids))
  { a <- ann[d$MAG_ID, , drop = FALSE]; rownames(a) <- NULL; rownames(d) <- NULL; cbind(d, a) }
}
bh <- function(p) {
  out <- rep(NA_real_, length(p)); i <- is.finite(p)
  out[i] <- stats::p.adjust(p[i], method = "BH"); out
}
# Detection rule uses per-fraction samples, not counts pooled across parents.
filter_mags <- function(m, cd) {
  detected <- vapply(levels(cd$Aggregate), function(a)
    rowSums(m[, cd$Aggregate == a, drop = FALSE] >= MIN_COUNT) >= MIN_PRESENT,
    FUN.VALUE = logical(nrow(m)))
  rowSums(detected) >= (if (MAG_FILTER == "BOTH") 2L else 1L)
}
make_dds <- function(m, cd) {
  stopifnot(identical(colnames(m), rownames(cd)))
  design_mat <- stats::model.matrix(~ ParentID + Aggregate, cd)
  if (qr(design_mat)$rank != ncol(design_mat) || nrow(design_mat) <= ncol(design_mat))
    stop("Rank-deficient or saturated DESeq2 design")
  d <- DESeq2::DESeqDataSetFromMatrix(countData = m, colData = cd,
                                      design = ~ ParentID + Aggregate)
  d <- DESeq2::estimateSizeFactors(d, type = "poscounts")
  if (any(!is.finite(sizeFactors(d))) || any(sizeFactors(d) <= 0))
    stop("Invalid size factors after MAG filtering")
  d
}
# ---------------------------- 5. DESEQ2 WALD --------------------------------
# One common fit per scope; no LRT, no preselection of a winner, no LFC shrinkage.
# Same size factors, dispersions and eligible MAGs for every contrast.
base_out <- list(); size_audit <- list(); wald_out <- list()
for (scope in names(scopes)) {
  cd <- get_cd(scope, FRACTIONS); m <- X[, rownames(cd), drop = FALSE]
  keep <- filter_mags(m, cd)
  log_msg(scope, ": ", sum(keep), " / ", nrow(m), " MAGs eligible")
  if (sum(keep) < 2L) stop(scope, ": too few eligible MAGs for DESeq2")
  d <- make_dds(m[keep, , drop = FALSE], cd)
  d <- DESeq2::estimateDispersions(d, fitType = FIT_TYPE, quiet = TRUE)
  dw <- DESeq2::nbinomWaldTest(d, betaPrior = FALSE, quiet = TRUE)
  base <- data.frame(Scope = scope, MAG_ID = ids, N_parents = nlevels(cd$ParentID),
    Passed_prefilter = keep, Total_reads_scope = rowSums(m), stringsAsFactors = FALSE)
  base$Detected_in_scope <- base$Total_reads_scope > 0
  for (a in FRACTIONS) {
    sel <- rownames(cd)[cd$Aggregate == a]
    base[[paste0("Detected_samples_", a)]] <- rowSums(X[, sel, drop = FALSE] >= MIN_COUNT)
  }
  base_out[[scope]] <- base
  size_audit[[scope]] <- data.frame(Scope = scope, cd, Size_factor = sizeFactors(d), row.names = NULL)
  if (SAVE_FITS) saveRDS(dw, file.path(OUT_DIR, paste0(scope, "_Wald_fit.rds")))
  for (g in pairs) {
    key <- paste(scope, g[2], "vs", g[1], sep = "_")
    # Unshrunk two-sided Wald results, default Cook's masking; no independent filtering.
    r <- as.data.frame(DESeq2::results(dw, contrast = c("Aggregate", g[2], g[1]),
      alpha = ALPHA, independentFiltering = FALSE))
    r$Dispersion <- dispersions(dw)
    r$LFC_CI95_low <- r$log2FoldChange - stats::qnorm(.975) * r$lfcSE
    r$LFC_CI95_high <- r$log2FoldChange + stats::qnorm(.975) * r$lfcSE
    out <- base
    for (nm in names(r)) out[[nm]] <- r[[nm]][match(ids, rownames(r))]
    out$Numerator <- g[2]; out$Denominator <- g[1]
    out$Contrast <- paste(g[2], "vs", g[1])
    out$Test_status <- ifelse(!out$Passed_prefilter, "Excluded_prefilter",
      ifelse(!is.finite(out$pvalue), "No_pvalue", "Tested"))
    wald_out[[key]] <- out
  }
}
wald <- do.call(rbind, wald_out); rownames(wald) <- NULL
wald$FDR_all_six_within_scope <- NA_real_
for (scope in names(scopes)) {
  i <- which(wald$Scope == scope & wald$Passed_prefilter)
  p <- wald$pvalue[i]; p[!is.finite(p)] <- 1
  wald$FDR_all_six_within_scope[i] <- p.adjust(p, method = "BH")
}
# Pairwise adjusted p-values are reported for context, not used to select the winner.
size_factors <- do.call(rbind, size_audit); rownames(size_factors) <- NULL
write_csv(add_annotation(wald), "01_MAG_Wald_all")
write_csv(size_factors, "02_DESeq2_size_factors")

# ---------------------------- 6. PERMANOVA ----------------------------------
# Direct distance-based sums of squares, equivalent to the sequential
# Aggregate term after ParentID in adonis2 for this balanced blocked design.
# No vegan/permute method dispatch: avoids reported getType() package conflict.
# All sample profiles sum to one, so Bray-Curtis = Manhattan distance / 2.
# The response Gram matrix is permuted within parent; parent projection is
# invariant under these permutations. This is also equivalent to permuting
# residuals of the parent-only model for the aggregate term.
bray_dist <- function(profile) {
  stopifnot(is.matrix(profile), all(is.finite(profile)), all(profile >= 0),
            all(abs(colSums(profile) - 1) < 1e-8))
  stats::dist(t(profile), method = "manhattan") / 2
}
perm_matrix <- function(cd) {
  blocks <- split(seq_len(nrow(cd)), cd$ParentID)
  n <- nrow(cd); obs <- seq_len(n)
  if (nlevels(cd$Aggregate) == 2L) {
    flags <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(blocks))))
    z <- t(vapply(seq_len(nrow(flags)), function(k) {
      v <- obs
      for (j in seq_along(blocks)) if (flags[k, j]) v[blocks[[j]]] <- rev(blocks[[j]])
      v
    }, FUN.VALUE = integer(n)))
    return(z[rowSums(z != matrix(obs, nrow(z), n, byrow = TRUE)) > 0L, , drop = FALSE])
  }
  # Uniform sampling without replacement from allowed nonidentity permutations.
  # Each parent has exactly four samples, so there are 24^nparent allocations.
  stopifnot(all(lengths(blocks) == 4L))
  target <- as.integer(min(N_PERM, factorial(4)^length(blocks) - 1))
  z <- matrix(NA_integer_, target, n)
  seen <- new.env(hash = TRUE, parent = emptyenv())
  assign(paste(obs, collapse = ","), TRUE, envir = seen)
  k <- 0L
  while (k < target) {
    v <- obs
    for (j in blocks) v[j] <- sample(j, length(j), replace = FALSE)
    code <- paste(v, collapse = ",")
    if (!exists(code, envir = seen, inherits = FALSE)) {
      assign(code, TRUE, envir = seen)
      k <- k + 1L; z[k, ] <- v
    }
  }
  z
}
# Direct pseudo-F from Gower-centered squared Bray-Curtis distances.
# H_parent projects onto the parent model (including intercept).
# H_aggregate = H_full - H_parent projects onto the added aggregate term.
blocked_permanova <- function(D, cd, pm) {
  n <- nrow(cd)
  M <- as.matrix(D)
  stopifnot(nrow(M) == n, identical(rownames(M), rownames(cd)))
  J <- diag(n) - matrix(1/n, n, n)
  G <- -0.5 * J %*% (M^2) %*% J
  G <- (G + t(G))/2
  X0 <- stats::model.matrix(~ ParentID, data = cd)
  X1 <- stats::model.matrix(~ ParentID + Aggregate, data = cd)
  q0 <- qr(X0); q1 <- qr(X1)
  stopifnot(q0$rank == ncol(X0), q1$rank == ncol(X1), q1$rank > q0$rank, q1$rank < n)
  H0 <- tcrossprod(qr.Q(q0)); H1 <- tcrossprod(qr.Q(q1))
  HA <- H1 - H0
  df0 <- q0$rank - 1L; dfA <- q1$rank - q0$rank; dfE <- n - q1$rank
  ssT <- sum(diag(G)); ss0 <- sum(H0 * G)
  ssA <- sum(HA * G); ssE <- ssT - ss0 - ssA
  if (!is.finite(ssT) || ssT <= 0 || !is.finite(ssE) || ssE <= 0)
    stop("Nonpositive total or residual SS in raw Bray-Curtis PERMANOVA; inspect distances and design")
  f_obs <- (ssA/dfA)/(ssE/dfE)
  # Only the aggregate term is tested; parent labels never change.
  f_perm <- vapply(seq_len(nrow(pm)), function(i) {
    j <- pm[i, ]; ss <- sum(HA * G[j, j, drop = FALSE]); re <- ssT - ss0 - ss
    if (!is.finite(re) || re <= 0) stop("Nonpositive residual SS in a Bray-Curtis permutation")
    (ss/dfA)/(re/dfE)
  }, numeric(1))
  tol <- 1e-10 * max(1, abs(f_obs))
  p <- (1 + sum(f_perm >= f_obs - tol))/(1 + length(f_perm))
  a <- data.frame(Df = c(df0, dfA, dfE, n-1L),
    SumOfSqs = c(ss0, ssA, ssE, ssT), R2 = c(ss0, ssA, ssE, ssT)/ssT,
    F = c(NA_real_, f_obs, NA_real_, NA_real_),
    check.names = FALSE, row.names = c("ParentID", "Aggregate", "Residual", "Total"))
  a[["Pr(>F)"]] <- c(NA_real_, p, NA_real_, NA_real_)
  a
}
perm_out <- list(); disp_out <- list(); perm_tables <- list()
run_permanova <- function(scope, groups, omnibus = FALSE) {
  cd <- get_cd(scope, groups)
  key <- if (omnibus) paste0(scope, "_Omnibus") else paste(scope, groups[2], "vs", groups[1], sep = "_")
  D <- bray_dist(P[, rownames(cd), drop = FALSE])
  pm <- perm_matrix(cd)
  stopifnot(nrow(pm) > 0L,
    all(apply(pm, 1L, function(v) identical(sort(as.integer(v)), seq_len(nrow(cd))))),
    all(apply(pm, 1L, function(v) all(cd$ParentID[v] == cd$ParentID))))
  a <- blocked_permanova(D, cd, pm)
  ss <- a["Aggregate", "SumOfSqs"]; residual <- a["Residual", "SumOfSqs"]
  s <- data.frame(Scope = scope, Comparison = if (omnibus) "All_four_fractions" else paste(groups[2], "vs", groups[1]),
    Test = if (omnibus) "Omnibus" else "Pairwise", N_parents = nlevels(cd$ParentID), N_samples = nrow(cd),
    N_MAGs = nrow(P), Aggregate_df = a["Aggregate", "Df"], Residual_df = a["Residual", "Df"],
    SS_aggregate = ss, SS_residual = residual, R2_total = a["Aggregate", "R2"],
    R2_partial_given_parent = ss/(ss+residual),
    Pseudo_F = a["Aggregate", "F"], pvalue = a["Aggregate", "Pr(>F)"],
    Permutations_nonidentity = nrow(pm), Permutation_type = if (omnibus) "Monte_Carlo_within_parent" else "Exact_paired_swaps",
    Min_attainable_p = if (omnibus) NA_real_ else 2/(nrow(pm)+1),
    Monte_Carlo_p_resolution = if (omnibus) 1/(nrow(pm)+1) else NA_real_,
    stringsAsFactors = FALSE)
  perm_out[[key]] <<- s
  perm_tables[[key]] <<- data.frame(Fit = key, Term = rownames(a), a, row.names = NULL, check.names = FALSE)
  # Descriptive dispersion diagnostic, NOT a formal PERMDISP test.
  # Square-root Bray-Curtis on normalized profiles is Euclidean. Center full
  # positive-coordinate representation within parents, then compute distances
  # to each fraction's centroid. Never use the two displayed PCoA axes here.
  E <- stats::cmdscale(sqrt(D), k = nrow(cd)-1L, eig = TRUE, add = FALSE)
  coords <- as.matrix(E$points)
  if (!ncol(coords)) stop("No positive coordinates for dispersion diagnostic")
  for (b in levels(cd$ParentID)) {
    j <- which(cd$ParentID == b)
    coords[j, ] <- sweep(coords[j, , drop = FALSE], 2L, colMeans(coords[j, , drop = FALSE]), "-")
  }
  dist_to_centroid <- numeric(nrow(cd))
  for (g in groups) {
    j <- which(cd$Aggregate == g); v <- coords[j, , drop = FALSE]
    dist_to_centroid[j] <- sqrt(rowSums(sweep(v, 2L, colMeans(v), "-")^2))
  }
  disp_out[[key]] <<- data.frame(Fit = key, Scope = scope, Sample_name = rownames(cd),
    ParentID = cd$ParentID, Depth = cd$Depth, Aggregate = cd$Aggregate,
    Distance_to_fraction_centroid_parent_centered_sqrtBC = dist_to_centroid)
  log_msg(key, ": PERMANOVA R2 = ", signif(s$R2_total, 4), "; p = ", signif(s$pvalue, 4))
}
for (scope in names(scopes)) {
  run_permanova(scope, FRACTIONS, omnibus = TRUE)
  for (g in pairs) run_permanova(scope, g)
}
perm <- do.call(rbind, perm_out); rownames(perm) <- NULL
stopifnot(nrow(perm) == 21L, all(is.finite(perm$pvalue)))
perm$FDR <- NA_real_
for (scope in names(scopes)) {
  i <- which(perm$Scope == scope & perm$Test == "Pairwise")
  perm$FDR[i] <- bh(perm$pvalue[i])
}
i <- which(perm$Test == "Omnibus"); perm$FDR[i] <- bh(perm$pvalue[i])
perm$FDR_family <- ifelse(perm$Test == "Omnibus", "Three_omnibus_scopes", "Six_pairwise_within_scope")
all_terms <- do.call(rbind, perm_tables); rownames(all_terms) <- NULL
disp <- do.call(rbind, disp_out); rownames(disp) <- NULL
disp_summary <- do.call(rbind, lapply(split(disp, interaction(disp$Fit, disp$Aggregate, drop = TRUE)), function(z) {
  v <- z$Distance_to_fraction_centroid_parent_centered_sqrtBC
  data.frame(Fit = z$Fit[1], Scope = z$Scope[1], Aggregate = as.character(z$Aggregate[1]),
             N_parents = length(v), Mean_distance = mean(v), SD_distance = stats::sd(v))
})); rownames(disp_summary) <- NULL
write_csv(perm, "07_PERMANOVA_summary")
write_csv(all_terms, "08_PERMANOVA_all_terms")
write_csv(disp_summary, "09_Dispersion_descriptive")
write_csv(disp, "10_Dispersion_sample_distances")

# ---------------------------- 7a. TAXONOMIC ANNOTATION -----------------------
stopifnot(all(c("Genus", "Genus_old") %in% names(tax)))
old <- trimws(as.character(tax$Genus_old)); curated <- trimws(as.character(tax$Genus))
assigned <- !is.na(old) & grepl("^g__[^[:space:]]+", old) &
  !(tolower(old) %in% c("g__na", "g__n/a", "g__unknown", "g__unclassified")) &
  !is.na(curated) & nzchar(curated) &
  !(tolower(curated) %in% c("na", "n/a", "unknown", "unclassified")) & !(curated %in% ids)
if (!any(assigned)) stop("No valid genus classifications")
by_old <- split(curated[assigned], old[assigned])
if (any(vapply(by_old, function(z) length(unique(z)) != 1L, logical(1))))
  stop("An original GTDB genus maps to multiple curated labels")
by_cur <- split(old[assigned], curated[assigned])
collisions <- names(by_cur)[vapply(by_cur, function(z) length(unique(z)) > 1L, logical(1))]
strict_genus <- rep(NA_character_, length(ids))
strict_genus[assigned] <- ifelse(curated[assigned] %in% collisions,
  paste0(curated[assigned], " [GTDB:", sub("^g__", "", old[assigned]), "]"), curated[assigned])
report_genus <- strict_genus
if (POOL_COMPETIBACTER_IN_REPORTS) report_genus[assigned & curated == "Ca. Competibacter"] <- "Ca. Competibacter"
functional <- rep("Other", length(ids))
functional[curated %in% c("Nitrosomonas")] <- "AOB"
functional[curated %in% c("Nitrospira", "Nitrotoga")] <- "NOB"
functional[curated %in% c("Ca. Phosphoribacter", "Ca. Accumulibacter", "Tetrasphaera", "Ca. Lutibacillus", "Phycicoccus", "Azonexus")] <- "PAO"
functional[curated %in% c("Ca. Competibacter", "Ca. Contendobacter", "Ca. Defluviicoccus", "Micropruina", "Propionivibrio", "Propionicimonas")] <- "GAO"
functional[!assigned] <- "Unclassified"
map <- data.frame(MAG_ID = ids, GTDB_genus = old, Curated_genus = curated,
  Genus_strict = strict_genus, Genus_report = report_genus, Function = functional,
  Genus_assigned = assigned, stringsAsFactors = FALSE)
write_csv(map, "12_MAG_genus_mapping")

# ---------------------------- 7. DIRECTIONAL IUT -----------------------------
# For candidate a: H0 = at least one LFC(a vs b) <= 0; H1 = all three > 0.
# p_IUT = max of the three one-sided Wald p-values (no independence assumption
# among the three constituent tests). Correct across ALL eligible MAG x 4
# candidates within each scope, NOT just positive candidates or winners.
# Missing component tests are conservatively represented by p=1 for adjustment.
# No relative-abundance ranking or LRT gate is used.
winners <- list(); candidates <- list()
for (scope in names(scopes)) {
  z <- base_out[[scope]]
  w <- wald[wald$Scope == scope, , drop = FALSE]
  stopifnot(identical(z$MAG_ID, ids))
  cand_scope <- list()
  for (a in FRACTIONS) {
    others <- setdiff(FRACTIONS, a)
    L <- p <- matrix(NA_real_, nrow(z), 3L, dimnames = list(ids, others))
    for (b in others) {
      j <- which((w$Numerator == a & w$Denominator == b) | (w$Numerator == b & w$Denominator == a))
      d <- w[j, , drop = FALSE]; d <- d[match(ids, d$MAG_ID), , drop = FALSE]
      stopifnot(identical(d$MAG_ID, ids))
      L[, b] <- ifelse(d$Numerator == a, 1, -1) * d$log2FoldChange
      # Directional conversion of the unshrunk two-sided Wald p-value.
      p[, b] <- ifelse(L[, b] > 0, d$pvalue/2,
                      ifelse(L[, b] < 0, 1-d$pvalue/2, 0.5))
      p[!is.finite(d$pvalue), b] <- NA_real_
    }
    complete <- rowSums(is.finite(p) & is.finite(L)) == 3L
    pp <- min_lfc <- rep(NA_real_, nrow(z))
    if (any(complete)) {
      pp[complete] <- apply(p[complete, , drop = FALSE], 1L, max)
      min_lfc[complete] <- apply(L[complete, , drop = FALSE], 1L, min)
    }
    ca <- data.frame(Scope = scope, MAG_ID = ids, Candidate = a,
      Eligible = z$Passed_prefilter, All_three_testable = complete,
      Min_log2FC_vs_other_three = min_lfc, IUT_pvalue = pp,
      stringsAsFactors = FALSE)
    for (k in seq_along(others)) {
      ca[[paste0("Comparator_", k)]] <- others[k]
      ca[[paste0("Log2FC_", k)]] <- L[, k]
      ca[[paste0("One_sided_p_", k)]] <- p[, k]
    }
    cand_scope[[a]] <- ca
  }
  ca <- do.call(rbind, cand_scope); rownames(ca) <- NULL
  ca$IUT_FDR <- ca$IUT_Holm <- NA_real_
  i <- which(ca$Eligible)
  tmp <- ca$IUT_pvalue[i]; tmp[!is.finite(tmp)] <- 1
  ca$IUT_FDR[i] <- p.adjust(tmp, method = "BH")
  ca$IUT_Holm[i] <- p.adjust(tmp, method = "holm")
  ca$IUT_adjusted_primary <- if (IUT_ADJUST == "BH") ca$IUT_FDR else ca$IUT_Holm
  ca$Supported_all_three <- ca$Eligible & ca$All_three_testable &
    !is.na(ca$IUT_adjusted_primary) & ca$IUT_adjusted_primary < ALPHA &
    !is.na(ca$Min_log2FC_vs_other_three) & ca$Min_log2FC_vs_other_three > 0
  supp <- ca[ca$Supported_all_three, , drop = FALSE]
  if (anyDuplicated(supp$MAG_ID)) stop("Multiple supported fractions for one MAG")
  idx <- match(ids, supp$MAG_ID)
  z$DESeq2_supported_fraction <- supp$Candidate[idx]
  z$Winner_min_log2FC <- supp$Min_log2FC_vs_other_three[idx]
  z$Winner_IUT_pvalue <- supp$IUT_pvalue[idx]
  z$Winner_IUT_FDR <- supp$IUT_FDR[idx]
  z$Winner_IUT_Holm <- supp$IUT_Holm[idx]
  z$Winner_adjusted_primary <- supp$IUT_adjusted_primary[idx]
  tested <- tapply(ca$All_three_testable, ca$MAG_ID, any)
  z$Any_candidate_testable <- as.logical(tested[ids])
  z$Status <- ifelse(!z$Detected_in_scope, "Not_detected",
    ifelse(!z$Passed_prefilter, "Excluded_prefilter",
    ifelse(!z$Any_candidate_testable, "No_complete_directional_test",
    ifelse(is.na(z$DESeq2_supported_fraction), "No_supported_fraction", "Supported"))))
  z$Genus_strict <- strict_genus; z$Genus_report <- report_genus; z$Function <- functional
  winners[[scope]] <- z; candidates[[scope]] <- ca
  log_msg(scope, ": ", nrow(supp), " MAGs with a supported fraction (", IUT_ADJUST, ")")
}
mag_dist <- do.call(rbind, winners); rownames(mag_dist) <- NULL
candidate_tests <- do.call(rbind, candidates); rownames(candidate_tests) <- NULL
mag_supported <- mag_dist[mag_dist$Status == "Supported", , drop = FALSE]
write_csv(add_annotation(mag_dist), "13_MAG_directional_assignments_all")
write_csv(add_annotation(candidate_tests), "14_MAG_directional_IUT_all")
write_csv(add_annotation(mag_supported), "15_MAG_directional_supported")

# Genus-level counts are descriptive summaries of statistically tested MAGs.
# Denominator is all detected MAGs of that genus in this scope, not just winners.
# Also report eligible and testable denominators to expose power/filtering.
summarize_genus <- function(key) {
  d <- mag_dist[!is.na(mag_dist[[key]]), , drop = FALSE]
  blocks <- split(d, interaction(d$Scope, d[[key]], drop = TRUE, lex.order = TRUE))
  o <- do.call(rbind, lapply(blocks, function(v) {
    n <- sum(v$Detected_in_scope); nt <- nrow(v)
    ne <- sum(v$Passed_prefilter); ntest <- sum(v$Any_candidate_testable)
    ds <- vapply(FRACTIONS, function(a) sum(v$DESeq2_supported_fraction == a, na.rm = TRUE), integer(1))
    stopifnot(sum(ds) <= n, sum(ds) <= ne, sum(ds) <= ntest)
    o <- data.frame(Scope = v$Scope[1], Genus = v[[key]][1], Function = v$Function[1],
      N_MAGs_total = nt, N_MAGs_detected = n, N_MAGs_not_detected = nt-n,
      N_MAGs_eligible = ne, N_MAGs_testable = ntest, N_MAGs_supported = sum(ds),
      N_MAGs_detected_without_supported_fraction = n-sum(ds), stringsAsFactors = FALSE)
    for (a in FRACTIONS) {
      o[[paste0("N_supported_", a)]] <- ds[[a]]
      o[[paste0("Pct_detected_supported_", a)]] <- if (n) 100*ds[[a]]/n else NA_real_
      o[[paste0("Pct_testable_supported_", a)]] <- if (ntest) 100*ds[[a]]/ntest else NA_real_
    }
    o$Most_frequent_supported_fraction <- if (!sum(ds)) NA_character_ else paste(names(ds)[ds == max(ds)], collapse = "; ")
    o$Summary <- if (!n) "No MAG detected" else if (!sum(ds)) paste0("0/", n, " detected MAGs with supported fraction") else
      paste0(max(ds), "/", n, " detected MAGs supported in ", o$Most_frequent_supported_fraction,
        " (", ne, " eligible; ", ntest, " testable; ", sum(ds), " supported overall)")
    o
  }))
  rownames(o) <- NULL
  o[order(match(o$Scope, names(scopes)), o$Genus), , drop = FALSE]
}
genus_summary <- summarize_genus("Genus_report")
genus_strict_summary <- summarize_genus("Genus_strict")
write_csv(genus_summary, "16_Genus_MAG_IUT_heatmap_groups")
write_csv(genus_strict_summary, "17_Genus_MAG_IUT_strict_GTDB")
long <- do.call(rbind, lapply(FRACTIONS, function(a) {
  data.frame(genus_summary[, c("Scope", "Genus", "Function", "N_MAGs_total", "N_MAGs_detected", "N_MAGs_eligible", "N_MAGs_testable")],
    Aggregate = a, N_supported = genus_summary[[paste0("N_supported_", a)]],
    Pct_supported = genus_summary[[paste0("Pct_detected_supported_", a)]])
}))
rownames(long) <- NULL
write_csv(long, "18_Genus_MAG_IUT_long")
coverage <- do.call(rbind, lapply(winners, function(v) data.frame(Scope = v$Scope[1],
  N_MAGs = nrow(v), N_detected = sum(v$Detected_in_scope), N_eligible = sum(v$Passed_prefilter),
  N_testable = sum(v$Any_candidate_testable), N_supported = sum(v$Status == "Supported"),
  N_genus_assigned = sum(!is.na(v$Genus_report)),
  N_detected_genus_assigned = sum(v$Detected_in_scope & !is.na(v$Genus_report)),
  N_supported_genus_assigned = sum(v$Status == "Supported" & !is.na(v$Genus_report)))))
write_csv(coverage, "19_MAG_IUT_coverage")


# PCoA coordinates used by base-R graphics; no ggplot2, ggtext or patchwork.
pcoa_scores <- list()
for (sc in names(scopes)) {
  cd <- get_cd(sc, FRACTIONS)
  D <- bray_dist(P[, rownames(cd), drop = FALSE])
  e <- stats::cmdscale(D, k = 2L, eig = TRUE, add = FALSE)
  if (ncol(e$points) < 2L) {
    stop("PCoA has fewer than two positive axes: ", sc)
  }
  pct <- 100*e$eig[1:2]/sum(e$eig[e$eig > 0])
  pcoa_scores[[sc]] <- data.frame(cd, PC1 = e$points[,1], PC2 = e$points[,2],
    Scope = sc, PC1_pct = pct[1], PC2_pct = pct[2], row.names = NULL)
}
if (length(pcoa_scores)) write_csv(do.call(rbind, pcoa_scores), "21_PCoA_scores")

# ---------------------------- SUPPLEMENTARY EXCEL ---------------------------
# One readable main sheet; full statistical evidence on separate sheets.
make_overview <- function(d) {
  d <- d[d$N_MAGs_detected > 0, , drop = FALSE]
  d <- d[order(match(d$Scope, c("Anaerobic_Top", "Anaerobic_Bottom", "Aerobic_Combined")),
               d$Genus), , drop = FALSE]
  out <- data.frame(Sampling_group = unname(c(Anaerobic_Top = "Anaerobic Top (4.5 m)",
    Anaerobic_Bottom = "Anaerobic Bottom (0.5 m)", Aerobic_Combined = "Aerobic Top + Bottom")[d$Scope]),
    Genus = d$Genus, Putative_function = d$Function,
    Detected_MAGs = d$N_MAGs_detected, Eligible_MAGs = d$N_MAGs_eligible,
    Testable_MAGs = d$N_MAGs_testable, Supported_MAGs = d$N_MAGs_supported,
    stringsAsFactors = FALSE, check.names = FALSE)
  for (a in c("Flocs", "Small", "Medium", "Large")) {
    label <- if (a == "Flocs") a else paste(a, "granules")
    out[[paste0(label, " (n/N)")]] <- paste0(d[[paste0("N_supported_", a)]], "/", d$N_MAGs_detected)
  }
  out$Detected_without_supported_fraction <- d$N_MAGs_detected - d$N_MAGs_supported
  rownames(out) <- NULL
  out
}
export_workbook <- function(sheets, path) {
  wb <- openxlsx::createWorkbook()
  openxlsx::modifyBaseFont(wb, fontSize = 11, fontName = "Times New Roman")
  hdr <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#E9EDF1", wrapText = TRUE,
                               border = "Bottom", borderColour = "#A4A4A4")
  for (nm in names(sheets)) {
    d <- sheets[[nm]]
    stopifnot(is.data.frame(d), ncol(d) > 0L)
    if (nrow(d) + 1L > 1048576L) stop("Excel row limit exceeded: ", nm)
    openxlsx::addWorksheet(wb, nm, gridLines = FALSE)
    openxlsx::writeData(wb, nm, d, withFilter = nrow(d) > 0L, keepNA = FALSE)
    openxlsx::addStyle(wb, nm, hdr, rows = 1L, cols = seq_len(ncol(d)), gridExpand = TRUE)
    openxlsx::freezePane(wb, nm, firstRow = TRUE)
    openxlsx::setColWidths(wb, nm, cols = seq_len(ncol(d)), widths = pmin(36, pmax(15, nchar(names(d))+2)))
    openxlsx::setRowHeights(wb, nm, rows = 1L, heights = 34)
    if (nm == "Genus_overview") openxlsx::setColWidths(wb, nm, cols = 1:2, widths = c(29, 34))
    if (nm == "Notes") openxlsx::setColWidths(wb, nm, cols = 2L, widths = 110)
    if (nm == "MAG_Wald") {
      openxlsx::setRowHeights(wb, nm, rows = 1L, heights = 60)
      openxlsx::setColWidths(wb, nm, cols = 1:2, widths = c(25, 32))
      pcols <- match(c("Unadjusted two-sided Wald p-value",
        "BH-adjusted p-value (within contrast)",
        "BH-adjusted p-value (all six contrasts within sampling group)"), names(d))
      if (nrow(d) > 0L) openxlsx::addStyle(wb, nm,
        openxlsx::createStyle(numFmt = "0.000E+00"), rows = 2:(nrow(d)+1L),
        cols = pcols, gridExpand = TRUE, stack = TRUE)
    }
    if (nm == "MAG_Wald_column_definitions") {
      openxlsx::setColWidths(wb, nm, cols = 1:3, widths = c(36, 58, 110))
      openxlsx::setRowHeights(wb, nm, rows = 2:(nrow(d)+1L), heights = 43)
      openxlsx::addStyle(wb, nm, openxlsx::createStyle(wrapText = TRUE, valign = "center"),
        rows = 2:(nrow(d)+1L), cols = 1:3, gridExpand = TRUE, stack = TRUE)
    }
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  stopifnot(file.exists(path), file.info(path)$size > 0)
}
notes <- data.frame(Topic = c("Design", "Unit", "Detection", "Filter", "Wald model", "Pairwise tests", "Joint hypothesis", "Multiplicity", "Winner", "Denominator", "Genus mapping", "PERMANOVA", "Pairwise p resolution", "PERMANOVA multiplicity", "Dispersion", "PCoA", "Scope"),
 Description = c(
 "Anaerobic Top and Bottom separately (3 matched parents each); aerobic combined (6 matched parents). Four fractions per parent; counts not pooled.",
 "Individual MAG count models; genus summaries count MAGs, not biological replicates. No genus-level differential abundance test.",
 "Detected = at least one mapped read in scope; eligibility and complete directional tests are separate.",
 paste0(MAG_FILTER, ": >=", MIN_COUNT, " reads in >=", MIN_PRESENT, " samples in ", if (MAG_FILTER == "EITHER") "at least one fraction." else "at least two fractions."),
 "One common model ~ ParentID + Aggregate per scope, poscounts size factors, shared dispersions; unshrunk Wald contrasts; default Cook's filtering, no independent filtering or count replacement.",
 "Six two-sided contrasts per scope, positive LFC means numerator higher. Wald 95% CI is approximate. padj is per contrast; FDR_all_six_within_scope is across all six contrasts and eligible MAGs (missing p=1). Neither is the winner criterion.",
 "For each of four candidate fractions, IUT p = maximum of the three one-sided Wald p-values for candidate > each other fraction. This tests the conjunction, not a largest arbitrary pairwise LFC.",
 paste0("All eligible MAG x four candidate hypotheses within a scope are corrected together, with missing component tests set to p=1 for adjustment. Primary = ", IUT_ADJUST, "; both BH and Holm supplied. BH uses usual independence/positive dependence conditions; Holm controls family-wise error without those conditions."),
 "Winner requires all three finite positive LFCs and primary adjusted IUT p < alpha. No relative-mean ranking or LRT gate. Unassigned does not imply equal abundance.",
 "Table n/N = supported MAGs / all detected MAGs of that genus in the scope. N includes filtered/untestable MAGs. Eligible and testable counts also reported; percentages can sum to less than 100%.",
 "Valid GTDB genus assignment; curated labels kept distinct on collision except explicit Competibacter pooling to match heatmaps. Strict GTDB version exported. Unclassified MAGs retained in community distances.",
 "Bray-Curtis on all MAG sample-relative read profiles; direct Gower-centered pseudo-F for ParentID + Aggregate, permutations restricted within each parent. R2_total = size SS / total SS; partial R2 = size SS / (size SS + residual SS). Parent term is not tested.",
 "Exact paired swaps: symmetric pseudo-F minimum p=0.25 (3 parents), 0.03125 (6 parents). Omnibus uses up to 4999 restricted random nonidentity permutations; Monte Carlo grid resolution is 1/(B+1), not an exact permutation minimum.",
 "BH over six pairwise PERMANOVA tests per scope; separate BH across three omnibus tests. Raw and adjusted p-values are reported.",
 "Descriptive parent-centered sqrt-Bray-Curtis distances to fraction centroids; not a formal PERMDISP test. Dispersion differences may contribute to PERMANOVA results.",
 "Separate PCoA per scope, positive-eigenvalue percentages; PERMANOVA uses complete distances, not plotted axes.",
 "One reactor and cycle; aerobic combined estimates common within-parent size association, not depth equivalence. No interaction test or absolute abundance inference."), stringsAsFactors = FALSE)


write_csv(notes, "22_analysis_notes")
overview <- make_overview(genus_summary)
write_csv(overview, "23_Genus_overview")
# Publication-facing table: rename columns only; retain all values and rows.
# Raw 01_MAG_Wald_all.csv remains unchanged for reproducible analysis.
wald_header_map <- c(
  Scope = "Sampling group",
  MAG_ID = "MAG identifier",
  N_parents = "Number of parent samples",
  Passed_prefilter = "Passed MAG count prefilter",
  Total_reads_scope = "Total mapped reads in sampling group",
  Detected_in_scope = "MAG detected in sampling group",
  Detected_samples_Flocs = "Floc samples meeting minimum read count",
  Detected_samples_Small = "Small-granule samples meeting minimum read count",
  Detected_samples_Medium = "Medium-granule samples meeting minimum read count",
  Detected_samples_Large = "Large-granule samples meeting minimum read count",
  baseMean = "Mean DESeq2-normalized read count (all fractions)",
  log2FoldChange = "Log2 fold change (numerator / denominator)",
  lfcSE = "Standard error of log2 fold change",
  stat = "Wald test statistic (z)",
  pvalue = "Unadjusted two-sided Wald p-value",
  padj = "BH-adjusted p-value (within contrast)",
  Dispersion = "Negative binomial dispersion estimate",
  LFC_CI95_low = "Log2 fold change: 95% CI lower bound",
  LFC_CI95_high = "Log2 fold change: 95% CI upper bound",
  Numerator = "Numerator aggregate-size fraction",
  Denominator = "Denominator aggregate-size fraction",
  Contrast = "Pairwise aggregate-size contrast",
  Test_status = "Wald test status",
  FDR_all_six_within_scope = "BH-adjusted p-value (all six contrasts within sampling group)",
  Tax_Kingdom = "GTDB domain",
  Tax_Phylum = "GTDB phylum",
  Tax_Class = "GTDB class",
  Tax_Order = "GTDB order",
  Tax_Family = "GTDB family",
  Tax_Genus_old = "Original GTDB genus assignment",
  Tax_Species = "GTDB species",
  Tax_MIMAG = "MIMAG quality category",
  Tax_Genus = "Curated genus or taxon label"
)
wald_column_dictionary <- data.frame(
  `Original column` = c("Scope", "MAG_ID", "N_parents", "Passed_prefilter", "Total_reads_scope", "Detected_in_scope", "Detected_samples_Flocs", "Detected_samples_Small", "Detected_samples_Medium", "Detected_samples_Large", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "Dispersion", "LFC_CI95_low", "LFC_CI95_high", "Numerator", "Denominator", "Contrast", "Test_status", "FDR_all_six_within_scope", "Tax_Kingdom", "Tax_Phylum", "Tax_Class", "Tax_Order", "Tax_Family", "Tax_Genus_old", "Tax_Species", "Tax_MIMAG", "Tax_Genus"),
  `Supplementary table column` = unname(wald_header_map),
  Definition = c(
    "Anaerobic_Top = 70 min, Top (4.5 m); Anaerobic_Bottom = 70 min, Bottom (0.5 m); Aerobic_Combined = 140 min, both depths.",
    "Unique metagenome-assembled genome identifier.",
    "Number of independently collected parent samples in the sampling group; all four fractions originate from each parent (3 anaerobic; 6 aerobic).",
    "TRUE if the MAG passed the configured count filter in this sampling group; by default at least one read in at least two samples of at least one fraction.",
    "Sum of raw mapped reads for this MAG across all four fractions and all parent samples in the sampling group.",
    "TRUE if total mapped reads in the sampling group exceed zero.",
    "Number of floc samples with raw count at least MIN_COUNT (default 1).",
    "Number of small-granule samples with raw count at least MIN_COUNT (default 1).",
    "Number of medium-granule samples with raw count at least MIN_COUNT (default 1).",
    "Number of large-granule samples with raw count at least MIN_COUNT (default 1).",
    "Mean size-factor-normalized MAG read count across all samples in the sampling group, not only the two contrasted fractions.",
    "Unshrunk parent-adjusted log2 fold change in expected normalized MAG read abundance; positive indicates higher abundance in numerator, negative in denominator.",
    "Model-based standard error of the unshrunk log2 fold change estimate.",
    "Signed Wald statistic for the null hypothesis of zero log2 fold change.",
    "Two-sided Wald p-value for the null hypothesis of zero log2 fold change; missing if excluded or not returned by DESeq2.",
    "DESeq2 Benjamini-Hochberg adjusted p-value within one pairwise contrast and sampling group; independent filtering disabled.",
    "MAG-specific fitted dispersion parameter used in the common DESeq2 model for the sampling group.",
    "Approximate unadjusted Wald confidence interval lower bound, estimate minus 1.96 times standard error; not multiplicity-adjusted.",
    "Approximate unadjusted Wald confidence interval upper bound, estimate plus 1.96 times standard error; not multiplicity-adjusted.",
    "First fraction in log2 fold change; Small, Medium and Large denote granule-size fractions.",
    "Reference fraction in log2 fold change.",
    "Numerator versus denominator; six contrasts per sampling group, fitted using one common parent-blocked model.",
    "Tested = finite raw p-value; Excluded_prefilter = MAG did not pass the count filter; No_pvalue = eligible but no finite Wald p-value.",
    "Benjamini-Hochberg adjustment across all eligible MAG-by-contrast hypotheses in the sampling group; missing eligible raw p-values enter correction as 1. Use only tested rows with finite raw p-values for inference. Primary for joint interpretation of pairwise contrasts.",
    "Original taxonomy field (called Kingdom in input); d__ denotes domain.",
    "Original taxonomic phylum assignment.",
    "Original taxonomic class assignment.",
    "Original taxonomic order assignment.",
    "Original taxonomic family assignment.",
    "Original genus annotation; may contain a higher-rank or placeholder identifier when genus is unresolved.",
    "Original species annotation; unresolved assignments may be missing.",
    "Quality category reported in the input taxonomy table (HQ, MQ, LQ).",
    "Curated reporting label supplied in taxonomy; may be a MAG identifier for unresolved genera. Not a genus-level statistical test."
  ), check.names = FALSE, stringsAsFactors = FALSE)
format_wald_for_supplement <- function(d) {
  stopifnot(all(names(wald_header_map) %in% names(d)))
  i <- match(names(d), names(wald_header_map))
  known <- !is.na(i)
  names(d)[known] <- unname(wald_header_map[i[known]])
  stopifnot(!anyDuplicated(names(d)))
  d
}
wald_publication <- format_wald_for_supplement(add_annotation(wald))
write_csv(wald_publication, "24_MAG_Wald_publication")
# Manuscript Table S7 (publication-ready, same rows and values).
write_csv(wald_publication, "Table_S7_MAG_Aggregate_Pairwise_DESeq2")
write_csv(wald_column_dictionary, "25_MAG_Wald_column_definitions")

sheets <- list(Genus_overview = overview, PERMANOVA = perm, Notes = notes,
  Genus_details = genus_summary, Genus_strict_GTDB = genus_strict_summary,
  Genus_by_fraction = long, MAG_assignments = add_annotation(mag_dist),
  MAG_supported = add_annotation(mag_supported), MAG_directional_IUT = add_annotation(candidate_tests),
  MAG_Wald = wald_publication, MAG_Wald_column_definitions = wald_column_dictionary,
  PERMANOVA_terms = all_terms,
  Dispersion_descriptive = disp_summary, Dispersion_samples = disp, Coverage = coverage,
  Genus_mapping = map, Size_factors = size_factors,
  Sample_parent_audit = md[, c("Sample_name", "Phase", "Depth", "Aggregate", "ParentID")])
if (length(pcoa_scores)) sheets$PCoA_scores <- do.call(rbind, pcoa_scores)
# All machine-readable CSVs are always saved. Honour the repository's
# AGS_TABLE_EXPORT_FORMAT setting for Excel output.
if (table_export_format == "xlsx") {
  export_workbook(sheets, file.path(OUT_DIR, "MAG_Aggregate_IUT_PERMANOVA_Supplementary.xlsx"))
  export_workbook(list(MAG_Wald = wald_publication,
                       MAG_Wald_column_definitions = wald_column_dictionary),
                  file.path(OUT_DIR, "Table_S7_MAG_Aggregate_Pairwise_DESeq2.xlsx"))
}
capture.output(utils::sessionInfo(), file = file.path(OUT_DIR, "R_sessionInfo.txt"))
# ---------------------------- PCoA FIGURES (BASE R) -------------------------
# No ggplot2, ggtext, patchwork, S7 or vegan required for graphics.
# Excel is already saved before graphics are attempted.
FIG_DIR <- file.path(OUT_DIR, "PCoA_figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
AGG_COLS <- c(Flocs = "#4B8CFF", Small = "#00A835", Medium = "#E53E3E", Large = "#FF8C00")
AGG_FULL <- c(Flocs = "Flocs", Small = "Small granules", Medium = "Medium granules", Large = "Large granules")
DEPTH_PCH <- c(Top = 16L, Bottom = 17L)
SCOPE_LABELS <- c(Anaerobic_Top = "Anaerobic Top (4.5 m)",
                  Anaerobic_Bottom = "Anaerobic Bottom (0.5 m)",
                  Aerobic_Combined = "Aerobic Top + Bottom")

# Match the existing PCoA color/shape convention, with 18-pt axis titles and
# 16-pt tick labels (device pointsize = 12). Separate axes in each panel.
# R2 shown is the fraction term's share of total SS, not partial R2.
draw_pcoa <- function(scope_names, font_family) {
  k <- length(scope_names)
  graphics::layout(matrix(seq_len(k+1L), nrow = 1L), widths = c(rep(5.8, k), 3.0))
  for (sc in scope_names) {
    d <- pcoa_scores[[sc]]
    st <- perm[perm$Scope == sc & perm$Test == "Omnibus", , drop = FALSE]
    stopifnot(nrow(st) == 1L, nrow(d) == (if (sc == "Aerobic_Combined") 24L else 12L))
    graphics::par(family = font_family, mar = c(4.8, 5.2, 3.45, 1.4),
                  mgp = c(3.25, .85, 0), tcl = -.28, las = 1,
                  cex = 1, cex.axis = 16/12, cex.lab = 18/12, font.lab = 2, font.axis = 2)
    graphics::plot(d$PC1, d$PC2, type = "n", xlab = "", ylab = "", axes = FALSE,
                   xaxs = "r", yaxs = "r")
    graphics::axis(1, cex.axis = 16/12, font = 2)
    graphics::axis(2, cex.axis = 16/12, font = 2, las = 1)
    graphics::box(lwd = 1)
    graphics::title(xlab = sprintf("PCoA 1 (%.1f%%)", d$PC1_pct[1]),
                    ylab = sprintf("PCoA 2 (%.1f%%)", d$PC2_pct[1]),
                    cex.lab = 18/12, font.lab = 2)
    graphics::points(d$PC1, d$PC2, col = unname(AGG_COLS[as.character(d$Aggregate)]),
                     pch = unname(DEPTH_PCH[as.character(d$Depth)]), cex = 1.65)
    # Panel identifiers only; sampling-group names are explained in the caption.
    p_label <- format.pval(st$pvalue, digits = 3, eps = 0.0001)
    graphics::mtext(bquote("Aggregate PERMANOVA: " ~ R^2 == .(sprintf("%.3f", st$R2_total)) * "; " ~ p == .(p_label)),
                    side = 3, line = .85, cex = 12/12, font = 2)
    tag <- paste0("(", LETTERS[match(sc, names(scopes))], ")")
    graphics::mtext(tag, side = 3, line = 2.35, adj = 0, font = 2, cex = 18/12)
  }
  graphics::par(family = font_family, mar = c(0,0,0,0), cex = 1)
  graphics::plot.new()
  # One shared right-hand legend, with a dedicated panel to prevent overlap.
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  graphics::text(.055, .82, "Aggregate size:", adj = c(0, .5), font = 2, cex = 17/12)
  graphics::legend(.035, .77, legend = unname(AGG_FULL), col = unname(AGG_COLS),
    pch = 16, xjust = 0, yjust = 1, bty = "n", cex = 15/12,
    pt.cex = 1.4, x.intersp = .65, y.intersp = .92)
  graphics::text(.055, .43, "Reactor depths:", adj = c(0, .5), font = 2, cex = 17/12)
  graphics::legend(.035, .38, legend = c("Top (4.5 m)", "Bottom (0.5 m)"),
    col = "black", pch = c(16,17), xjust = 0, yjust = 1, bty = "n",
    cex = 15/12, pt.cex = 1.4, x.intersp = .65, y.intersp = .92)
}

save_pcoa_device <- function(path, scope_names, format) {
  w <- 5.8 * length(scope_names) + 3.0; h <- 5.6
  font <- "Times New Roman"
  if (format == "png") {
    if (capabilities("cairo")) {
      grDevices::png(path, width = w, height = h, units = "in", res = FIGURE_DPI,
                     pointsize = 12, type = "cairo", bg = "white")
    } else if (.Platform$OS.type == "windows") {
      grDevices::windowsFonts(AGS_TNR = grDevices::windowsFont("Times New Roman"))
      font <- "AGS_TNR"
      grDevices::png(path, width = w, height = h, units = "in", res = FIGURE_DPI,
                     pointsize = 12, type = "windows", bg = "white")
    } else {
      font <- "serif"
      grDevices::png(path, width = w, height = h, units = "in", res = FIGURE_DPI,
                     pointsize = 12, bg = "white")
      warning("Cairo unavailable; PNG uses generic serif font.")
    }
  } else if (format == "pdf") {
    if (capabilities("cairo")) {
      grDevices::cairo_pdf(path, width = w, height = h, pointsize = 12,
                           family = font, bg = "white")
    } else {
      font <- "Times"
      grDevices::pdf(path, width = w, height = h, pointsize = 12,
                     family = font, bg = "white", useDingbats = FALSE)
      warning("Cairo unavailable; PDF uses standard Times font.")
    }
  } else stop("Unknown figure format")
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device), add = TRUE)
  draw_pcoa(scope_names, font)
  invisible(path)
}

# If graphics fail, retain the already-written supplementary workbook and CSVs.
# Do not falsely report a successful complete analysis.
plot_sets <- list(Fig_S4_PCoA_aggregate_comparisons = names(scopes))
if (SAVE_INDIVIDUAL_PCOA) for (sc in names(scopes))
  plot_sets[[paste0("PCoA_", sc)]] <- sc
for (stem in names(plot_sets)) {
  for (fmt in c("png", "pdf")) {
    path <- file.path(FIG_DIR, paste0(stem, ".", fmt))
    if (file.exists(path)) unlink(path)
    save_pcoa_device(path, plot_sets[[stem]], fmt)
    stopifnot(file.exists(path), file.info(path)$size > 0)
  }
  log_msg("Saved PCoA: ", stem)
}
writeLines(c(
  "Table S7. Pairwise differential abundance of individual metagenome-assembled genomes (MAGs) among aggregate-size fractions at the anaerobic and aerobic sampling times. DESeq2 Wald contrasts were fitted using a common parent-blocked model within each sampling group (Anaerobic Top, Anaerobic Bottom, Aerobic Combined). Positive log2 fold changes indicate higher normalized MAG read abundance in the numerator fraction. Approximate 95% Wald confidence intervals are unadjusted. Benjamini-Hochberg adjusted p-values are provided within individual contrasts and across all six contrasts within each sampling group. Only finite Wald p-values from tested MAGs are interpreted; eligible missing p-values were assigned 1 for the all-six adjustment. The table includes all MAGs, including those excluded by the prefilter. The mean normalized read count refers to all samples within the sampling group.",
  "Supplementary table. MAG-level aggregate-size associations summarized by genus. Each cell n/N reports the number of MAGs supported as having higher DESeq2-normalized abundance in the specified fraction than in all three others, divided by all detected MAGs of that genus in the sampling group. Counts were not pooled across parent samples. Parent-blocked Wald contrasts were combined using a directional intersection-union test; all eligible MAG-by-candidate hypotheses were adjusted together within each sampling group. The genus summaries are descriptive counts of individual MAGs, not genus-level differential abundance tests.",
  "Fig. S4. Bray-Curtis principal coordinates analysis of sample-relative mapped-read profiles for all MAGs at (A) anaerobic Top (4.5 m), (B) anaerobic Bottom (0.5 m) and (C) aerobic Top + Bottom (n = 3, 3 and 6 parent samples, respectively; four fractions per parent). Colors represent aggregate-size fractions; circles and triangles represent Top and Bottom, respectively. Each panel was ordinated independently. R2 denotes the proportion of total distance-based sums of squares attributed to aggregate-size fraction after adjustment for parent sample; displayed p-values are unadjusted omnibus permutation p-values. Permutations were restricted within parent samples. Axis percentages use positive eigenvalue inertia. The full statistical results, including multiplicity-adjusted p-values and partial R2, are provided in the supplementary workbook."
), file.path(OUT_DIR, "Figure_and_table_captions.txt"), useBytes = TRUE)

writeLines(paste("Completed successfully", Sys.time()), file.path(OUT_DIR, "ANALYSIS_COMPLETE.txt"))
log_msg("Finished. Outputs: ", OUT_DIR)
invisible(OUT_DIR)
}
run_aggregate_size_analysis(DATA_DIR, RESULTS_DIR, TABLE_EXPORT_FORMAT)
})
