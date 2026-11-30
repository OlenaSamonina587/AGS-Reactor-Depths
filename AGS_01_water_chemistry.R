# 01_water_chemistry.R
# Analyzes reactor water chemistry, calculates unpaired pointwise Welch tests for Top (4.5 m) vs Bottom (0.5 m), and exports the five-panel concentration figure and final supplementary table.

DATA_DIR <- normalizePath(Sys.getenv("AGS_DATA_DIR", unset = "."), winslash = "/", mustWork = TRUE)
RESULTS_DIR <- file.path(DATA_DIR, "results")
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("readxl", "ggplot2", "cowplot", "openxlsx")
missing_packages <- required_packages[!vapply(required_packages,
  requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install missing packages first: ", paste(missing_packages, collapse = ", "))
}
library(readxl)
library(ggplot2)
library(cowplot)
library(openxlsx)

font_family <- "Times New Roman"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(`Times New Roman` = grDevices::windowsFont("Times New Roman"))
}
previous_figure_width <- 14
legend_width_inches <- previous_figure_width * 0.34
figure_width <- 15.5
panel_left_margin <- 24
previous_figure_height <- 15.2
previous_row_weights <- c(0.22, 1, 1, 1, 1, 1.12)
previous_row_heights <- previous_figure_height * previous_row_weights / sum(previous_row_weights)
panel_height_multiplier <- 1.20
figure_row_heights <- c(previous_row_heights[1],
  previous_row_heights[-1] * panel_height_multiplier)
figure_row_heights[2] <- figure_row_heights[2] - 26 / 72
figure_height <- sum(figure_row_heights)

input_file <- file.path(DATA_DIR, "water_chemistry_clean.xlsx")
output_dir <- file.path(RESULTS_DIR, "water_chemistry")
sheet_name <- "layers"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

V_reactor_m3 <- 12000
V_influent_m3 <- 3033
exchange <- V_influent_m3 / V_reactor_m3
cycle_end <- 420
plot_end <- 400
influent_plot_x <- -5
plot_start <- -12
final_time <- 390
anaerobic_times <- c(40, 70)
sampling_times <- c(40, 70, 105, 140, 220, 290, 360, 390)
alpha <- 0.05
conf_level <- 0.95
phase_ends <- c(25, 80, 210, 380, 395)
phase_table <- data.frame(
  start = c(0, 25, 80, 210, 380), end = phase_ends,
  roman = c("I", "II", "III", "IV", "V"),
  phase = c("Feeding & effluent discharge", "Anaerobic", "Aerobic", "Anoxic", "Stripping"),
  stringsAsFactors = FALSE)
phase_table$mid <- (phase_table$start + phase_table$end) / 2
phase_at <- function(t) {
  ifelse(t < 25, "Feeding & effluent discharge",
    ifelse(t < 80, "Anaerobic", ifelse(t < 210, "Aerobic",
      ifelse(t < 380, "Anoxic", ifelse(t < 395, "Stripping", "Settling")))))
}

chem <- data.frame(
  key = c("COD", "P", "NH4", "NO2", "NO3"),
  compound = c("COD", "PO4-P", "NH4-N", "NO2-N", "NO3-N"),
  unit = c("mg/L", "mg P/L", "mg N/L", "mg N/L", "mg N/L"),
  load_unit = c("kg COD", "kg P", "kg N", "kg N", "kg N"),
  y_max = c(120, 20, 60, 1.2, 6),
  y_step = c(30, 5, 15, 0.3, 1.5), stringsAsFactors = FALSE)
axis_labels <- list(
  expression(bold(COD~","~mg~L^{-1})),
  expression(bold(PO[4]^"3-"*"–P,"~mg~P~L^{-1})),
  expression(bold(NH[4]^"+"*"–N,"~mg~N~L^{-1})),
  expression(bold(NO[2]^"-"*"–N,"~mg~N~L^{-1})),
  expression(bold(NO[3]^"-"*"–N,"~mg~N~L^{-1})))

raw <- as.data.frame(read_excel(input_file, sheet = sheet_name))
measurement_cols <- c(paste0(chem$key, "_top"), paste0(chem$key, "_bottom"))
needed <- c("Time", measurement_cols)
if (!all(needed %in% names(raw))) stop("Missing columns: ",
  paste(setdiff(needed, names(raw)), collapse = ", "))
for (nm in needed) {
  if (!is.numeric(raw[[nm]]) || any(!is.finite(raw[[nm]]))) {
    stop("Column ", nm, " contains missing, nonnumeric or nonfinite values. Check input.")
  }
}
if (any(as.matrix(raw[measurement_cols]) < 0)) stop("Negative concentration in input; inspect data.")
inf <- raw[raw$Time == 0, , drop = FALSE]
reactor <- raw[raw$Time != 0, , drop = FALSE]
if (nrow(inf) != 1L) stop("Expected one influent row at Time = 0.")
if (!setequal(unique(reactor$Time), sampling_times)) stop("Unexpected reactor sampling times.")
if (nrow(reactor) != 24L || any(table(reactor$Time) != 3L)) {
  stop("Expected three rows at each of eight reactor sampling times.")
}
for (k in chem$key) {
  if (!isTRUE(all.equal(inf[[paste0(k, "_top")]], inf[[paste0(k, "_bottom")]]))) {
    stop("Influent Top/Bottom duplicate columns disagree for ", k)
  }
}
stopifnot(2 * nrow(reactor) + nrow(inf) == 49)

welch <- function(bottom, top, conf = 0.95) {
  nb <- length(bottom); nt <- length(top)
  empty <- list(se = NA_real_, df = NA_real_, statistic = NA_real_,
    p = NA_real_, lower = NA_real_, upper = NA_real_, status = "Not testable")
  if (nb < 2 || nt < 2) { empty$status <- "Insufficient replicates"; return(empty) }
  a <- var(bottom) / nb; b <- var(top) / nt
  if (a + b == 0) {
    empty$status <- "Not testable: zero variance at both depths"
    return(empty)
  }
  fit <- tryCatch(
    stats::t.test(bottom, top, alternative = "two.sided", paired = FALSE,
                  var.equal = FALSE, conf.level = conf),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    empty$status <- paste("Not testable:", conditionMessage(fit))
    return(empty)
  }
  list(se = sqrt(a + b), df = unname(fit$parameter),
       statistic = unname(fit$statistic), p = fit$p.value,
       lower = unname(fit$conf.int[1]), upper = unname(fit$conf.int[2]),
       status = "Tested")
}
pct_change <- function(value, reference) {
  if (is.finite(reference) && reference != 0) 100 * (value - reference) / reference else NA_real_
}

rows <- list()
for (i in seq_len(nrow(chem))) {
  k <- chem$key[i]
  top_col <- paste0(k, "_top"); bot_col <- paste0(k, "_bottom")
  cin <- inf[[top_col]][1]
  nominal <- cin * exchange
  baseline_top <- mean(reactor[[top_col]][reactor$Time == anaerobic_times[1]])
  baseline_bottom <- mean(reactor[[bot_col]][reactor$Time == anaerobic_times[1]])
  baseline_equal <- (baseline_top + baseline_bottom) / 2
  for (t in sampling_times) {
    g <- reactor[reactor$Time == t, , drop = FALSE]
    top <- g[[top_col]]; bottom <- g[[bot_col]]
    mt <- mean(top); mb <- mean(bottom)
    wt <- welch(bottom, top, conf_level)
    anaerobic <- t %in% anaerobic_times
    second_anaerobic <- t == anaerobic_times[2]
    final <- t == final_time
    eq <- if (anaerobic) (mt + mb) / 2 else NA_real_
    rows[[length(rows) + 1L]] <- data.frame(
      Compound = chem$compound[i], Unit = chem$unit[i], Phase = phase_at(t), Time_min = t,
      n_Top = length(top), Mean_Top = mt, SD_Top = sd(top),
      n_Bottom = length(bottom), Mean_Bottom = mb, SD_Bottom = sd(bottom),
      Difference_Bottom_minus_Top = mb - mt,
      Welch_SE = wt$se, CI95_lower = wt$lower, CI95_upper = wt$upper,
      Welch_t = wt$statistic, Welch_df = wt$df, p_raw = wt$p,
      Test_status = wt$status,
      Reactor_volume_m3 = V_reactor_m3, Influent_volume_m3 = V_influent_m3,
      Exchange_ratio_pct = 100 * exchange, Influent_n = 1L, Influent_concentration = cin,
      Nominal_influent_load_kg = cin * V_influent_m3 / 1000,
      Load_unit = chem$load_unit[i], Nominal_influent_derived_concentration = nominal,
      Anaerobic_equal_depth_mean = eq,
      Anaerobic_Top_minus_nominal = if (anaerobic) mt - nominal else NA_real_,
      Anaerobic_Bottom_minus_nominal = if (anaerobic) mb - nominal else NA_real_,
      Anaerobic_equal_mean_minus_nominal = if (anaerobic) eq - nominal else NA_real_,
      Anaerobic_Top_deviation_pct = if (anaerobic) pct_change(mt, nominal) else NA_real_,
      Anaerobic_Bottom_deviation_pct = if (anaerobic) pct_change(mb, nominal) else NA_real_,
      Anaerobic_equal_mean_deviation_pct = if (anaerobic) pct_change(eq, nominal) else NA_real_,
      Anaerobic_Top_change_70_minus_40 = if (second_anaerobic) mt - baseline_top else NA_real_,
      Anaerobic_Bottom_change_70_minus_40 = if (second_anaerobic) mb - baseline_bottom else NA_real_,
      Anaerobic_equal_change_70_minus_40 = if (second_anaerobic) eq - baseline_equal else NA_real_,
      Anaerobic_Top_change_pct_70_vs_40 = if (second_anaerobic) pct_change(mt, baseline_top) else NA_real_,
      Anaerobic_Bottom_change_pct_70_vs_40 = if (second_anaerobic) pct_change(mb, baseline_bottom) else NA_real_,
      Anaerobic_equal_change_pct_70_vs_40 = if (second_anaerobic) pct_change(eq, baseline_equal) else NA_real_,
      Final_Top_minus_influent = if (final) mt - cin else NA_real_,
      Final_Bottom_minus_influent = if (final) mb - cin else NA_real_,
      Final_Top_apparent_reduction_pct = if (final) -pct_change(mt, cin) else NA_real_,
      Final_Bottom_apparent_reduction_pct = if (final) -pct_change(mb, cin) else NA_real_,
      Interpretation = paste(c(
        "Within-cycle depth comparison; pointwise unadjusted p-value and CI; no independent cycle replication.",
        "Nominal reference assumes representative influent concentration, complete retention of influent-derived mass, uniform distribution over working volume and zero residual concentration; not a validated mass balance.",
        if (anaerobic) "Equal-depth mean is descriptive, not volume-weighted; deviations are not reaction rates.",
        if (second_anaerobic) "70-minus-40 changes are descriptive, not inferential tests.",
        if (final) "390 min: final sampled stripping concentrations; depth-specific apparent reductions, not effluent removal efficiencies.",
        if (cin == 0) "Percentage relative to zero influent/reference is undefined.",
        if (anaerobic && baseline_top == 0 && second_anaerobic) "Percent change from zero anaerobic baseline is undefined.",
        if (wt$status != "Tested") wt$status), collapse = " "),
      stringsAsFactors = FALSE)
  }
}
results <- do.call(rbind, rows)
results$Significant_raw <- ifelse(is.na(results$p_raw), NA_character_,
  ifelse(results$p_raw < alpha, "Yes", "No"))
stat_fields <- c("Compound", "Unit", "Phase", "Time_min", "n_Top", "Mean_Top", "SD_Top",
  "n_Bottom", "Mean_Bottom", "SD_Bottom", "Difference_Bottom_minus_Top", "Welch_SE",
  "CI95_lower", "CI95_upper", "Welch_t", "Welch_df", "p_raw", "Significant_raw", "Test_status")
results <- results[, c(stat_fields, setdiff(names(results), stat_fields))]
stopifnot(nrow(results) == 40L,
  all(is.na(results$Anaerobic_equal_depth_mean[!results$Time_min %in% anaerobic_times])))
equal_fields <- grep("equal", names(results), value = TRUE)
stopifnot(all(vapply(results[!results$Time_min %in% anaerobic_times, equal_fields, drop = FALSE],
  function(x) all(is.na(x)), logical(1))))
excel_out <- file.path(output_dir, "Supplementary_water_chemistry_Welch.xlsx")
export_headers <- c(
  Compound = "Chemical compound",
  Unit = "Concentration unit",
  Phase = "Operational phase",
  Time_min = "Sampling time (minutes)",
  n_Top = "Top: number of samples",
  Mean_Top = "Top: mean concentration",
  SD_Top = "Top: standard deviation of concentration",
  n_Bottom = "Bottom: number of samples",
  Mean_Bottom = "Bottom: mean concentration",
  SD_Bottom = "Bottom: standard deviation of concentration",
  Difference_Bottom_minus_Top = "Mean difference (Bottom minus Top)",
  Welch_SE = "Standard error of mean difference",
  CI95_lower = "95% confidence interval: lower limit of mean difference",
  CI95_upper = "95% confidence interval: upper limit of mean difference",
  Welch_t = "Welch t-statistic (Bottom minus Top)",
  Welch_df = "Welch degrees of freedom",
  p_raw = "Welch p-value (unadjusted, two-sided)",
  Significant_raw = "Pointwise significant (p < 0.05)?",
  Test_status = "Statistical test status",
  Reactor_volume_m3 = "Reactor working volume (cubic metres)",
  Influent_volume_m3 = "Influent volume per cycle (cubic metres)",
  Exchange_ratio_pct = "Volumetric exchange ratio (%)",
  Influent_n = "Number of influent samples",
  Influent_concentration = "Measured influent concentration",
  Nominal_influent_load_kg = "Nominal influent load (kilograms)",
  Load_unit = "Influent load unit",
  Nominal_influent_derived_concentration = "Nominal concentration (influent x exchange ratio)",
  Anaerobic_equal_depth_mean = "Anaerobic: equal-depth mean (50:50)",
  Anaerobic_Top_minus_nominal = "Anaerobic: Top minus nominal concentration",
  Anaerobic_Bottom_minus_nominal = "Anaerobic: Bottom minus nominal concentration",
  Anaerobic_equal_mean_minus_nominal = "Anaerobic: equal-depth mean minus nominal concentration",
  Anaerobic_Top_deviation_pct = "Anaerobic: Top deviation from nominal (%)",
  Anaerobic_Bottom_deviation_pct = "Anaerobic: Bottom deviation from nominal (%)",
  Anaerobic_equal_mean_deviation_pct = "Anaerobic: equal-depth mean deviation from nominal (%)",
  Anaerobic_Top_change_70_minus_40 = "Anaerobic: Top change (70 minus 40 minutes)",
  Anaerobic_Bottom_change_70_minus_40 = "Anaerobic: Bottom change (70 minus 40 minutes)",
  Anaerobic_equal_change_70_minus_40 = "Anaerobic: equal-depth mean change (70 minus 40 minutes)",
  Anaerobic_Top_change_pct_70_vs_40 = "Anaerobic: Top change from 40 to 70 minutes (%)",
  Anaerobic_Bottom_change_pct_70_vs_40 = "Anaerobic: Bottom change from 40 to 70 minutes (%)",
  Anaerobic_equal_change_pct_70_vs_40 = "Anaerobic: equal-depth mean change from 40 to 70 minutes (%)",
  Final_Top_minus_influent = "390 minutes: Top minus influent concentration",
  Final_Bottom_minus_influent = "390 minutes: Bottom minus influent concentration",
  Final_Top_apparent_reduction_pct = "390 minutes: Top apparent concentration reduction (%)",
  Final_Bottom_apparent_reduction_pct = "390 minutes: Bottom apparent concentration reduction (%)",
  Interpretation = "Interpretation and calculation assumptions"
)
stopifnot(setequal(names(export_headers), names(results)))
export_data <- results
names(export_data) <- unname(export_headers[names(results)])
stopifnot(!anyDuplicated(names(export_data)))

sheet <- "Water chemistry"
wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 11, fontColour = "#000000", fontName = font_family)
addWorksheet(wb, sheet, gridLines = TRUE)

mergeCells(wb, sheet, cols = 1:10, rows = 1)
writeData(wb, sheet, "Water chemistry: sampling-location comparisons and descriptive concentrations during the monitored operational cycle", startRow = 1, colNames = FALSE)
header_row <- 2L
writeData(wb, sheet, export_data, startRow = header_row, withFilter = FALSE, keepNA = FALSE)
body_rows <- header_row + seq_len(nrow(export_data))

addStyle(wb, sheet, createStyle(fontName = font_family, fontSize = 12,
  textDecoration = "bold", valign = "center", wrapText = TRUE),
  rows = 1, cols = 1:10, gridExpand = TRUE)
setRowHeights(wb, sheet, rows = 1, heights = 32)
addStyle(wb, sheet, createStyle(fontName = font_family, fontSize = 11,
  textDecoration = "bold", wrapText = TRUE, valign = "center", border = "Bottom"),
  rows = header_row, cols = seq_len(ncol(export_data)), gridExpand = TRUE)
setRowHeights(wb, sheet, rows = header_row, heights = 62)
addStyle(wb, sheet, createStyle(fontName = font_family, fontSize = 11, valign = "top"),
  rows = body_rows, cols = seq_len(ncol(export_data)), gridExpand = TRUE)

num_cols <- which(vapply(results, is.numeric, logical(1)))
addStyle(wb, sheet, createStyle(numFmt = "0.0000"), rows = body_rows, cols = num_cols, gridExpand = TRUE, stack = TRUE)
integer_cols <- match(c("Time_min", "n_Top", "n_Bottom", "Influent_n", "Reactor_volume_m3", "Influent_volume_m3"), names(results))
addStyle(wb, sheet, createStyle(numFmt = "0"), rows = body_rows, cols = integer_cols, gridExpand = TRUE, stack = TRUE)
addStyle(wb, sheet, createStyle(numFmt = "0.000E+00"), rows = body_rows, cols = match("p_raw", names(results)), gridExpand = TRUE, stack = TRUE)
pct_cols <- grep("_pct", names(results))
addStyle(wb, sheet, createStyle(numFmt = "0.000"), rows = body_rows, cols = pct_cols, gridExpand = TRUE, stack = TRUE)
interpretation_col <- match("Interpretation", names(results))
status_col <- match("Test_status", names(results))
addStyle(wb, sheet, createStyle(wrapText = TRUE, valign = "top"), rows = body_rows, cols = c(interpretation_col, status_col), gridExpand = TRUE, stack = TRUE)
setColWidths(wb, sheet, cols = seq_len(ncol(export_data)), widths = 24)
setColWidths(wb, sheet, cols = 1:4, widths = c(17, 15, 21, 15))
setColWidths(wb, sheet, cols = status_col, widths = 30)
setColWidths(wb, sheet, cols = interpretation_col, widths = 100)
setRowHeights(wb, sheet, rows = body_rows, heights = 120)
saveWorkbook(wb, excel_out, overwrite = TRUE)

col_top <- "#3779BE"
col_bottom <- "#D84C45"
phase_gray <- "#E8E8E8"
phase_line <- "#969696"
x_scale <- function() scale_x_continuous(limits = c(plot_start, plot_end),
  breaks = seq(0, plot_end, 50), expand = expansion(mult = 0))
base_theme <- theme_classic(base_size = 21, base_family = font_family) + theme(
  panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.55),
  axis.line = element_blank(), axis.ticks = element_line(colour = "black", linewidth = 1.0),
  axis.ticks.length = grid::unit(5, "pt"), axis.text = element_text(colour = "black", size = 16),
  axis.title.y = element_text(face = "bold", size = 18, margin = margin(r = 10)),
  axis.title.x = element_text(face = "bold", size = 18, margin = margin(t = 10)),
  plot.margin = margin(26, 8, 10, panel_left_margin), legend.position = "none")

make_panel <- function(i) {
  d <- results[results$Compound == chem$compound[i], , drop = FALSE]
  y_upper <- max(chem$y_max[i], d$Influent_concentration,
    d$Mean_Top + d$SD_Top, d$Mean_Bottom + d$SD_Bottom,
    d$Nominal_influent_derived_concentration) * 1.07
  y_lower <- -0.035 * chem$y_max[i]
  sig <- d[!is.na(d$p_raw) & d$p_raw < alpha, , drop = FALSE]
  sig$star_y <- rep(y_upper - 0.06 * (y_upper - y_lower), nrow(sig))
  p <- ggplot(d, aes(x = Time_min)) +
    geom_vline(xintercept = c(0, phase_ends), colour = phase_line, linetype = "dashed", linewidth = 1.0) +
    geom_hline(yintercept = d$Nominal_influent_derived_concentration[1],
      colour = "black", linetype = "dashed", linewidth = 1.15) +
    geom_line(aes(y = Mean_Top), colour = col_top, linewidth = 1.55) +
    geom_line(aes(y = Mean_Bottom), colour = col_bottom, linewidth = 1.55) +
    geom_errorbar(aes(ymin = Mean_Top - SD_Top, ymax = Mean_Top + SD_Top),
      colour = col_top, width = 6, linewidth = 1.1) +
    geom_errorbar(aes(ymin = Mean_Bottom - SD_Bottom, ymax = Mean_Bottom + SD_Bottom),
      colour = col_bottom, width = 6, linewidth = 1.1) +
    annotate("point", x = influent_plot_x, y = d$Influent_concentration[1], shape = 15,
      colour = "black", size = 5.2) +
    geom_text(data = sig, aes(x = Time_min, y = star_y), label = "*",
      inherit.aes = FALSE, colour = "black", size = 8.5, fontface = "bold",
      family = font_family, hjust = 0.5, vjust = 0.5) +
    x_scale() + scale_y_continuous(breaks = seq(0, chem$y_max[i], by = chem$y_step[i]),
      expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(y_lower, y_upper), clip = "on") +
    labs(x = if (i == nrow(chem)) "Time, min" else NULL,
      y = axis_labels[[i]]) + base_theme
  if (i != nrow(chem)) p <- p + theme(axis.text.x = element_blank(),
    axis.ticks.x = element_blank(), axis.title.x = element_blank())
  p
}
panels <- lapply(seq_len(nrow(chem)), make_panel)
panels[[1]] <- panels[[1]] + theme(plot.margin = margin(0, 8, 10, panel_left_margin))

header <- ggplot(phase_table) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1),
    fill = phase_gray, colour = "white", linewidth = 0.95) +
  geom_text(aes(x = mid, y = 0.5, label = roman), size = 7, fontface = "bold", family = font_family) +
  x_scale() + scale_y_continuous(limits = c(0, 1), expand = expansion(mult = 0)) +
  theme_void(base_family = font_family) + theme(plot.margin = margin(2, 8, 0, panel_left_margin))
aligned <- align_plots(plotlist = c(list(header), panels), align = "v", axis = "lr")
left <- plot_grid(plotlist = aligned, ncol = 1,
  rel_heights = figure_row_heights,
  labels = c("", paste0("(", LETTERS[seq_len(nrow(chem))], ")")),
  label_x = 0.006, label_y = 0.995, hjust = 0, vjust = 1,
  label_size = 24, label_fontfamily = font_family, label_fontface = "bold")

leg <- ggplot() +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(-0.90, 14.85), expand = expansion(mult = 0)) +
  theme_void(base_family = font_family) +
  theme(panel.border = element_rect(fill = NA, colour = "grey50", linewidth = 0.95),
        plot.margin = margin(2, 6, 2, 3))
add_text <- function(p, x, y, label, size = 5.7, bold = FALSE) {
  p + annotate("text", x = x, y = y, label = label, hjust = 0, vjust = 0.5,
    size = size, fontface = if (bold) "bold" else "plain", family = font_family)
}
leg <- add_text(leg, .055, 14.15, "Sampling locations:", 6.5, TRUE)
leg <- leg + annotate("segment", x = .065, xend = .20, y = 13.10, yend = 13.10,
  colour = col_top, linewidth = 1.55) +
  annotate("segment", x = .065, xend = .20, y = 12.10, yend = 12.10,
  colour = col_bottom, linewidth = 1.55) +
  annotate("point", x = .1325, y = 11.10, colour = "black", shape = 15, size = 5.2) +
  annotate("segment", x = .065, xend = .20, y = 9.85, yend = 9.85,
    colour = "black", linetype = "dashed", linewidth = 1.15)
leg <- add_text(leg, .23, 13.10, "Top (4.5 m)")
leg <- add_text(leg, .23, 12.10, "Bottom (0.5 m)")
leg <- add_text(leg, .23, 11.10, "Influent")
leg <- add_text(leg, .23, 9.85, "Nominal influent-derived\nconcentration", 5.4)
leg <- add_text(leg, .055, 8.35, "Cycle phases:", 6.5, TRUE)
phase_y <- c(7.25, 6.25, 5.25, 4.25, 3.25)
for (j in seq_len(nrow(phase_table))) {
  leg <- leg + annotate("rect", xmin = .065, xmax = .18,
    ymin = phase_y[j] - .36, ymax = phase_y[j] + .36, fill = phase_gray, colour = NA) +
    annotate("text", x = .1225, y = phase_y[j], label = phase_table$roman[j],
      fontface = "bold", size = 6, family = font_family)
  label <- if (j == 1) "Feeding & effluent discharge" else phase_table$phase[j]
  leg <- add_text(leg, .205, phase_y[j], label, 5.4)
}
leg <- add_text(leg, .055, 1.95, "Location-related comparison:", 6.5, TRUE)
leg <- leg + annotate("text", x = .1325, y = .85, label = "*",
  size = 8.5, fontface = "bold", family = font_family, colour = "black",
  hjust = 0.5, vjust = 0.5)
leg <- add_text(leg, .205, .85, "significant difference between", 5.4)
leg <- add_text(leg, .205, .25, "Top and Bottom at corresponding", 5.4)
leg <- leg + annotate("text", x = .205, y = -.35,
  label = 'paste("sampling time (", italic(p)<0.05, ")")', parse = TRUE,
  size = 5.4, hjust = 0, vjust = 0.5, family = font_family)
legend_height <- (6.1 * (14.85 - (-0.90)) / (14.85 - 0.15)) / figure_height
right <- plot_grid(leg, NULL, ncol = 1, rel_heights = c(legend_height, 1 - legend_height))
figure <- plot_grid(left, right, nrow = 1,
  rel_widths = c(figure_width - legend_width_inches, legend_width_inches))

png_out <- file.path(output_dir, "Water_chemistry_operational_cycle_Welch.png")
pdf_out <- file.path(output_dir, "Water_chemistry_operational_cycle_Welch.pdf")
ggsave(png_out, figure, width = figure_width, height = figure_height, units = "in", dpi = 600, bg = "white")
ggsave(pdf_out, figure, device = grDevices::cairo_pdf, family = font_family,
  width = figure_width, height = figure_height, units = "in", bg = "white")
if (interactive()) print(figure)
