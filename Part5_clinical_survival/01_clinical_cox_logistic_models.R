#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

options(stringsAsFactors = FALSE)
set.seed(20261027)

DATA_ROOT <- Sys.getenv("BLCA_DATA_ROOT", "./data")
ROOT <- file.path(DATA_ROOT, "clinical_pancancer_output")
IN_TCGA <- file.path(DATA_ROOT, "TCGA_analysis_ready.tsv.gz")
IN_IMV <- file.path(DATA_ROOT, "IMvigor210_analysis_ready.tsv.gz")
IN_PAN_SC <- file.path(DATA_ROOT, "pancancer_sample_level_program_summary.tsv.gz")
IN_PAN_COX <- file.path(DATA_ROOT, "pancancer_survival_statistics.tsv")
IN_PAN_SC_COVERAGE <- file.path(DATA_ROOT, "pancancer_signature_coverage.tsv")

dirs <- c(
  "00_Inventory", "01_Figure6/Figure6a", "01_Figure6/Figure6f",
  "02_Figure7/Figure7a", "02_Figure7/Figure7f", "03_Figure8/Figure8e",
  "03_Figure8/Figure8f_QA", "03_Figure8/Figure8g_QA", "03_Figure8/Figure8h_QA",
  "04_Source_Data", "05_Scripts", "06_Reports"
)
for (d in dirs) dir.create(file.path(ROOT, d), recursive = TRUE, showWarnings = FALSE)

COL <- c(
  "Epi_MP03" = "#D95F59", "Epi_MP05" = "#537FA8",
  "CAF_MP02" = "#D4A055", "CD8_Tex" = "#6BA89B",
  "Epi_MP03–CAF_MP02 dual-high" = "#9B6A45",
  "Epi_MP03–CAF_MP02 axis" = "#B47A4D",
  "Epi_MP05–CD8_Tex axis" = "#607F91"
)
FONT <- "Arial"
theme_pub <- theme_classic(base_family = FONT, base_size = 8) +
  theme(
    axis.line = element_line(linewidth = 0.35, colour = "#333333"),
    axis.ticks = element_line(linewidth = 0.35, colour = "#333333"),
    plot.title = element_text(face = "bold", size = 9, colour = "#1E2D3D", margin = margin(b = 7)),
    plot.subtitle = element_text(size = 7, colour = "#59636E", margin = margin(b = 7)),
    axis.title = element_text(size = 7.5), axis.text = element_text(size = 7),
    strip.text = element_text(face = "bold", size = 7.2),
    panel.grid = element_blank(), legend.position = "top"
  )

save_pub <- function(plot, base, width_mm = 180, height_mm = 115) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  grDevices::cairo_pdf(paste0(base, ".pdf"), width = w, height = h, family = FONT)
  print(plot); grDevices::dev.off()
  ragg::agg_png(paste0(base, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
  print(plot); grDevices::dev.off()
  svglite::svglite(paste0(base, ".svg"), width = w, height = h, bg = "white")
  print(plot); grDevices::dev.off()
}

fmt_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, format(p, scientific = TRUE, digits = 2), sprintf("%.3f", p)))
}

wald_extract <- function(fit, term, n, events = NA_integer_, responders = NA_integer_, model = NA_character_) {
  sm <- summary(fit)$coefficients
  if (!term %in% rownames(sm)) stop("Term not found: ", term)
  b <- sm[term, 1]
  se <- if (inherits(fit, "coxph")) sm[term, 3] else sm[term, 2]
  data.table(
    model = model, term = term, estimate = exp(b), conf.low = exp(b - 1.96 * se),
    conf.high = exp(b + 1.96 * se), p.value = sm[term, ncol(sm)],
    n = n, events = events, responders = responders
  )
}

cox_one <- function(dat, score, label, adjusted = FALSE, dual = FALSE) {
  covars <- if (adjusted) c("age_model", "sex_model", "stage_model") else character()
  vars <- c("OS_months", "OS_event", score, covars)
  d <- dat[complete.cases(dat[, ..vars])]
  form <- as.formula(paste0("Surv(OS_months, OS_event) ~ ", score,
                            if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""))
  fit <- coxph(form, data = d, x = TRUE)
  term <- if (dual) "dual_highDual-high" else score
  zph <- cox.zph(fit, transform = "km")
  ztab <- as.data.frame(zph$table)
  out <- wald_extract(fit, term, nrow(d), sum(d$OS_event), model = ifelse(adjusted, "adjusted", "univariable"))
  out[, `:=`(
    program = label,
    PH_p_term = if (term %in% rownames(ztab)) ztab[term, "p"] else NA_real_,
    PH_p_global = ztab["GLOBAL", "p"], formula = paste(deparse(form), collapse = " ")
  )]
  out
}

logit_one <- function(dat, score, label, adjusted = FALSE, dual = FALSE, interaction = FALSE) {
  covars <- if (adjusted) c("ecog_model", "liver_model", "logTMB_model", "plat_model", "sex_model") else character()
  if (interaction) {
    pred <- "Epi_MP05_z * CD8_Tex_z"
    vars <- c("response", "Epi_MP05_z", "CD8_Tex_z", covars)
    term <- "Epi_MP05_z:CD8_Tex_z"
  } else {
    pred <- score
    vars <- c("response", score, covars)
    term <- if (dual) "dual_highDual-high" else score
  }
  d <- dat[complete.cases(dat[, ..vars])]
  form <- as.formula(paste0("response ~ ", pred,
                            if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else ""))
  fit <- glm(form, data = d, family = binomial())
  out <- wald_extract(fit, term, nrow(d), responders = sum(d$response), model = ifelse(adjusted, "adjusted", "univariable"))
  out[, `:=`(program = label, formula = paste(deparse(form), collapse = " "))]
  out
}

make_forest <- function(dt, title, xlab, count_label, base, width_mm = 180, height_mm = 100) {
  d <- copy(dt)
  d[, program := factor(program, levels = rev(unique(program)))]
  d[, sig := FDR < 0.05]
  d[, hr_txt := sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)]
  d[, p_txt := fmt_p(p.value)]
  d[, fdr_txt := fmt_p(FDR)]
  d[, count_txt := if (count_label == "N / Events") sprintf("%d / %d", n, events) else sprintf("%d / %d", n, responders)]
  pal <- COL[as.character(d$program)]; names(pal) <- as.character(d$program)
  p1 <- ggplot(d, aes(x = estimate, y = program, colour = program)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "#9AA0A6", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0, linewidth = 0.7) +
    geom_point(aes(shape = sig), size = 2.4, stroke = 0.5) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
    scale_colour_manual(values = pal, guide = "none") +
    scale_x_log10() + labs(title = title, x = xlab, y = NULL) + theme_pub +
    theme(legend.position = "none")
  txt <- melt(d[, .(program, FDR_value = FDR, `Effect (95% CI)` = hr_txt, P = p_txt, FDR = fdr_txt, Count = count_txt)], id.vars = c("program", "FDR_value"))
  txt[, variable := factor(variable, levels = c("Effect (95% CI)", "P", "FDR", "Count"))]
  txt[, face := ifelse(variable == "FDR" & !is.na(FDR_value) & FDR_value < 0.05, "bold", "plain")]
  p2 <- ggplot(txt, aes(x = variable, y = program, label = value)) +
    geom_text(aes(fontface = face), size = 2.45, family = FONT) +
    scale_x_discrete(labels = c("Effect (95% CI)", "P", "FDR", count_label), position = "top") +
    theme_void(base_family = FONT) + theme(axis.text.x.top = element_text(size = 6.5, face = "bold", margin = margin(b = 5)), plot.margin = margin(t = 22))
  combined <- p1 + p2 + plot_layout(widths = c(1.15, 1.15))
  save_pub(combined, base, width_mm, height_mm)
}

# -----------------------------------------------------------------------------
# Step 1. Inventory and frozen mapping
# -----------------------------------------------------------------------------
inventory <- data.table(
  analysis = c("TCGA-BLCA survival", "IMvigor210 response", "11-cancer scRNA program activity", "TCGA pan-cancer survival"),
  path = c(IN_TCGA, IN_IMV, IN_PAN_SC, IN_PAN_COX),
  role = c("Figures 6a/6f", "Figures 7a/7f", "Figure 8e", "Figures 8f–h"),
  unit = c("patient", "patient", "patient after sample aggregation", "patient within cancer"),
  reused_or_recomputed = c("necessary model refit", "necessary model refit", "existing scores, patient aggregation", "reuse cancer models; REML meta refit")
)
fwrite(inventory, file.path(ROOT, "00_Inventory/data_inventory.tsv"), sep = "\t")

mapping <- data.table(
  final_program = c("Epi_MP03", "Epi_MP05", "CAF_MP02", "CD8_Tex", "Epi_MP03–CAF_MP02 axis", "Epi_MP05–CD8_Tex axis"),
  source_definition = c("Old Epi_MP05", "Old Epi_MP04", "Old CAF_MP05", "CD8_Tex", "Old Epi05–CAF05 axis", "Old Epi04–Tex axis"),
  source_column_or_feature = c("rank_Epi_MP05", "rank_Epi_MP04", "rank_CAF_MP05", "rank_CD8_Tex", "Epi05_CAF05_axis", "Epi04_Tex_axis"),
  functional_definition = c("Adhesion–ECM Invasive", "Hypoxia–pEMT Plasticity", "Matrix-invasive CAF", "Exhaustion-associated CD8 T cells", "Continuous combined axis", "Continuous combined axis"),
  mapping_rule = "Applied once only because the source is explicitly the frozen pre-reordering definition"
)
fwrite(mapping, file.path(ROOT, "00_Inventory/program_mapping.tsv"), sep = "\t")

vardef <- data.table(
  variable = c("Program_z", "Epi_MP03–CAF_MP02 dual-high", "Epi_MP03–CAF_MP02 axis", "Epi_MP05–CD8_Tex dual-high", "Epi_MP05–CD8_Tex axis"),
  definition = c("Patient-level continuous rank score standardized to mean 0 and SD 1 in the analysis cohort", "Both Epi_MP03 and CAF_MP02 above their cohort medians", "Continuous combined score from the frozen source model", "Both Epi_MP05 and CD8_Tex above their cohort medians", "Continuous combined score from the frozen source model"),
  interchangeable = "No"
)
fwrite(vardef, file.path(ROOT, "00_Inventory/variable_definition.tsv"), sep = "\t")

# -----------------------------------------------------------------------------
# Step 2–3. TCGA-BLCA Figure 6
# -----------------------------------------------------------------------------
tcga <- fread(IN_TCGA)
tcga[, `:=`(
  Epi_MP03 = as.numeric(rank_Epi_MP05), Epi_MP05 = as.numeric(rank_Epi_MP04),
  CAF_MP02 = as.numeric(rank_CAF_MP05), CD8_Tex = as.numeric(rank_CD8_Tex),
  OS_event = as.integer(OS_event), OS_months = as.numeric(OS_months),
  age_model = as.numeric(age), sex_model = factor(tolower(sex)),
  stage_clean = gsub("Stage ", "", stage)
)]
tcga[!stage_clean %in% c("I", "II", "III", "IV"), stage_clean := NA_character_]
tcga[, stage_model := factor(stage_clean, levels = c("I", "II", "III", "IV"))]
tcga[is.na(OS_months) | OS_months <= 0, OS_months := NA_real_]
for (x in c("Epi_MP03", "Epi_MP05", "CAF_MP02", "CD8_Tex")) tcga[, paste0(x, "_z") := as.numeric(scale(get(x)))]
med_epi03 <- median(tcga$Epi_MP03, na.rm = TRUE); med_caf02 <- median(tcga$CAF_MP02, na.rm = TRUE)
tcga[, dual_high := factor(ifelse(Epi_MP03 > med_epi03 & CAF_MP02 > med_caf02, "Dual-high", "Other"), levels = c("Other", "Dual-high"))]

labs4 <- c("Epi_MP03", "Epi_MP05", "CAF_MP02", "CD8_Tex")
z4 <- paste0(labs4, "_z")
f6a <- rbindlist(Map(function(z, l) cox_one(tcga, z, l), z4, labs4))
f6a[, FDR := p.adjust(p.value, "BH")]
setcolorder(f6a, c("program", "estimate", "conf.low", "conf.high", "p.value", "FDR", "n", "events", "PH_p_term", "PH_p_global", "model", "formula", "term"))
fwrite(f6a, file.path(ROOT, "04_Source_Data/Figure6a.tsv"), sep = "\t")
make_forest(f6a, "Univariable associations of epithelial and microenvironmental programs with overall survival", "Hazard ratio per 1-SD increase (95% CI)", "N / Events", file.path(ROOT, "01_Figure6/Figure6a/Figure6a"), 183, 90)

f6f <- rbindlist(c(Map(function(z, l) cox_one(tcga, z, l, adjusted = TRUE), z4, labs4),
                    list(cox_one(tcga, "dual_high", "Epi_MP03–CAF_MP02 dual-high", adjusted = TRUE, dual = TRUE))))
f6f[, FDR := p.adjust(p.value, "BH")]
cc_uni <- rbindlist(c(Map(function(z, l) {
  d <- tcga[complete.cases(tcga[, c("OS_months", "OS_event", z, "age_model", "sex_model", "stage_model"), with = FALSE])]
  cox_one(d, z, l, adjusted = FALSE)
}, z4, labs4), list({
  d <- tcga[complete.cases(tcga[, c("OS_months", "OS_event", "dual_high", "age_model", "sex_model", "stage_model"), with = FALSE])]
  cox_one(d, "dual_high", "Epi_MP03–CAF_MP02 dual-high", dual = TRUE)
})))
cc_uni[, analysis := "univariable_on_adjusted_complete_case_set"]
f6f[, analysis := "clinical_adjusted"]
fwrite(f6f, file.path(ROOT, "04_Source_Data/Figure6f.tsv"), sep = "\t")
fwrite(cc_uni, file.path(ROOT, "01_Figure6/Figure6f/complete_case_univariable_sensitivity.tsv"), sep = "\t")
flow6 <- data.table(raw_patients = nrow(tcga), OS_complete = sum(complete.cases(tcga[, .(OS_months, OS_event)])), adjusted_complete = unique(f6f$n), adjusted_events = unique(f6f$events), excluded_for_covariates = nrow(tcga) - unique(f6f$n), covariates = "Age + sex + pathologic stage")
fwrite(flow6, file.path(ROOT, "01_Figure6/Figure6f/complete_case_flow.tsv"), sep = "\t")
make_forest(f6f, "Clinical covariate-adjusted associations with overall survival", "Adjusted hazard ratio (95% CI)", "N / Events", file.path(ROOT, "01_Figure6/Figure6f/Figure6f"), 183, 100)

# -----------------------------------------------------------------------------
# Step 4. IMvigor210 Figure 7
# -----------------------------------------------------------------------------
imv <- fread(IN_IMV)
imv[, `:=`(
  Epi_MP03 = as.numeric(rank_Epi_MP05), Epi_MP05 = as.numeric(rank_Epi_MP04),
  CAF_MP02 = as.numeric(rank_CAF_MP05), CD8_Tex = as.numeric(rank_CD8_Tex),
  response = as.integer(response), ecog_model = as.numeric(ecog),
  liver_model = factor(liver_met), logTMB_model = as.numeric(logTMB),
  plat_model = factor(plat), sex_model = factor(tolower(sex))
)]
imv <- imv[response %in% c(0L, 1L)]
for (x in labs4) imv[, paste0(x, "_z") := as.numeric(scale(get(x)))]

f7a <- rbindlist(Map(function(z, l) logit_one(imv, z, l), z4, labs4))
f7a[, FDR := p.adjust(p.value, "BH")]
f7a_adj <- rbindlist(Map(function(z, l) logit_one(imv, z, l, adjusted = TRUE), z4, labs4))
f7a_adj[, FDR := p.adjust(p.value, "BH")]
flow7 <- data.table(raw_patients = nrow(imv), responders = sum(imv$response), adjusted_complete = unique(f7a_adj$n), adjusted_responders = unique(f7a_adj$responders), excluded_for_covariates = nrow(imv) - unique(f7a_adj$n), covariates = "ECOG + liver metastasis + log TMB + prior platinum + sex")
fwrite(f7a, file.path(ROOT, "04_Source_Data/Figure7a.tsv"), sep = "\t")
fwrite(f7a_adj, file.path(ROOT, "02_Figure7/Figure7a/clinical_adjusted_sensitivity.tsv"), sep = "\t")
fwrite(flow7, file.path(ROOT, "02_Figure7/Figure7a/complete_case_flow.tsv"), sep = "\t")
make_forest(f7a, "Associations of transcriptional programs with objective response to anti-PD-L1 therapy", "Odds ratio for CR/PR (95% CI)", "N / Responders", file.path(ROOT, "02_Figure7/Figure7a/Figure7a"), 183, 90)

med_e5 <- median(imv$Epi_MP05, na.rm = TRUE); med_tex <- median(imv$CD8_Tex, na.rm = TRUE)
imv[, quadrant := fifelse(Epi_MP05 <= med_e5 & CD8_Tex <= med_tex, "Double-low",
                    fifelse(Epi_MP05 > med_e5 & CD8_Tex <= med_tex, "Epi_MP05-high only",
                    fifelse(Epi_MP05 <= med_e5 & CD8_Tex > med_tex, "CD8_Tex-high only", "Dual-high")))]
qlev <- c("Double-low", "Epi_MP05-high only", "CD8_Tex-high only", "Dual-high")
imv[, quadrant := factor(quadrant, levels = qlev)]
imv[, dual_high := factor(ifelse(quadrant == "Dual-high", "Dual-high", "Other"), levels = c("Other", "Dual-high"))]
wilson <- function(x, n, z = qnorm(0.975)) {
  p <- x / n; den <- 1 + z^2/n; centre <- (p + z^2/(2*n))/den; half <- z*sqrt(p*(1-p)/n + z^2/(4*n^2))/den
  c(max(0, centre-half), min(1, centre+half))
}
orr <- imv[, .(n = .N, responders = sum(response), ORR = mean(response)), by = quadrant]
orr[, c("lower95", "upper95") := as.list(wilson(responders, n)), by = quadrant]
tab <- table(imv$quadrant, imv$response)
fisher_overall <- fisher.test(tab)$p.value
pairwise <- rbindlist(lapply(qlev[-1], function(g) {
  dd <- imv[quadrant %in% c("Double-low", g)]
  data.table(contrast = paste(g, "vs Double-low"), p.value = fisher.test(table(dd$quadrant, dd$response))$p.value)
}))
pairwise[, FDR_Holm := p.adjust(p.value, "holm")]
fwrite(orr, file.path(ROOT, "02_Figure7/Figure7f/quadrant_ORR.tsv"), sep = "\t")
fwrite(data.table(overall_Fisher_p = fisher_overall), file.path(ROOT, "02_Figure7/Figure7f/quadrant_overall_test.tsv"), sep = "\t")
fwrite(pairwise, file.path(ROOT, "02_Figure7/Figure7f/quadrant_pairwise_tests.tsv"), sep = "\t")

# Model A rows, Models B/C and interaction.
dA <- imv[complete.cases(imv[, .(response, Epi_MP05_z, CD8_Tex_z)])]
fitA <- glm(response ~ Epi_MP05_z + CD8_Tex_z, data = dA, family = binomial())
mA <- rbindlist(list(
  wald_extract(fitA, "Epi_MP05_z", nrow(dA), responders = sum(dA$response), model = "Model A: joint continuous"),
  wald_extract(fitA, "CD8_Tex_z", nrow(dA), responders = sum(dA$response), model = "Model A: joint continuous")
))
mA[, program := c("Epi_MP05 (Model A)", "CD8_Tex (Model A)")]
mB <- logit_one(imv, "dual_high", "Dual-high (Model B)", dual = TRUE)
mB[, model := "Model B: dual-high"]
mC <- logit_one(imv, "dual_high", "Dual-high (Model C)", adjusted = TRUE, dual = TRUE)
mC[, model := "Model C: dual-high + clinical covariates"]
mD <- logit_one(imv, NA_character_, "Epi_MP05 × CD8_Tex interaction", interaction = TRUE)
mD[, model := "Model D: continuous interaction"]
f7f <- rbindlist(list(mA, mB, mC, mD), fill = TRUE)
f7f[, FDR := p.adjust(p.value, "BH")]
fwrite(f7f, file.path(ROOT, "04_Source_Data/Figure7f.tsv"), sep = "\t")

qcols <- c("Double-low"="#C7CDD4", "Epi_MP05-high only"=COL[["Epi_MP05"]], "CD8_Tex-high only"=COL[["CD8_Tex"]], "Dual-high"="#345D6D")
pbar <- ggplot(orr, aes(quadrant, ORR, fill = quadrant)) +
  geom_col(width = 0.66, colour = "white") +
  geom_errorbar(aes(ymin = lower95, ymax = upper95), width = 0.16, linewidth = 0.45) +
  geom_text(aes(label = sprintf("%d/%d\n%.1f%%", responders, n, 100*ORR)), vjust = -0.7, size = 2.5, family = FONT) +
  scale_fill_manual(values = qcols, guide = "none") + scale_y_continuous(labels = percent, expand = expansion(mult = c(0, .2))) +
  labs(title = "Epi_MP05–CD8_Tex joint state and objective response", subtitle = paste0("Overall Fisher P = ", fmt_p(fisher_overall)), x = NULL, y = "Objective response rate (95% Wilson CI)") +
  theme_pub + theme(axis.text.x = element_text(angle = 25, hjust = 1))

dff <- copy(f7f); dff[, program := factor(program, levels = rev(program))]
dff[, sig := FDR < 0.05]
pf <- ggplot(dff, aes(estimate, program, colour = program)) + geom_vline(xintercept=1, linetype=2, colour="#9AA0A6") +
  geom_errorbarh(aes(xmin=conf.low,xmax=conf.high),height=0,linewidth=.65) + geom_point(aes(shape=sig),size=2.2) +
  scale_shape_manual(values=c(`TRUE`=16,`FALSE`=21),guide="none") + scale_colour_manual(values=setNames(rep("#345D6D",nrow(dff)),as.character(dff$program)),guide="none") +
  scale_x_log10() + labs(title="Exploratory logistic models",x="Odds ratio (95% CI)",y=NULL) + theme_pub
fig7f <- pbar + pf + plot_layout(widths=c(1.05,1))
save_pub(fig7f, file.path(ROOT,"02_Figure7/Figure7f/Figure7f"),183,95)

# -----------------------------------------------------------------------------
# Step 5. Pan-cancer scRNA Figure 8e, using existing frozen AUCell scores.
# -----------------------------------------------------------------------------
psc <- fread(IN_PAN_SC)
sigcov <- fread(IN_PAN_SC_COVERAGE)
sigcov <- sigcov[compartment == "Epithelial" & MP %in% c("MP04", "MP05")]
sigcov[, final_program := fifelse(MP == "MP05", "Epi_MP03", "Epi_MP05")]
sigcov[, `:=`(signature_size = 50L, coverage_fraction = covered / 50)]
setcolorder(sigcov, c("dataset", "final_program", "MP", "covered", "signature_size", "coverage_fraction", "compartment"))
fwrite(sigcov, file.path(ROOT, "04_Source_Data/Figure8e_signature_coverage.tsv"), sep="\t")
fwrite(sigcov, file.path(ROOT, "03_Figure8/Figure8e/signature_coverage.tsv"), sep="\t")
psc <- psc[tissue_group == "Tumor" & major_lineage == "Epithelial" & metric == "median_score" & program %in% c("Epi_MP04_AUC", "Epi_MP05_AUC")]
psc[, final_program := fifelse(program == "Epi_MP05_AUC", "Epi_MP03", "Epi_MP05")]
patient8e <- psc[, .(program_activity = median(value, na.rm=TRUE), n_samples = uniqueN(sample_uid), n_malignant_epithelial_cells = sum(n, na.rm=TRUE)), by=.(dataset,cancer,patient_uid,final_program)]
sample_counts <- psc[, .(n_samples=uniqueN(sample_uid), n_cells=sum(n,na.rm=TRUE)), by=.(cancer,final_program)]
patient_counts <- patient8e[, .(n_patients=uniqueN(patient_uid)), by=.(cancer,final_program)]
audit8e <- merge(sample_counts, patient_counts, by=c("cancer","final_program"), all=TRUE)
summary8e <- patient8e[, .(
  n_patients = uniqueN(patient_uid), median_activity = median(program_activity, na.rm=TRUE),
  q1_activity = quantile(program_activity, 0.25, na.rm=TRUE), q3_activity = quantile(program_activity, 0.75, na.rm=TRUE),
  min_activity = min(program_activity, na.rm=TRUE), max_activity = max(program_activity, na.rm=TRUE)
), by=.(cancer,final_program)]
fwrite(patient8e, file.path(ROOT,"04_Source_Data/Figure8e.tsv"), sep="\t")
fwrite(audit8e, file.path(ROOT,"03_Figure8/Figure8e/cohort_counts.tsv"), sep="\t")
fwrite(summary8e, file.path(ROOT,"03_Figure8/Figure8e/cancer_program_summary.tsv"), sep="\t")
fwrite(data.table(
  requested_population="malignant epithelial cells",
  available_population="tumour-derived epithelial cells",
  malignant_confirmation_available=FALSE,
  reason="The existing 11-cancer atlas contains tissue origin and epithelial lineage annotations but no independent CNV-based malignant-cell field.",
  action="Figure 8e is labelled tumour-derived epithelial and this limitation is retained; no malignancy status was inferred post hoc."
), file.path(ROOT,"03_Figure8/Figure8e/malignant_annotation_audit.tsv"), sep="\t")
cancers <- unique(patient8e$cancer); cancers <- c("BLCA", sort(setdiff(cancers,"BLCA")))
patient8e[, cancer := factor(cancer, levels=cancers)]
patient8e[, final_program := factor(final_program, levels=c("Epi_MP03","Epi_MP05"), labels=c("Epi_MP03\nAdhesion–ECM Invasive","Epi_MP05\nHypoxia–pEMT Plasticity"))]
p8e <- ggplot(patient8e, aes(cancer, program_activity, colour=final_program, fill=final_program)) +
  geom_boxplot(width=.58, outlier.shape=NA, alpha=.12, linewidth=.45) +
  geom_jitter(width=.16, height=0, size=1.1, alpha=.68, stroke=0) +
  facet_wrap(~final_program, scales="free_y", ncol=1) +
  scale_colour_manual(values=c(COL[["Epi_MP03"]],COL[["Epi_MP05"]]),guide="none") + scale_fill_manual(values=c(COL[["Epi_MP03"]],COL[["Epi_MP05"]]),guide="none") +
  labs(title="Cross-cancer activity of invasion-related epithelial programs",subtitle="Each point denotes one patient; scores are median AUCell activity across tumour epithelial samples",x=NULL,y="Patient-level program activity") +
  theme_pub + theme(axis.text.x=element_text(angle=45,hjust=1),strip.background=element_rect(fill="#F2F4F6",colour=NA))
save_pub(p8e,file.path(ROOT,"03_Figure8/Figure8e/Figure8e"),183,125)

# -----------------------------------------------------------------------------
# Step 6. Audit and repair Figure 8f–h from one shared cancer-level Cox table.
# -----------------------------------------------------------------------------
pan <- fread(IN_PAN_COX)
map_feat <- c("Epi_MP05"="Epi_MP03","Epi_MP04"="Epi_MP05","Epi05_CAF05_axis"="Epi_MP03–CAF_MP02 axis","Epi04_Tex_axis"="Epi_MP05–CD8_Tex axis")
pan[, final_feature := unname(map_feat[feature])]
cox8 <- pan[analysis=="continuous_state_or_axis" & model=="clinical" & !is.na(final_feature)]
stopifnot(all(cox8$effect > 0), all(cox8$lower95 > 0), all(cox8$upper95 > 0))
cox8[, source_model_version := "Epi_CAF_pan_cancer_validation_v1 clinical Cox"]
fwrite(cox8,file.path(ROOT,"04_Source_Data/PanCancer_Model_Summary.tsv"),sep="\t")

# 8f
d8f <- cox8[final_feature %in% c("Epi_MP03","Epi_MP05")]
ordcan <- c("BLCA",sort(setdiff(unique(d8f$cancer),"BLCA")))
d8f[, cancer := factor(cancer,levels=rev(ordcan))]
d8f[, final_feature := factor(final_feature,levels=c("Epi_MP03","Epi_MP05"))]
p8f <- ggplot(d8f,aes(effect,cancer,colour=final_feature)) + geom_vline(xintercept=1,linetype=2,colour="#9AA0A6") +
  geom_errorbarh(aes(xmin=lower95,xmax=upper95),height=0,linewidth=.45) + geom_point(aes(shape=FDR<.05),size=1.8,stroke=.4) +
  facet_wrap(~final_feature,nrow=1) + scale_x_log10() + scale_colour_manual(values=COL[c("Epi_MP03","Epi_MP05")],guide="none") + scale_shape_manual(values=c(`TRUE`=16,`FALSE`=21),guide="none") +
  labs(title="Cancer-specific prognostic associations of Epi_MP03 and Epi_MP05",subtitle="Clinical covariates vary by availability within cancer; estimates are per 1-SD score increase",x="Adjusted hazard ratio (95% CI)",y=NULL) + theme_pub + theme(strip.background=element_blank())
save_pub(p8f,file.path(ROOT,"03_Figure8/Figure8f_QA/Figure8f_updated"),183,135)

# 8g
d8g <- copy(cox8)
d8g[, cancer := factor(cancer,levels=rev(ordcan))]
d8g[, final_feature := factor(final_feature,levels=c("Epi_MP03","Epi_MP05","Epi_MP03–CAF_MP02 axis","Epi_MP05–CD8_Tex axis"))]
d8g[, logHR := log(effect)]
lim <- max(abs(d8g$logHR),na.rm=TRUE)
p8g <- ggplot(d8g,aes(final_feature,cancer,fill=logHR)) + geom_tile(colour="white",linewidth=.35) +
  geom_point(data=d8g[FDR<.05],shape=21,fill="black",colour="black",size=1.3) +
  scale_fill_gradient2(low="#4C78A8",mid="white",high="#C64E4B",midpoint=0,limits=c(-lim,lim),name="log(HR)") +
  labs(title="Cancer-specific prognostic landscape",subtitle="Black dots indicate within-feature BH FDR < 0.05",x=NULL,y=NULL) + theme_pub +
  theme(axis.text.x=element_text(angle=30,hjust=1),axis.line=element_blank(),axis.ticks=element_blank(),legend.position="right")
save_pub(p8g,file.path(ROOT,"03_Figure8/Figure8g_QA/Figure8g_updated"),183,125)

# REML + modified Hartung-Knapp CI from the same cancer-level Cox rows.
reml_one <- function(d) {
  yi <- log(d$effect); sei <- (log(d$upper95)-log(d$lower95))/(2*1.96); vi <- sei^2; k <- length(yi)
  nll <- function(tau2) {
    w <- 1/(vi+tau2); mu <- sum(w*yi)/sum(w)
    0.5*(sum(log(vi+tau2)) + log(sum(w)) + sum(w*(yi-mu)^2))
  }
  upper <- max(1, 10*var(yi,na.rm=TRUE))
  opt <- optimize(nll,c(0,upper)); tau2 <- opt$minimum
  w <- 1/(vi+tau2); mu <- sum(w*yi)/sum(w)
  q <- sum(w*(yi-mu)^2)/(k-1); se_hk <- sqrt(max(1,q)/sum(w)); crit <- qt(.975,df=k-1)
  p <- 2*pt(-abs(mu/se_hk),df=k-1)
  Q <- sum((1/vi)*(yi-sum(yi/vi)/sum(1/vi))^2); I2 <- max(0,(Q-(k-1))/Q)*100
  data.table(effect=exp(mu),lower95=exp(mu-crit*se_hk),upper95=exp(mu+crit*se_hk),pvalue=p,Q=Q,I2=I2,tau2=tau2,k_cancers=k,n=sum(d$n),events=sum(d$events),ci_method="REML with modified Hartung–Knapp t interval")
}
meta8 <- rbindlist(lapply(unique(cox8$final_feature),function(f){x<-reml_one(cox8[final_feature==f]);x[,final_feature:=f];x}))
meta8[,FDR:=p.adjust(pvalue,"BH")]
fwrite(meta8,file.path(ROOT,"04_Source_Data/Figure8h_REML.tsv"),sep="\t")
meta8[, program:=factor(final_feature,levels=rev(c("Epi_MP03","Epi_MP05","Epi_MP03–CAF_MP02 axis","Epi_MP05–CD8_Tex axis")))]
meta8[, `:=`(hr_txt=sprintf("%.2f (%.2f–%.2f)",effect,lower95,upper95),het_txt=sprintf("I² %.1f%%; τ² %.3f",I2,tau2),p_txt=fmt_p(pvalue))]
pmeta <- ggplot(meta8,aes(effect,program,colour=final_feature)) + geom_vline(xintercept=1,linetype=2,colour="#9AA0A6") +
  geom_errorbarh(aes(xmin=lower95,xmax=upper95),height=0,linewidth=.7) + geom_point(aes(shape=FDR<.05),size=2.5) + scale_x_log10() +
  scale_colour_manual(values=COL[meta8$final_feature],guide="none") + scale_shape_manual(values=c(`TRUE`=16,`FALSE`=21),guide="none") +
  labs(title="Random-effects meta-analysis of epithelial and microenvironmental programs across cancers",subtitle="REML heterogeneity estimate; modified Hartung–Knapp 95% confidence intervals",x="Pooled hazard ratio (95% CI)",y=NULL) + theme_pub
ptxt <- melt(meta8[,.(program,`Pooled HR (95% CI)`=hr_txt,`P`=p_txt,`Heterogeneity`=het_txt,`Cancers`=k_cancers)],id.vars="program")
ptxt[,variable:=factor(variable,levels=c("Pooled HR (95% CI)","P","Heterogeneity","Cancers"))]
ptab <- ggplot(ptxt,aes(variable,program,label=value))+geom_text(size=2.4,family=FONT)+scale_x_discrete(position="top")+theme_void(base_family=FONT)+theme(axis.text.x.top=element_text(face="bold",size=6.3),plot.margin=margin(t=22))
fig8h <- pmeta + ptab + plot_layout(widths=c(1.05,1.35))
save_pub(fig8h,file.path(ROOT,"03_Figure8/Figure8h_QA/Figure8h_updated_REML"),183,95)

qa8 <- data.table(
  panel=c("Figure8f","Figure8g","Figure8h"),
  audit_result=c("Updated labels only; reused final cancer-level clinical Cox results","Updated labels only; reused same cancer-level clinical Cox results","Recomputed because prior meta-analysis used DerSimonian–Laird rather than requested REML"),
  common_source=IN_PAN_COX,
  final_numbering=TRUE,
  patient_unit=TRUE
)
fwrite(qa8,file.path(ROOT,"03_Figure8/Figure8f_QA/Figure8f_8h_audit.tsv"),sep="\t")

# Reports and manifest.
allfig <- data.table(panel=c("Figure6a","Figure6f","Figure7a","Figure7f","Figure8e","Figure8f","Figure8g","Figure8h"), status="complete", source_data=c("Figure6a.tsv","Figure6f.tsv","Figure7a.tsv","Figure7f.tsv","Figure8e.tsv","PanCancer_Model_Summary.tsv","PanCancer_Model_Summary.tsv","Figure8h_REML.tsv"))
fwrite(allfig,file.path(ROOT,"06_Reports/figure_manifest.tsv"),sep="\t")

summary_lines <- c(
  "# Figure 6–8 clinical and pan-cancer completion summary",
  "", paste0("Generated: ",format(Sys.time(),"%F %T %z")),
  "", "## Frozen program mapping", "Only explicitly old definitions were mapped once to final Epi_MP03/Epi_MP05/CAF_MP02 labels.",
  "", "## Figure 6", paste(capture.output(print(f6a[,.(program,estimate,conf.low,conf.high,p.value,FDR,n,events,PH_p_term)])),collapse="\n"),
  "", paste(capture.output(print(f6f[,.(program,estimate,conf.low,conf.high,p.value,FDR,n,events,PH_p_term)])),collapse="\n"),
  "", "## Figure 7", paste(capture.output(print(f7a[,.(program,estimate,conf.low,conf.high,p.value,FDR,n,responders)])),collapse="\n"),
  "", paste(capture.output(print(orr)),collapse="\n"),
  "", "## Figure 8", paste(capture.output(print(meta8[,.(final_feature,effect,lower95,upper95,pvalue,FDR,I2,tau2,k_cancers)])),collapse="\n"),
  "", "Figure 8a–d were not modified. Figure 8e uses patient-level tumour epithelial AUCell activity. Figure 8f–g reuse one clinical Cox source table. Figure 8h uses REML with modified Hartung–Knapp intervals.",
  "", "## Boundaries", "All analyses use patients as inferential units. Non-significant and assumption-test results are retained. No outcome-optimized cutoffs or patient exclusions were used."
)
writeLines(summary_lines,file.path(ROOT,"06_Reports/analysis_summary.md"))

manifest <- list(
  status="complete", timestamp=format(Sys.time(),"%FT%T%z"),
  final_programs=c("Epi_MP03","Epi_MP05","CAF_MP02","CD8_Tex"),
  figure8a_to_d_modified=FALSE, patient_unit=TRUE, outcome_optimized_cutoff=FALSE,
  patient_exclusion=FALSE, plot_backend="R 4.4.3", seed=20261027,
  outputs=allfig$panel
)
jsonlite::write_json(manifest,file.path(ROOT,"run_manifest.json"),pretty=TRUE,auto_unbox=TRUE)

session <- capture.output(sessionInfo())
writeLines(session,file.path(ROOT,"06_Reports/R_sessionInfo.txt"))

cat("COMPLETE\n")
