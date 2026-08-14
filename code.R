library(data.table)
library(TwoSampleMR)
library(ieugwasr)
library(ggplot2)
library(dplyr)
library(forestplot)
library(grid)
library(gridExtra)
library(gtable)

inputFile <- "finngen_R10_E4_GRAVES_OPHT_STRICT.gz"
data <- fread(inputFile, header = TRUE, sep = "\t", data.table = FALSE)
p_threshold <- 5e-6
outTab <- data[data$pval < p_threshold, ]
write.csv(outTab, file = "exposure.pvalue.csv", row.names = FALSE)

raw <- fread("exposure.pvalue.csv", header = TRUE, data.table = FALSE)
exposure_dat <- format_data(
    raw,
    type = "exposure",
    snp_col = "rsids",
    beta_col = "beta",
    se_col = "sebeta",
    eaf_col = "af_alt",
    effect_allele_col = "alt",
    other_allele_col = "ref",
    pval_col = "pval"
)
exposure_dat_clean <- exposure_dat[complete.cases(exposure_dat), ]
exposure_dat_clumped <- clump_data(
    exposure_dat_clean,
    clump_kb = 10000,
    clump_r2 = 0.001,
    pop = "EUR"
)
write.csv(exposure_dat_clumped, file = "exposure_LD_clumped.csv", row.names = FALSE)

dat <- fread("exposure_LD_clumped.csv", header = TRUE, data.table = FALSE)
if (!"samplesize.exposure" %in% colnames(dat)) {
  dat$samplesize.exposure <- 412181
}
N <- dat[1, "samplesize.exposure"]
dat$R2 <- 2 * (dat$beta.exposure^2) * dat$eaf.exposure * (1 - dat$eaf.exposure)
dat$F <- (N - 2) * dat$R2 / (1 - dat$R2)
dat <- dat[is.finite(dat$F), ]
outTab <- dat[dat$F > 10, ]
write.csv(outTab, file = "exposure_F_filtered.csv", row.names = FALSE)
write.csv(dat, file = "exposure_F_calculated.csv", row.names = FALSE)

dep_ids <- c(
  "ieu-b-102",
  "ukb-d-F5_DEPRESSIO",
  "ebi-a-GCST005902",
  "ukb-b-12064",
  "ebi-a-GCST003769",
  "ebi-a-GCST90018833"
)
exposureName <- "TED"
outcomeName <- "Depression"

exposure_dat_base <- read_exposure_data(
  filename = "exposure_F_calculated.csv",
  sep = ",",
  snp_col = "SNP",
  beta_col = "beta.exposure",
  se_col = "se.exposure",
  effect_allele_col = "effect_allele.exposure",
  other_allele_col = "other_allele.exposure",
  eaf_col = "eaf.exposure",
  pval_col = "pval.exposure",
  samplesize_col = "samplesize.exposure",
  clump = FALSE
)

ted_full <- fread("finngen_R10_E4_GRAVES_OPHT_STRICT.gz",
                  header = TRUE, sep = "\t",
                  select = c("rsids", "alt", "ref", "af_alt", "beta", "sebeta", "pval"),
                  data.table = FALSE)
ted_full$SNP <- sapply(strsplit(ted_full$rsids, ";"), `[`, 1)

perform_full_mr <- function(dat_keep, output_dir, prefix) {
  if (nrow(dat_keep) < 3) return(FALSE)
  snp_df <- data.frame(SNP = dat_keep$SNP)
  write.csv(snp_df, file.path(output_dir, paste0(prefix, "_used_SNPs.csv")), row.names = FALSE)
  mr_res <- mr(dat_keep)
  mr_or <- generate_odds_ratios(mr_res)
  write.csv(mr_or, file.path(output_dir, paste0(prefix, "_MR_results.csv")), row.names = FALSE)
  heter <- mr_heterogeneity(dat_keep)
  write.csv(heter, file.path(output_dir, paste0(prefix, "_heterogeneity.csv")), row.names = FALSE)
  pleio <- mr_pleiotropy_test(dat_keep)
  write.csv(pleio, file.path(output_dir, paste0(prefix, "_pleiotropy.csv")), row.names = FALSE)
  loo <- mr_leaveoneout(dat_keep)
  write.csv(loo, file.path(output_dir, paste0(prefix, "_leaveoneout.csv")), row.names = FALSE)
  single <- mr_singlesnp(dat_keep)
  pdf(file.path(output_dir, paste0(prefix, "_scatter_plot.pdf")), width = 7.5, height = 7)
  print(mr_scatter_plot(mr_res, dat_keep))
  dev.off()
  pdf(file.path(output_dir, paste0(prefix, "_forest_plot.pdf")), width = 8, height = 6)
  print(mr_forest_plot(single))
  dev.off()
  pdf(file.path(output_dir, paste0(prefix, "_funnel_plot.pdf")), width = 7, height = 6)
  print(mr_funnel_plot(single))
  dev.off()
  pdf(file.path(output_dir, paste0(prefix, "_leaveoneout_plot.pdf")), width = 7, height = 6)
  print(mr_leaveoneout_plot(loo))
  dev.off()
  return(TRUE)
}

process_presso_iterative <- function(dat_keep, output_dir, prefix) {
  max_iter <- 10
  iter <- 0
  dat_current <- dat_keep
  while (iter < max_iter && nrow(dat_current) >= 5) {
    presso <- tryCatch({
      run_mr_presso(dat_current)
    }, error = function(e) {
      return(NULL)
    })
    if (is.null(presso)) {
      write.csv(data.frame(Note = "MR-PRESSO failed"),
                file.path(output_dir, paste0(prefix, "_MR-PRESSO_Global.csv")), row.names = FALSE)
      write.csv(data.frame(Note = "MR-PRESSO failed"),
                file.path(output_dir, paste0(prefix, "_MR-PRESSO_Outliers.csv")), row.names = FALSE)
      return(list(dat = dat_current, outlier_detected = FALSE))
    }
    global <- presso[[1]]$`MR-PRESSO results`$`Global Test`
    if (!is.null(global)) {
      write.csv(global, file.path(output_dir, paste0(prefix, "_MR-PRESSO_Global.csv")), row.names = FALSE)
    } else {
      write.csv(data.frame(Note = "Global test not available"),
                file.path(output_dir, paste0(prefix, "_MR-PRESSO_Global.csv")), row.names = FALSE)
    }
    outlier <- presso[[1]]$`MR-PRESSO results`$`Outlier Test`
    if (!is.null(outlier) && nrow(outlier) > 0) {
      if (any(rownames(outlier) %in% dat_current$SNP)) {
        outlier$SNP <- rownames(outlier)
      } else {
        outlier$SNP <- dat_current$SNP[1:nrow(outlier)]
      }
      outlier <- outlier[, c("SNP", setdiff(names(outlier), "SNP"))]
      write.csv(outlier, file.path(output_dir, paste0(prefix, "_MR-PRESSO_Outliers.csv")), row.names = FALSE)
      bad_snps <- outlier$SNP[outlier$Pvalue < 0.05]
      if (length(bad_snps) > 0) {
        dat_current <- subset(dat_current, !(SNP %in% bad_snps))
        iter <- iter + 1
        next
      } else {
        return(list(dat = dat_current, outlier_detected = FALSE))
      }
    } else {
      write.csv(data.frame(Note = "No outliers detected"),
                file.path(output_dir, paste0(prefix, "_MR-PRESSO_Outliers.csv")), row.names = FALSE)
      return(list(dat = dat_current, outlier_detected = FALSE))
    }
  }
  if (nrow(dat_current) < 5) {
    write.csv(data.frame(Note = "Insufficient SNPs (<5) after outlier removal"),
              file.path(output_dir, paste0(prefix, "_MR-PRESSO_Global.csv")), row.names = FALSE)
    write.csv(data.frame(Note = "Insufficient SNPs for outlier test"),
              file.path(output_dir, paste0(prefix, "_MR-PRESSO_Outliers.csv")), row.names = FALSE)
  }
  return(list(dat = dat_current, outlier_detected = TRUE))
}

run_analysis_for_id <- function(dep_id) {
  output_dir <- paste0("results_", dep_id)
  if (!dir.exists(output_dir)) dir.create(output_dir)
  exposure_dat <- exposure_dat_base
  outcome_dep <- tryCatch({
    extract_outcome_data(snps = exposure_dat$SNP, outcomes = dep_id, proxies = FALSE)
  }, error = function(e) {
    return(NULL)
  })
  if (is.null(outcome_dep) || nrow(outcome_dep) == 0) return()
  exposure_dat$exposure <- exposureName
  outcome_dep$outcome <- outcomeName
  dat_forward <- harmonise_data(exposure_dat, outcome_dep, action = 2)
  dat_forward_keep <- subset(dat_forward, mr_keep == TRUE)
  if (nrow(dat_forward_keep) == 0) return()
  res_forward <- process_presso_iterative(dat_forward_keep, output_dir, "forward")
  dat_forward_final <- res_forward$dat
  perform_full_mr(dat_forward_final, output_dir, "forward")
  dep_exposure <- tryCatch({
    extract_instruments(outcomes = dep_id, p1 = 5e-6, clump = TRUE, r2 = 0.001, kb = 10000)
  }, error = function(e) {
    return(NULL)
  })
  if (is.null(dep_exposure) || nrow(dep_exposure) == 0) return()
  ted_sub <- ted_full[ted_full$SNP %in% dep_exposure$SNP, ]
  if (nrow(ted_sub) == 0) return()
  ted_outcome <- format_data(ted_sub, type = "outcome",
                             snp_col = "SNP", beta_col = "beta", se_col = "sebeta",
                             eaf_col = "af_alt", effect_allele_col = "alt",
                             other_allele_col = "ref", pval_col = "pval")
  dep_exposure$exposure <- "Depression"
  ted_outcome$outcome <- "TED"
  dat_reverse <- harmonise_data(dep_exposure, ted_outcome, action = 2)
  dat_reverse_keep <- subset(dat_reverse, mr_keep == TRUE)
  if (nrow(dat_reverse_keep) == 0) return()
  res_reverse <- process_presso_iterative(dat_reverse_keep, output_dir, "reverse")
  dat_reverse_final <- res_reverse$dat
  perform_full_mr(dat_reverse_final, output_dir, "reverse")
  rm(outcome_dep, dat_forward, dat_forward_keep, dat_forward_final,
     dep_exposure, ted_sub, ted_outcome, dat_reverse, dat_reverse_keep, dat_reverse_final,
     res_forward, res_reverse, envir = .GlobalEnv)
  gc()
}

for (id in dep_ids) {
  run_analysis_for_id(id)
}

folders <- list.dirs(path = ".", recursive = FALSE)
folders <- folders[grepl("results_.*", folders)]
dt_all <- data.frame()
for (f in folders) {
  dep_id <- gsub("^./results_", "", f)
  if (dep_id == "") dep_id <- gsub("results_", "", f)
  mr_file <- file.path(f, "forward_MR_results.csv")
  if (!file.exists(mr_file)) next
  mr <- fread(mr_file, header = TRUE, data.table = FALSE)
  ivw <- mr[mr$method == "Inverse variance weighted", ]
  if (nrow(ivw) == 0) next
  het_file <- file.path(f, "forward_heterogeneity.csv")
  het_p <- NA
  if (file.exists(het_file)) {
    het <- fread(het_file, header = TRUE, data.table = FALSE)
    het_ivw <- het[het$method == "Inverse variance weighted", ]
    if (nrow(het_ivw) > 0) het_p <- het_ivw$Q_pval
  }
  egger_file <- file.path(f, "forward_pleiotropy.csv")
  egger_p <- NA
  if (file.exists(egger_file)) {
    egger <- fread(egger_file, header = TRUE, data.table = FALSE)
    if (nrow(egger) > 0) egger_p <- egger$pval[1]
  }
  presso_file <- file.path(f, "forward_MR-PRESSO_Global.csv")
  presso_p <- NA
  if (file.exists(presso_file)) {
    presso <- fread(presso_file, header = TRUE, data.table = FALSE)
    if (!("Note" %in% colnames(presso))) {
      presso_p <- presso$Pvalue[1]
    }
  }
  snp_file <- file.path(f, "forward_used_SNPs.csv")
  n_snp <- ivw$nsnp[1]
  if (file.exists(snp_file)) {
    snps <- fread(snp_file, header = TRUE, data.table = FALSE)
    n_snp <- nrow(snps)
  }
  beta <- ivw$b[1]
  se   <- ivw$se[1]
  pval <- ivw$pval[1]
  dt_all <- rbind(dt_all, data.frame(
    ID = dep_id,
    beta = beta,
    se = se,
    p = pval,
    n_snp = n_snp,
    het_p = het_p,
    egger_p = egger_p,
    presso_p = presso_p,
    stringsAsFactors = FALSE
  ))
}
dt_all <- dt_all %>%
  mutate(
    OR    = exp(beta),
    OR_lo = exp(beta - 1.96 * se),
    OR_hi = exp(beta + 1.96 * se)
  ) %>%
  arrange(OR)

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    sprintf("%.2e", p)
  } else {
    sprintf("%.4f", p)
  }
}
dt_all$p_fmt       <- sapply(dt_all$p, fmt_p)
dt_all$het_p_fmt   <- sapply(dt_all$het_p, fmt_p)
dt_all$egger_p_fmt <- sapply(dt_all$egger_p, fmt_p)
dt_all$presso_p_fmt<- sapply(dt_all$presso_p, fmt_p)

table_text <- rbind(
  c("Outcome ID", "SNPs", "OR (95% CI)", "P value", "Q", "Egger", "PRESSO"),
  cbind(
    dt_all$ID,
    dt_all$n_snp,
    sprintf("%.4f (%.4f–%.4f)", dt_all$OR, dt_all$OR_lo, dt_all$OR_hi),
    dt_all$p_fmt,
    dt_all$het_p_fmt,
    dt_all$egger_p_fmt,
    dt_all$presso_p_fmt
  )
)
mean  <- c(NA, dt_all$OR)
lower <- c(NA, dt_all$OR_lo)
upper <- c(NA, dt_all$OR_hi)
n_rows <- nrow(table_text)
hrzl_list <- list(
  "1" = gpar(lwd = 1.5, col = "#2C3E50"),
  "2" = gpar(lwd = 0.8, col = "#95A5A6"),
  "3" = gpar(lwd = 0.4, col = "#BDC3C7")
)
hrzl_list[[as.character(n_rows + 1)]] <- gpar(lwd = 1.5, col = "#2C3E50")
fp <- forestplot(
  labeltext = table_text,
  mean      = mean,
  lower     = lower,
  upper     = upper,
  zero      = 1,
  boxsize   = 0.35,
  lineheight = unit(10, "mm"),
  colgap    = unit(4, "mm"),
  lwd.zero  = 0.8,
  lwd.ci    = 1.2,
  lwd.xaxis = 0.5,
  hrzl_lines = hrzl_list,
  graphwidth = unit(0.22, "npc"),
  col = fpColors(
    box     = "#2C3E50",
    lines   = "#2C3E50",
    zero    = "#C0392B",
    summary = "#2C3E50",
    hrz_lines = "#7F8C8D"
  ),
  txt_gp = fpTxtGp(
    title   = gpar(fontface = "bold", cex = 1.15, col = "#2C3E50"),
    label   = gpar(cex = 0.92, fontfamily = "sans"),
    ticks   = gpar(cex = 0.85),
    xlab    = gpar(cex = 0.95),
    summary = gpar(fontface = "bold", cex = 0.95)
  ),
  xlab      = "Odds Ratio (95% CI)",
  title     = "Mendelian Randomization (Inverse-Variance Weighted)",
  graph.pos = 3,
  align     = c("l", "c", "l", "c", "c", "c", "c"),
  xticks    = c(0.95, 1.0, 1.05),
  xlog      = TRUE,
  clip      = c(0.94, 1.06),
  new_page  = FALSE,
  mar       = unit(c(10, 5, 10, 5), "mm")
)
fp <- fp_set_zebra_style(fp, "#F0F4F8")
plot_width  <- 12
plot_height <- max(5, n_rows * 0.45 + 2)
png("forestplot_forward.png", width = plot_width, height = plot_height, units = "in", res = 300)
print(fp)
dev.off()
pdf("forestplot_forward.pdf", width = plot_width, height = plot_height)
print(fp)
dev.off()

folders <- list.dirs(path = ".", recursive = FALSE)
folders <- folders[grepl("results_.*", folders)]
dt_all <- data.frame()
for (f in folders) {
  dep_id <- gsub("^./results_", "", f)
  if (dep_id == "") dep_id <- gsub("results_", "", f)
  mr_file <- file.path(f, "forward_MR_results.csv")
  if (!file.exists(mr_file)) next
  mr <- fread(mr_file, header = TRUE, data.table = FALSE)
  ivw <- mr[mr$method == "Inverse variance weighted", ]
  if (nrow(ivw) == 0) next
  het_file <- file.path(f, "forward_heterogeneity.csv")
  het_p <- NA
  if (file.exists(het_file)) {
    het <- fread(het_file, header = TRUE, data.table = FALSE)
    het_ivw <- het[het$method == "Inverse variance weighted", ]
    if (nrow(het_ivw) > 0) het_p <- het_ivw$Q_pval
  }
  egger_file <- file.path(f, "forward_pleiotropy.csv")
  egger_p <- NA
  if (file.exists(egger_file)) {
    egger <- fread(egger_file, header = TRUE, data.table = FALSE)
    if (nrow(egger) > 0) egger_p <- egger$pval[1]
  }
  presso_file <- file.path(f, "forward_MR-PRESSO_Global.csv")
  presso_p <- NA
  if (file.exists(presso_file)) {
    presso <- fread(presso_file, header = TRUE, data.table = FALSE)
    if (!("Note" %in% colnames(presso))) {
      presso_p <- presso$Pvalue[1]
    }
  }
  snp_file <- file.path(f, "forward_used_SNPs.csv")
  n_snp <- ivw$nsnp[1]
  if (file.exists(snp_file)) {
    snps <- fread(snp_file, header = TRUE, data.table = FALSE)
    n_snp <- nrow(snps)
  }
  pval <- ivw$pval[1]
  dt_all <- rbind(dt_all, data.frame(
    ID = dep_id,
    p = pval,
    n_snp = n_snp,
    het_p = het_p,
    egger_p = egger_p,
    presso_p = presso_p,
    stringsAsFactors = FALSE
  ))
}
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) {
    sprintf("%.2e", p)
  } else {
    sprintf("%.4f", p)
  }
}
dt_all <- dt_all %>%
  mutate(
    p_fmt     = sapply(p, fmt_p),
    het_fmt   = sapply(het_p, fmt_p),
    egger_fmt = sapply(egger_p, fmt_p),
    presso_fmt= sapply(presso_p, fmt_p)
  ) %>%
  arrange(p)
table_data <- dt_all %>%
  select(ID, n_snp, p_fmt, het_fmt, egger_fmt, presso_fmt) %>%
  rename(
    `Outcome ID` = ID,
    SNPs = n_snp,
    P = p_fmt,
    Q = het_fmt,
    Egger = egger_fmt,
    PRESSO = presso_fmt
  )
tg <- tableGrob(
  table_data,
  rows = NULL,
  theme = ttheme_minimal(
    core = list(
      fg_params = list(fontsize = 10, hjust = 0.5, x = 0.5, fontfamily = "sans"),
      bg_params = list(
        fill = rep(c("white", "#F0F8FF"), length.out = nrow(table_data)),
        alpha = 1
      )
    ),
    colhead = list(
      fg_params = list(
        fontsize = 11,
        fontface = "bold",
        hjust = 0.5,
        x = 0.5,
        fontfamily = "sans"
      ),
      bg_params = list(fill = "white", alpha = 1)
    )
  )
)
tg$widths <- unit(c(4, 2.3, 3, 3, 3, 3), "cm")
title <- textGrob(
  "Forward MR Results: Strict TED → Depression\nMendelian Randomization (IVW)",
  gp = gpar(fontsize = 14, fontface = "bold", hjust = 0.5)
)
footnote <- textGrob(
  "P values: IVW; Q: Cochran's Q heterogeneity; Egger: MR-Egger intercept; PRESSO: MR-PRESSO global",
  gp = gpar(fontsize = 8, fontface = "italic", hjust = 0.5)
)
combined <- grid.arrange(
  title,
  tg,
  footnote,
  ncol = 1,
  heights = unit.c(unit(1.5, "cm"), unit(1, "null"), unit(1.2, "cm"))
)
plot_height <- max(5, nrow(table_data) * 0.55 + 3)
png("forward_table.png", width = 10, height = plot_height, units = "in", res = 300)
grid.draw(combined)
dev.off()
pdf("forward_table.pdf", width = 10, height = plot_height)
grid.draw(combined)
dev.off()

folders <- list.dirs(path = ".", recursive = FALSE)
folders <- folders[grepl("results_.*", folders)]
dt_all <- data.frame()
for (f in folders) {
  dep_id <- gsub("^./results_", "", f)
  if (dep_id == "") dep_id <- gsub("results_", "", f)
  mr_file <- file.path(f, "reverse_MR_results.csv")
  if (!file.exists(mr_file)) next
  mr <- fread(mr_file, header = TRUE, data.table = FALSE)
  ivw <- mr[mr$method == "Inverse variance weighted", ]
  if (nrow(ivw) == 0) next
  het_file <- file.path(f, "reverse_heterogeneity.csv")
  het_p <- NA
  if (file.exists(het_file)) {
    het <- fread(het_file, header = TRUE, data.table = FALSE)
    het_ivw <- het[het$method == "Inverse variance weighted", ]
    if (nrow(het_ivw) > 0) het_p <- het_ivw$Q_pval
  }
  egger_file <- file.path(f, "reverse_pleiotropy.csv")
  egger_p <- NA
  if (file.exists(egger_file)) {
    egger <- fread(egger_file, header = TRUE, data.table = FALSE)
    if (nrow(egger) > 0) egger_p <- egger$pval[1]
  }
  presso_file <- file.path(f, "reverse_MR-PRESSO_Global.csv")
  presso_p <- NA
  if (file.exists(presso_file)) {
    presso <- fread(presso_file, header = TRUE, data.table = FALSE)
    if (!("Note" %in% colnames(presso))) {
      presso_p <- presso$Pvalue[1]
    }
  }
  snp_file <- file.path(f, "reverse_used_SNPs.csv")
  n_snp <- ivw$nsnp[1]
  if (file.exists(snp_file)) {
    snps <- fread(snp_file, header = TRUE, data.table = FALSE)
    n_snp <- nrow(snps)
  }
  dt_all <- rbind(dt_all, data.frame(
    ID = dep_id,
    p = ivw$pval[1],
    n_snp = n_snp,
    het_p = het_p,
    egger_p = egger_p,
    presso_p = presso_p,
    stringsAsFactors = FALSE
  ))
}
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) sprintf("%.2e", p) else sprintf("%.4f", p)
}
dt_all <- dt_all %>%
  mutate(
    p_fmt      = sapply(p, fmt_p),
    het_fmt    = sapply(het_p, fmt_p),
    egger_fmt  = sapply(egger_p, fmt_p),
    presso_fmt = sapply(presso_p, fmt_p)
  ) %>%
  arrange(p)
table_data <- dt_all %>%
  select(ID, n_snp, p_fmt, het_fmt, egger_fmt, presso_fmt) %>%
  rename(
    `Outcome ID` = ID,
    SNPs = n_snp,
    P = p_fmt,
    Q = het_fmt,
    Egger = egger_fmt,
    PRESSO = presso_fmt
  )
tg <- tableGrob(
  table_data,
  rows = NULL,
  theme = ttheme_minimal(
    core = list(
      fg_params = list(fontsize = 11, hjust = 0.5, x = 0.5, fontfamily = "sans"),
      bg_params = list(
        fill = rep(c("white", "#F0F8FF"), length.out = nrow(table_data)),
        alpha = 1
      ),
      padding = unit(c(6, 4), "mm")
    ),
    colhead = list(
      fg_params = list(fontsize = 12, fontface = "bold", hjust = 0.5, x = 0.5, fontfamily = "sans"),
      bg_params = list(fill = "white", alpha = 1),
      padding = unit(c(6, 4), "mm")
    )
  )
)
tg$widths <- unit(c(4.5, 1.5, 2.2, 2.2, 2.2, 2.2), "cm")
n_total_rows <- nrow(table_data) + 1
tg$heights <- unit(rep(1.0, n_total_rows), "cm")
n_rows <- nrow(tg)
n_cols <- ncol(tg)
tg <- gtable_add_grob(
  tg,
  grobs = linesGrob(
    x = unit(c(0, 1), "npc"),
    y = unit(1, "npc"),
    gp = gpar(lwd = 2, col = "black")
  ),
  t = 1, l = 1, b = 1, r = n_cols,
  name = "top-line"
)
header_height <- tg$heights[1]
y_pos <- unit(1, "npc") - header_height
tg <- gtable_add_grob(
  tg,
  grobs = linesGrob(
    x = unit(c(0, 1), "npc"),
    y = y_pos,
    gp = gpar(lwd = 1.5, col = "black")
  ),
  t = 1, l = 1, b = 1, r = n_cols,
  name = "header-line"
)
tg <- gtable_add_grob(
  tg,
  grobs = linesGrob(
    x = unit(c(0, 1), "npc"),
    y = unit(0, "npc"),
    gp = gpar(lwd = 2, col = "black")
  ),
  t = n_rows, l = 1, b = n_rows, r = n_cols,
  name = "bottom-line"
)
title <- textGrob(
  "Reverse MR Results: Depression → Strict TED\nMendelian Randomization (IVW)",
  gp = gpar(fontsize = 15, fontface = "bold", hjust = 0.5)
)
footnote <- textGrob(
  "P: IVW P-value; Q: Cochran's Q heterogeneity; Egger: MR-Egger intercept; PRESSO: MR-PRESSO global",
  gp = gpar(fontsize = 9, fontface = "italic", hjust = 0.5)
)
combined <- grid.arrange(
  title,
  tg,
  footnote,
  ncol = 1,
  heights = unit.c(unit(2.0, "cm"), unit(1, "null"), unit(1.5, "cm"))
)
plot_height <- max(6, n_total_rows * 1.0 + 4.0)
png("reverse_table.png", width = 14, height = plot_height, units = "in", res = 300)
grid.draw(combined)
dev.off()
pdf("reverse_table.pdf", width = 14, height = plot_height)
grid.draw(combined)
dev.off()

forward_p_strict <- c(
  "ieu-b-102" = 0.3129,
  "ukb-d-F5_DEPRESSIO" = 0.4972,
  "ebi-a-GCST005902" = 0.2140,
  "ukb-b-12064" = 0.3118,
  "ebi-a-GCST003769" = 0.4852,
  "ebi-a-GCST90018833" = 0.7751
)
reverse_p_strict <- c(
  "ieu-b-102" = 0.0188,
  "ebi-a-GCST003769" = 0.0948,
  "ebi-a-GCST90018833" = 0.2293,
  "ukb-b-12064" = 0.2911,
  "ukb-d-F5_DEPRESSIO" = 0.3410,
  "ebi-a-GCST005902" = 0.7897
)
all_p <- data.frame(
  Dataset = c(names(forward_p_strict), names(reverse_p_strict)),
  Direction = c(rep("Forward", length(forward_p_strict)),
                rep("Reverse", length(reverse_p_strict))),
  Raw_P = c(forward_p_strict, reverse_p_strict),
  stringsAsFactors = FALSE
)
n_tests <- nrow(all_p)
all_p$Bonferroni_P <- p.adjust(all_p$Raw_P, method = "bonferroni")
all_p$FDR_P <- p.adjust(all_p$Raw_P, method = "fdr")
all_p$Bonferroni_Sig <- ifelse(all_p$Bonferroni_P < 0.05, "Yes", "No")
all_p$FDR_Sig <- ifelse(all_p$FDR_P < 0.05, "Yes", "No")
all_p <- all_p %>% arrange(Raw_P)
write.csv(all_p, "multiple_testing_correction_strict.csv", row.names = FALSE)

forward_p_broad <- c(
  "ukb-b-12064" = 0.0177,
  "ebi-a-GCST003769" = 0.0616,
  "ieu-b-102" = 0.0812,
  "ebi-a-GCST90013928" = 0.0979,
  "ebi-a-GCST90013878" = 0.0985,
  "ebi-a-GCST005902" = 0.1363
)
reverse_p_broad <- c(
  "ieu-b-102" = 0.0378,
  "ukb-b-12064" = 0.0821,
  "ebi-a-GCST90018833" = 0.1990,
  "ukb-d-F5_DEPRESSIO" = 0.2045,
  "ebi-a-GCST003769" = 0.5283,
  "ebi-a-GCST005902" = 0.9937
)
all_p_broad <- data.frame(
  Dataset = c(names(forward_p_broad), names(reverse_p_broad)),
  Direction = c(rep("Forward", length(forward_p_broad)),
                rep("Reverse", length(reverse_p_broad))),
  Raw_P = c(forward_p_broad, reverse_p_broad),
  stringsAsFactors = FALSE
)
all_p_broad$Bonferroni_P <- p.adjust(all_p_broad$Raw_P, method = "bonferroni")
all_p_broad$FDR_P <- p.adjust(all_p_broad$Raw_P, method = "fdr")
all_p_broad$Bonferroni_Sig <- ifelse(all_p_broad$Bonferroni_P < 0.05, "Yes", "No")
all_p_broad$FDR_Sig <- ifelse(all_p_broad$FDR_P < 0.05, "Yes", "No")
all_p_broad <- all_p_broad %>% arrange(Raw_P)
write.csv(all_p_broad, "multiple_testing_correction_broad.csv", row.names = FALSE)