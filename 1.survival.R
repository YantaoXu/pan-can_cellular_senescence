rm(list = ls())

library(magrittr)
library(survival)
library(survminer)
library(tidyr)
library(dplyr)
library(openxlsx)
library(readr)
library(ggplot2)
library(cowplot)

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------
# Paths (modify according to your project structure)
# ------------------------------------------------------------------
data_home <- "data/"       # e.g. clinical data, signatures
res_home  <- "results/"    # survival results, plots

if (!dir.exists(res_home)) dir.create(res_home, recursive = TRUE)
setwd(res_home)

# ------------------------------------------------------------------
# Helper function
# ------------------------------------------------------------------
my.wilcox.test <- function(...) {
  obj <- try(wilcox.test(...), silent = TRUE)
  if (is(obj, "try-error")) {
    return(NA)
  } else {
    return(obj$p.value)
  }
}

# ------------------------------------------------------------------
# Input data
# ------------------------------------------------------------------
marker <- openxlsx::read.xlsx(
  file.path(data_home, "Signature_final.xlsx"),
  sheet = 3,
  startRow = 2,
  colNames = TRUE
)

FPI <- readRDS(
  file.path(res_home, "senescence_ssgsea_Pancancer.rds.gz")
)

ClinicalData <- read.delim(
  file.path(data_home, "TCGA_ClinicalData_20180420.txt")
)

# ------------------------------------------------------------------
# Survival data preparation
# ------------------------------------------------------------------
Candidateexp <- FPI %>%
  dplyr::mutate(
    Candidate_sur = purrr::map(
      .x = senescence_GSVAscore,
      .f = function(.x) {
        .x$barcode <- rownames(.x)
        .x <- .x %>%
          dplyr::filter(substr(barcode, 14, 15) %in% c("01", "03", "06")) %>%
          dplyr::mutate(
            barcode = gsub("\\.", "-", substr(barcode, 1, 12))
          ) %>%
          dplyr::inner_join(
            ClinicalData,
            by = c("barcode" = "bcr_patient_barcode")
          )
        
        .x <- .x %>%
          dplyr::mutate(
            OS.time  = as.numeric(OS.time) / 30,
            PFI.time = as.numeric(PFI.time) / 30
          ) %>%
          dplyr::filter(!is.na(OS.time))
        
        .x <- .x %>%
          dplyr::mutate(
            ExpressionGroup = ifelse(FPI > median(FPI), "High", "Low"),
            OS  = as.numeric(as.character(OS)),
            PFI = as.numeric(as.character(PFI))
          )
        
        .x
      }
    )
  )

# ------------------------------------------------------------------
# Cox model using median split
# ------------------------------------------------------------------
Candidateexp <- Candidateexp %>%
  dplyr::mutate(
    Candidate_HR = purrr::map(
      .x = Candidate_sur,
      .f = function(.x) {
        model1 <- coxph(
          survival::Surv(OS.time, OS) ~ FPI,
          data = .x,
          na.action = na.exclude
        )
        HR     <- signif(as.numeric(summary(model1)$coefficients[1, c("exp(coef)")]), digit = 4)
        Coxp   <- signif(as.numeric(summary(model1)$coefficients[1, c("Pr(>|z|)")]), digit = 4)
        HR_det <- summary(model1)
        CILow  <- HR_det$conf.int[, "lower .95"]
        CIHigh <- HR_det$conf.int[, "upper .95"]
        
        model1 <- survival::survdiff(
          survival::Surv(OS.time, OS) ~ ExpressionGroup,
          data = .x,
          na.action = na.exclude
        )
        KMP <- 1 - pchisq(
          model1$chisq,
          df = length(levels(factor(.x$ExpressionGroup))) - 1
        )
        
        print(nrow(.x))
        data.frame(
          cancertypes = unique(.x$type),
          HR          = HR,
          Coxp        = Coxp,
          CILow       = CILow,
          CIHigh      = CIHigh,
          KMP         = KMP
        )
      }
    )
  )

# ------------------------------------------------------------------
# Cox model using optimal cutpoint (matstat)
# ------------------------------------------------------------------
Candidateexp <- Candidateexp %>%
  dplyr::mutate(
    Candidate_HR_matstat = purrr::map2(
      .x = Candidate_sur,
      .y = cancer_types,
      .f = function(.x, .y) {
        res.cut <- surv_cutpoint(
          data  = .x,
          time  = "OS.time",
          event = "OS",
          variables = c("FPI")
        )
        res.cat <- surv_categorize(res.cut)
        res.cat$FPI <- factor(res.cat$FPI, levels = c("low", "high"))
        
        model1 <- coxph(
          survival::Surv(OS.time, OS) ~ FPI,
          data = res.cat,
          na.action = na.exclude
        )
        HR     <- signif(as.numeric(summary(model1)$coefficients[1, c("exp(coef)")]), digit = 4)
        Coxp   <- signif(as.numeric(summary(model1)$coefficients[1, c("Pr(>|z|)")]), digit = 4)
        HR_det <- summary(model1)
        CILow  <- HR_det$conf.int[, "lower .95"]
        CIHigh <- HR_det$conf.int[, "upper .95"]
        
        model1 <- survival::survdiff(
          survival::Surv(OS.time, OS) ~ FPI,
          data = res.cat,
          na.action = na.exclude
        )
        KMP <- 1 - pchisq(
          model1$chisq,
          df = length(levels(factor(res.cat$FPI))) - 1
        )
        
        low_n  <- table(res.cat$FPI)[1]
        high_n <- table(res.cat$FPI)[2]
        print(nrow(res.cat))
        
        data.frame(
          cancertypes = .y,
          HR          = HR,
          Coxp        = Coxp,
          CILow       = CILow,
          CIHigh      = CIHigh,
          KMP         = KMP,
          low_n       = low_n,
          high_n      = high_n
        )
      }
    )
  )

# ------------------------------------------------------------------
# KM plots using median split
# ------------------------------------------------------------------
Candidateexp <- Candidateexp %>%
  dplyr::mutate(
    Candidate_plot = purrr::map2(
      .x = Candidate_sur,
      .y = cancer_types,
      .f = function(.x, .y) {
        print(.y)
        model1 <- survival::coxph(
          survival::Surv(OS.time, OS) ~ FPI,
          data = .x,
          na.action = na.exclude
        )
        HR     <- signif(as.numeric(summary(model1)$coefficients[1, c("exp(coef)")]), digit = 4)
        Coxp   <- signif(as.numeric(summary(model1)$coefficients[1, c("Pr(>|z|)")]), digit = 4)
        HR_det <- summary(model1)
        CI     <- paste(
          signif(HR_det$conf.int[, "lower .95"], 2),
          "-",
          signif(HR_det$conf.int[, "upper .95"], 2),
          sep = " "
        )
        
        fit <- survival::survfit(
          survival::Surv(OS.time, OS) ~ ExpressionGroup,
          data = .x
        )
        model1 <- survival::survdiff(
          survival::Surv(OS.time, OS) ~ ExpressionGroup,
          data = .x,
          na.action = na.exclude
        )
        KMP <- 1 - pchisq(
          model1$chisq,
          df = length(levels(factor(.x$ExpressionGroup))) - 1
        )
        
        p <- survminer::ggsurvplot(
          fit,
          palette = c("red", "blue"),
          pval = FALSE,
          title = paste(
            unique(.x$type),
            ": p = ",
            signif(as.numeric(KMP), digits = 2),
            "\nHR ",
            HR,
            " [95% CI:",
            CI,
            "]",
            sep = ""
          ),
          fun = function(y) y * 100,
          legend = c(0.2, 0.2),
          legend.title = FALSE,
          font.legend = 10,
          font.title  = 10,
          legend.labs = c(
            paste("High (n=", table(.x$ExpressionGroup)[[1]], ")", sep = ""),
            paste("Low (n=",  table(.x$ExpressionGroup)[[2]], ")", sep = "")
          )
        )
        
        p$plot <- p$plot +
          theme(
            legend.title      = element_blank(),
            legend.background = element_blank()
          )
        p$plot
      }
    )
  )

# ------------------------------------------------------------------
# FPI group based on optimal cutpoint
# ------------------------------------------------------------------
Candidateexp <- Candidateexp %>%
  dplyr::mutate(
    Candidate_FPI_group = purrr::map2(
      .x = Candidate_sur,
      .y = cancer_types,
      .f = function(.x, .y) {
        res.cut <- surv_cutpoint(
          data  = .x,
          time  = "OS.time",
          event = "OS",
          variables = c("FPI")
        )
        res.cat <- surv_categorize(res.cut)
        colnames(res.cat)[3] <- "FPI_Group"
        data <- cbind(.x, res.cat$FPI_Group)
        data
      }
    )
  )

# ------------------------------------------------------------------
# KM plots using optimal cutpoint
# ------------------------------------------------------------------
Candidateexp <- Candidateexp %>%
  dplyr::mutate(
    Candidate_plot_matstat = purrr::map2(
      .x = Candidate_sur,
      .y = cancer_types,
      .f = function(.x, .y) {
        print(.y)
        res.cut <- surv_cutpoint(
          data  = .x,
          time  = "OS.time",
          event = "OS",
          variables = c("FPI")
        )
        res.cat <- surv_categorize(res.cut)
        res.cat$FPI <- factor(res.cat$FPI, levels = c("low", "high"))
        
        model1 <- survival::coxph(
          survival::Surv(OS.time, OS) ~ FPI,
          data = res.cat,
          na.action = na.exclude
        )
        HR     <- signif(as.numeric(summary(model1)$coefficients[1, c("exp(coef)")]), digit = 4)
        Coxp   <- signif(as.numeric(summary(model1)$coefficients[1, c("Pr(>|z|)")]), digit = 4)
        HR_det <- summary(model1)
        CI     <- paste(
          signif(HR_det$conf.int[, "lower .95"], 2),
          "-",
          signif(HR_det$conf.int[, "upper .95"], 2),
          sep = " "
        )
        
        fit <- survival::survfit(
          survival::Surv(OS.time, OS) ~ FPI,
          data = res.cat
        )
        model1 <- survival::survdiff(
          survival::Surv(OS.time, OS) ~ FPI,
          data = res.cat,
          na.action = na.exclude
        )
        KMP <- 1 - pchisq(
          model1$chisq,
          df = length(levels(factor(res.cat$FPI))) - 1
        )
        
        p <- survminer::ggsurvplot(
          fit,
          palette = c("blue", "red"),
          pval = FALSE,
          title = paste(
            .y,
            ": p = ",
            signif(as.numeric(KMP), digits = 2),
            "\nHR ",
            HR,
            " [95% CI:",
            CI,
            "]",
            sep = ""
          ),
          fun = function(y) y * 100,
          legend = c(0.2, 0.2),
          legend.title = "Group",
          font.legend = 10,
          font.title  = 10,
          legend.labs = c(
            paste("Low (n=",  table(res.cat$FPI)[[1]], ")", sep = ""),
            paste("High (n=", table(res.cat$FPI)[[2]], ")", sep = "")
          )
        )
        
        p$plot <- p$plot +
          theme(
            legend.title      = element_blank(),
            legend.background = element_blank()
          )
        p$plot
      }
    )
  )

# ------------------------------------------------------------------
# Forest plots (median split)
# ------------------------------------------------------------------
Candidate_HR <- dplyr::bind_rows(Candidateexp$Candidate_HR)

Candidate_HRSig <- Candidate_HR[Candidate_HR$Coxp < 0.05, ]
Candidate_HRSig <- Candidate_HRSig[order(Candidate_HRSig$HR), ]
Candidate_HRSig$Group <- ifelse(Candidate_HRSig$HR > 1, "High", "Low")

pdf(file.path(res_home, "SenScore_Hazard_ratio_Sig.pdf"), width = 6, height = 4)
ggplot(
  Candidate_HRSig,
  aes(y = cancertypes, x = HR, size = -log10(Coxp + 10^-4), color = Group)
) +
  geom_segment(
    data = Candidate_HRSig,
    aes(x = CILow, y = cancertypes, xend = CIHigh, yend = cancertypes),
    color = "black",
    size  = 1,
    guide = "none"
  ) +
  geom_point() +
  scale_color_manual(
    limits = c("High", "Low"),
    values = c("red", "blue")
  ) +
  scale_size_continuous(
    limit  = c(0, 4),
    range  = c(1, 4),
    breaks = c(-log10(0.05), 4),
    labels = c("0.05", "1e-4")
  ) +
  scale_x_log10() +
  xlab("Month") +
  scale_y_discrete(limit = Candidate_HRSig$cancertypes) +
  theme(
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.title       = element_blank(),
    axis.text        = element_text(size = 12, color = "black"),
    axis.ticks.y     = element_blank(),
    axis.line.x      = element_line(colour = "black"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 12),
    legend.key       = element_rect(fill = "white", colour = "black")
  ) +
  geom_vline(xintercept = 1, size = 0.5)
dev.off()

Candidate_HR_order <- Candidate_HR[order(Candidate_HR$HR), ]
Candidate_HR_order$Group <- ifelse(Candidate_HR_order$HR > 1, "High", "Low")

pdf(file.path(res_home, "SenScore_Hazard_ratio.pdf"), width = 6, height = 5)
ggplot(
  Candidate_HR_order,
  aes(y = cancertypes, x = HR, size = -log10(Coxp + 10^-4), color = Group)
) +
  geom_segment(
    data = Candidate_HR_order,
    aes(x = CILow, y = cancertypes, xend = CIHigh, yend = cancertypes),
    color = "black",
    size  = 1,
    guide = "none"
  ) +
  geom_point() +
  scale_color_manual(
    limits = c("High", "Low"),
    values = c("red", "blue")
  ) +
  scale_size_continuous(
    limit  = c(0, 4),
    range  = c(1, 4),
    breaks = c(-log10(0.05), 4),
    labels = c("0.05", "1e-4")
  ) +
  scale_x_log10() +
  xlab("Month") +
  scale_y_discrete(limit = Candidate_HR_order$cancertypes) +
  theme(
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.title       = element_blank(),
    axis.text        = element_text(size = 12, color = "black"),
    axis.ticks.y     = element_blank(),
    axis.line.x      = element_line(colour = "black"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 12),
    legend.key       = element_rect(fill = "white", colour = "black")
  ) +
  geom_vline(xintercept = 1, size = 0.5)
dev.off()

# ------------------------------------------------------------------
# KM grid (median split)
# ------------------------------------------------------------------
nrow(Candidateexp[Candidate_HR$KMP < 0.05, ]) / 3 -> nk
pdf(
  file.path(res_home, "SenScore_survival_sig.pdf"),
  width  = 10.5,
  height = ceiling(nk) * 3.5
)
pp <- cowplot::plot_grid(
  plotlist    = Candidateexp[Candidate_HR$KMP < 0.05, ]$Candidate_plot,
  rel_heights = c(3, 3),
  rel_widths  = c(3, 3),
  ncol        = 3
)
print(pp)
dev.off()

# ------------------------------------------------------------------
# Forest plot (optimal cutpoint)
# ------------------------------------------------------------------
Candidate_HR_matstat <- dplyr::bind_rows(Candidateexp$Candidate_HR_matstat)

Candidate_HR_matstatSig <- Candidate_HR_matstat[Candidate_HR_matstat$Coxp < 0.05, ]
Candidate_HR_matstatSig <- Candidate_HR_matstatSig[order(Candidate_HR_matstatSig$HR), ]
Candidate_HR_matstatSig$Group <- ifelse(Candidate_HR_matstatSig$HR > 1, "High", "Low")

Candidate_HR_matstatSig[, 2:6] <- apply(
  Candidate_HR_matstatSig[, 2:6],
  2,
  function(x) signif(x, 2)
)
Candidate_HR_matstatSig$CI <- paste0(
  Candidate_HR_matstatSig$HR,
  "(",
  Candidate_HR_matstatSig$CILow,
  "-",
  Candidate_HR_matstatSig$CIHigh,
  ")"
)

annotation <- data.frame(
  x = c(
    rep(0.01, length(table(Candidate_HR_matstatSig$cancertypes)) + 1),
    rep(0.05, length(table(Candidate_HR_matstatSig$cancertypes)) + 1),
    rep(30,  length(table(Candidate_HR_matstatSig$cancertypes)) + 1),
    1,
    rep(100, length(table(Candidate_HR_matstatSig$cancertypes)) + 1)
  ),
  y = c(
    length(table(Candidate_HR_matstatSig$cancertypes)) + 0.67,
    rev(seq_len(length(table(Candidate_HR_matstatSig$cancertypes)))),
    length(table(Candidate_HR_matstatSig$cancertypes)) + 0.67,
    rev(seq_len(length(table(Candidate_HR_matstatSig$cancertypes)))),
    length(table(Candidate_HR_matstatSig$cancertypes)) + 0.67,
    rev(seq_len(length(table(Candidate_HR_matstatSig$cancertypes)))),
    14.67,
    length(table(Candidate_HR_matstatSig$cancertypes)) + 0.67,
    rev(seq_len(length(table(Candidate_HR_matstatSig$cancertypes))))
  ),
  label = c(
    "High SenScore Num",
    Candidate_HR_matstatSig$high_n,
    "Low SenScore Num",
    Candidate_HR_matstatSig$low_n,
    "HR(95%CI)",
    Candidate_HR_matstatSig$CI,
    "log10(Hazard Ratio)",
    "P Value",
    Candidate_HR_matstatSig$Coxp
  ),
  size = c(
    4,
    rep(3, length(table(Candidate_HR_matstatSig$cancertypes))),
    4,
    rep(3, length(table(Candidate_HR_matstatSig$cancertypes))),
    4,
    rep(3, length(table(Candidate_HR_matstatSig$cancertypes))),
    4,
    4,
    rep(3, length(table(Candidate_HR_matstatSig$cancertypes)))
  )
)

pdf(
  file.path(res_home, "SenScore_Hazard_ratio_Matstat_Sig.pdf"),
  width  = 12,
  height = 8
)
ggplot(
  data = Candidate_HR_matstatSig,
  aes(y = cancertypes, x = HR, size = -log10(Coxp + 10^-4), color = Group)
) +
  geom_segment(
    data = Candidate_HR_matstatSig,
    aes(x = CILow, y = cancertypes, xend = CIHigh, yend = cancertypes),
    color = "black",
    size  = 1,
    guide = "none"
  ) +
  geom_point() +
  scale_color_manual(
    limits = c("High", "Low"),
    values = c("red", "blue"),
    labels = c("High SenScore", "low SenScore"),
    name   = "Risk"
  ) +
  scale_size_continuous(
    limit  = c(0, 4),
    range  = c(1, 4),
    breaks = c(-log10(0.05), 4),
    labels = c("0.05", "1e-4"),
    name   = "Coxp"
  ) +
  scale_x_log10(expand = c(0, 0.4)) +
  labs(x = "log10(Hazard Ratio)", y = "Cancertypes") +
  scale_y_discrete(
    limit  = rev(Candidate_HR_matstatSig$cancertypes),
    expand = c(0, 1)
  ) +
  theme_bw() +
  theme(legend.position = "top") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background  = element_rect(fill = "skyblue", color = "black"),
    axis.title       = element_blank(),
    axis.text        = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 11)
  ) +
  geom_vline(xintercept = 1, size = 0.5) +
  geom_text(
    data  = annotation,
    aes(x = x, y = y, label = label, size = size),
    color = "black"
  )
dev.off()

# ------------------------------------------------------------------
# KM grid (optimal cutpoint)
# ------------------------------------------------------------------
nrow(Candidateexp[Candidate_HR_matstat$KMP < 0.05, ]) / 5 -> nk
pdf(
  file.path(res_home, "SenScore_survival_sig_matstat.pdf"),
  width  = 25,
  height = ceiling(nk) * 4
)
pp <- cowplot::plot_grid(
  plotlist    = Candidateexp[Candidate_HR_matstat$KMP < 0.05, ]$Candidate_plot_matstat,
  rel_heights = c(3, 3),
  rel_widths  = c(3, 3),
  ncol        = 6
)
print(pp)
dev.off()

# ------------------------------------------------------------------
# Save data
# ------------------------------------------------------------------
save(
  Candidateexp,
  Candidate_HR_matstat,
  file = file.path(res_home, "FPI_Survival_Data_across33CancerTypes.Rdata")
)