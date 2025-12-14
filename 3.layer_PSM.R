rm(list = ls())

library(dummies)
library(magrittr)

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------
# Paths (modify according to your project structure)
# ------------------------------------------------------------------
project_home <- "results/Pancancer"   # base dir for pancancer results
data_home    <- "data"                # base dir for raw data

scripts_dir  <- file.path(project_home, "3.1mRNA")
processed_clinical_dir <- file.path(project_home, "2.ProcessedClinicalData")
mRNA_data_dir <- file.path(data_home, "TCGA_mRNAlog2")
psm_code_dir  <- "code/PSM"           # where cal.R is located

if (!dir.exists(scripts_dir)) {
  dir.create(scripts_dir, recursive = TRUE, showWarnings = FALSE)
}

setwd(scripts_dir)

ContinuousFeatures <- c("age_at_initial_pathologic_diagnosis", "Purity")
DiscreteFeatures   <- c("gender", "race", "pathologic_stage", "histological_type")

analysis <- "myclusters"  # SenScore high vs low

FactorCountsAll <- read.csv(
  file.path(processed_clinical_dir, "SummaryClinical_SenScore.csv"),
  stringsAsFactors = FALSE
)
cancerNames <- unique(FactorCountsAll$cancer_types)

sum.mRNAAll <- data.frame()

for (cancer in cancerNames) {
  clinical_file <- file.path(
    processed_clinical_dir,
    paste0(cancer, "_SenScore_TumorPurity_ClinicalData.csv")
  )
  if (!file.exists(clinical_file)) {
    next
  }
  
  data <- read.delim(clinical_file, sep = ",", stringsAsFactors = FALSE)
  data <- unique(data)
  data <- data[data$SenScore_group %in% c("high", "low"), ]
  data <- data[!duplicated(data$barcode), ]
  rownames(data) <- data[, "barcode"]
  data <- data[, -which(colnames(data) == "barcode")]
  
  analysis <- "myclusters"
  
  if (analysis == "myclusters") {
    data$myclusters <- ifelse(data$SenScore_group == "high", 1, 0)
    colnames(data)[which(colnames(data) == "myclusters")] <- "Z"
  }
  
  dummy.feature <- setdiff(
    colnames(data),
    c("Z", "age_at_initial_pathologic_diagnosis", "Purity")
  )
  
  if (length(dummy.feature) > 0) {
    data.dum <- dummy.data.frame(data, names = dummy.feature)
    dummy.list <- attr(data.dum, "dummies")
    rm.col <- c()
    for (i in seq_along(dummy.list)) {
      rm.col <- c(rm.col, dummy.list[[i]][length(dummy.list[[i]])])
    }
    data.dum <- data.dum[, -rm.col]
    data.dum$X0 <- rep(1, nrow(data.dum))
    exclude.col <- match(c("Z", "X0"), colnames(data.dum))
    colnames(data.dum) <- gsub(" ", ".", colnames(data.dum))
    colnames(data.dum) <- gsub("&", "and", colnames(data.dum))
    form <- as.formula(
      paste("Z~", paste(colnames(data.dum)[-exclude.col], collapse = "+"), sep = "")
    )
  } else {
    data.dum <- data
    data.dum$X0 <- rep(1, nrow(data.dum))
    exclude.col <- match(c("Z", "X0"), colnames(data.dum))
    colnames(data.dum) <- gsub(" ", ".", colnames(data.dum))
    colnames(data.dum) <- gsub("&", "and", colnames(data.dum))
    form <- as.formula(
      paste("Z~", paste0(colnames(data.dum)[-exclude.col], collapse = "+"), sep = "")
    )
  }
  
  # ----------------------------------------------------------------
  # PSM + mRNA data
  # ----------------------------------------------------------------
  source(file.path(psm_code_dir, "cal.R"))
  library(doMC)
  library(foreach)
  registerDoMC(4)
  
  mRNA_file <- file.path(
    mRNA_data_dir,
    paste0(cancer, "_mRNAlog2.tab")
  )
  if (!file.exists(mRNA_file)) {
    next
  }
  
  mRNAseq <- read.delim(mRNA_file, stringsAsFactors = FALSE)
  mRNAseq$gene <- data.frame(
    do.call(rbind, strsplit(mRNAseq$gene, "\\|"))
  )$X1
  mRNAseq <- mRNAseq[mRNAseq$gene != "?", ]
  
  sample_cols <- colnames(mRNAseq)[
    as.numeric(substr(colnames(mRNAseq), 14, 15)) %in% c(1, 6)
  ]
  mRNAseq <- mRNAseq[, c("gene", sample_cols)]
  mRNAseq <- mRNAseq[!duplicated(mRNAseq$gene), ]
  
  keep_cols <- colnames(mRNAseq)[
    !duplicated(substr(colnames(mRNAseq), 1, 12))
  ]
  mRNAseq <- mRNAseq[, keep_cols]
  
  mRNAseq.pri <- mRNAseq[, -1]
  colnames(mRNAseq.pri) <- substr(colnames(mRNAseq.pri), 1, 12)
  rownames(mRNAseq.pri) <- mRNAseq$gene
  mRNAseq.pri <- t(mRNAseq.pri)
  mRNAseq.pri <- rm.zero.col(mRNAseq.pri)
  
  cancer_folder <- paste0(cancer, "_", analysis)
  if (!dir.exists(cancer_folder)) {
    dir.create(cancer_folder)
  }
  
  mRNAseq.result <- weight.test(
    data.dum,
    form,
    mRNAseq.pri,
    is.continuous = TRUE,
    weight        = ifelse(analysis == "myclusters", "MW", "ATT"),
    mirror.plot   = FALSE,
    cancer,
    data.type     = "mRNAseq",
    outdir        = file.path(scripts_dir, cancer_folder),
    perm          = FALSE
  )
  
  sum.mRNA <- summarize.fdr(mRNAseq.pri, mRNAseq.result, print = TRUE)
  summarize.fdr(mRNAseq.pri, mRNAseq.result, print = TRUE, cutoff = 0.05)
  
  write.summary(sum.mRNA, cancer, analysis, "mRNA")
  write.result(mRNAseq.result, cancer, analysis, "mRNA")
  
  save(
    mRNAseq.result,
    file = paste0(cancer, "_", analysis, "_result.RData")
  )
  
  if (length(which(mRNAseq.result$fdr < 0.05)) > 0) {
    sum.mRNA <- data.frame(sum.mRNA)
    sum.mRNA$class <- rep(cancer, times = nrow(sum.mRNA))
    if (nrow(sum.mRNAAll) == 0) {
      sum.mRNAAll <- sum.mRNA
    } else {
      sum.mRNAAll <- rbind(sum.mRNAAll, sum.mRNA)
    }
  }
}

write.table(
  sum.mRNAAll,
  file      = file.path(scripts_dir, "mRNAseqlog2.genes.SenScore.txt"),
  quote     = FALSE,
  sep       = "\t",
  row.names = FALSE
)