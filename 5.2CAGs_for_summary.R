rm(list = ls())

# ------------------------------------------------------------
# Paths (modify according to your project structure)
# ------------------------------------------------------------
project_home <- "results/Pancancer"  # base dir of your pancancer results
file_home    <- project_home

PSM_folder        <- file.path(file_home, "4.AfterPSM")
SummaryPSM_folder <- file.path(PSM_folder, "4.0SummaryPSMResult")

if (!dir.exists(PSM_folder))        dir.create(PSM_folder, recursive = TRUE)
if (!dir.exists(SummaryPSM_folder)) dir.create(SummaryPSM_folder, recursive = TRUE)

setwd(PSM_folder)

# ------------------------------------------------------------
# SenScore-associated molecular signatures summary for CAGs
# ------------------------------------------------------------

# Clinical summary with SenScore groups
FactorCountsAll <- read.csv(
  file.path(file_home, "2.ProcessedClinicalData", "SummaryClinical_SenScore.csv"),
  stringsAsFactors = FALSE
)
cancerNames <- unique(FactorCountsAll$cancer_types)

# mRNA
mRNA.PSM <- read.delim(
  file.path(file_home, "3.1mRNA", "mRNAseqlog2.genes.SenScore.txt"),
  stringsAsFactors = FALSE
)
mRNA.PSM.filter <- mRNA.PSM[
  mRNA.PSM$feature.sig != "?" & abs(mRNA.PSM$coef.sig) >= 1,
]

# Mutation
mut.PSM <- read.delim(
  file.path(file_home, "3.4Mutation", "Mutation.genes.across.cancer.types.txt"),
  stringsAsFactors = FALSE
)
mut.PSM <- mut.PSM[mut.PSM$pvalue.sig < 0.05, ]

# Methylation
methy.PSM <- read.delim(
  file.path(file_home, "3.3methy", "methy.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.methy.PSM <- methy.PSM[abs(methy.PSM$coef.sig) >= 0.1, ]
sign.methy.PSM$feature.sig <- data.frame(
  do.call(rbind, strsplit(sign.methy.PSM$feature.sig, "_"))
)$X2

# CNV (peaks to gene)
sign.cnv.PSM.peaks.v <- read.csv(
  file.path(PSM_folder, "4.6cnv.lesion", "sign.cnv.peaks.gene.csv"),
  stringsAsFactors = FALSE
)
sign.cnv.PSM.peaks.v <- sign.cnv.PSM.peaks.v[, -1]
colnames(sign.cnv.PSM.peaks.v)[ncol(sign.cnv.PSM.peaks.v)] <- "feature.sig"
sign.cnv.PSM.peaks.v <- sign.cnv.PSM.peaks.v[, colnames(sign.methy.PSM)]

# RPPA
rppa.PSM <- read.delim(
  file.path(file_home, "3.5rppa", "rppa.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.rppa.PSM <- rppa.PSM[abs(rppa.PSM$coef.sig) > 0.1, ]

rppa_anno <- rio::import(
  file.path(PSM_folder, "4.4rppa", "rppa_anno.xlsx")
)
sign.rppa.PSM$symbol <- rppa_anno$symbol[
  match(sign.rppa.PSM$feature.sig, rppa_anno$protein)
]
sign.rppa.PSM <- sign.rppa.PSM[!is.na(sign.rppa.PSM$symbol), ]

sign.rppa.PSMF <- sign.rppa.PSM[grep(", ", sign.rppa.PSM$symbol), ]
dat_all <- data.frame()
for (i in seq_len(nrow(sign.rppa.PSMF))) {
  genes <- unlist(strsplit(sign.rppa.PSMF$symbol[i], split = ", "))
  len   <- length(genes)
  dat   <- sign.rppa.PSMF[i, ]
  dat[2:len, ] <- dat[1, ]
  dat$symbol   <- genes
  dat_all      <- rbind(dat_all, dat)
}

sign.rppa.PSM <- rbind(sign.rppa.PSM, dat_all)
sign.rppa.PSM <- sign.rppa.PSM[-grep(", ", sign.rppa.PSM$symbol), ]
sign.rppa.PSM <- sign.rppa.PSM[, -1]
colnames(sign.rppa.PSM)[ncol(sign.rppa.PSM)] <- "feature.sig"
sign.rppa.PSM <- sign.rppa.PSM[, colnames(sign.methy.PSM)]

# Combine all layers
PSM.All <- rbind(
  mut.PSM[, colnames(sign.methy.PSM)],
  sign.cnv.PSM.peaks.v[, colnames(sign.methy.PSM)],
  mRNA.PSM.filter[, colnames(sign.methy.PSM)],
  sign.methy.PSM[, colnames(sign.methy.PSM)],
  sign.rppa.PSM[, colnames(sign.methy.PSM)]
)

PSM.All$signatures <- rep(
  c("Mutation", "SCNA", "mRNA", "Methylation", "Protein"),
  times = c(
    nrow(mut.PSM),
    nrow(sign.cnv.PSM.peaks.v),
    nrow(mRNA.PSM.filter),
    nrow(sign.methy.PSM),
    nrow(sign.rppa.PSM)
  )
)

write.table(
  PSM.All,
  file      = file.path(SummaryPSM_folder, "All.signatures.summary_for_CGAs.tab"),
  quote     = FALSE,
  row.names = FALSE,
  sep       = "\t"
)