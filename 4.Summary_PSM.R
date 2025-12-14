rm(list = ls())

# ------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------
file_home <- "results/Pancancer"  # base directory for pancancer results

if (!file.exists(file.path(file_home, "4.AfterPSM"))) {
  dir.create(file.path(file_home, "4.AfterPSM"), recursive = TRUE)
}
setwd(file.path(file_home, "4.AfterPSM"))

PSM_folder        <- file.path(file_home, "4.AfterPSM")
SummaryPSM_folder <- file.path(PSM_folder, "4.0SummaryPSMResult")
if (!dir.exists(SummaryPSM_folder)) dir.create(SummaryPSM_folder, recursive = TRUE)

# ------------------------------------------------------------------
# 1. Summarize all SenScore-associated features across cancers
# ------------------------------------------------------------------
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

# miRNA
miRNA.PSM <- read.delim(
  file.path(file_home, "3.2miRNA", "miRNAseq.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.miRNA.PSM <- miRNA.PSM[abs(miRNA.PSM$coef.sig) >= 0.2, ]

# Methylation
methy.PSM <- read.delim(
  file.path(file_home, "3.3methy", "methy.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.methy.PSM <- methy.PSM[abs(methy.PSM$coef.sig) >= 0.1, ]

# CNV
sign.cnv.PSM <- read.delim(
  file.path(file_home, "3.6cnv.lesion", "cnv.genes.across.cancer.types.txt"),
  stringsAsFactors = FALSE
)
sign.cnv.PSM <- sign.cnv.PSM[sign.cnv.PSM$pvalue.sig < 0.05, ]

# RPPA
rppa.PSM <- read.delim(
  file.path(file_home, "3.5rppa", "rppa.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.rppa.PSM <- rppa.PSM[abs(rppa.PSM$coef.sig) > 0.1, ]

# Microbiome
microbiome <- read.delim(
  file.path(file_home, "3.10microbiome", "microbiome.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)

# Combine all significant features
PSM.All <- rbind(
  mut.PSM[, colnames(sign.methy.PSM)],
  sign.cnv.PSM[, colnames(sign.methy.PSM)],
  mRNA.PSM.filter[, colnames(sign.methy.PSM)],
  sign.methy.PSM[, colnames(sign.methy.PSM)],
  sign.miRNA.PSM[, colnames(sign.methy.PSM)],
  sign.rppa.PSM[, colnames(sign.methy.PSM)],
  microbiome[, colnames(microbiome)]
)

PSM.All$signatures <- rep(
  c("Mutation", "SCNA", "mRNA", "Methylation", "miRNA", "Protein", "Microbiome"),
  times = c(
    nrow(mut.PSM),
    nrow(sign.cnv.PSM),
    nrow(mRNA.PSM.filter),
    nrow(sign.methy.PSM),
    nrow(sign.miRNA.PSM),
    nrow(sign.rppa.PSM),
    nrow(microbiome)
  )
)

write.table(
  PSM.All,
  file      = file.path(SummaryPSM_folder, "All.signatures.summary.tab"),
  quote     = FALSE,
  row.names = FALSE,
  sep       = "\t"
)

# ------------------------------------------------------------------
# Summary table for plotting
# ------------------------------------------------------------------
PSM.summary <- data.frame()

for (i in unique(PSM.All$signatures)) {
  sub <- PSM.All[PSM.All$signatures == i, ]
  total.features <- unique(sub[sub$class %in% cancerNames, "feature.sig"])
  per <- signif(table(sub$class) / length(total.features), digits = 2)
  per <- data.frame(per)
  colnames(per) <- c("Type", "Percentage")
  per$Count     <- as.numeric(table(sub$class))
  per$Signature <- rep(sub$signatures[1], times = nrow(per))
  per <- per[per$Type %in% cancerNames, ]
  PSM.summary <- rbind(PSM.summary, per)
}

write.table(
  PSM.summary,
  file      = file.path(SummaryPSM_folder, "All_signatures_summary_for_plot.txt"),
  quote     = FALSE,
  row.names = FALSE,
  sep       = "\t"
)

PSM.summary <- read.delim(
  file.path(SummaryPSM_folder, "All_signatures_summary_for_plot.txt"),
  stringsAsFactors = FALSE
)

y_sum <- sapply(
  split(PSM.summary[, "Percentage"], PSM.summary$Type),
  sum
)
y_sum   <- y_sum[y_sum > 0]
y_label <- names(y_sum)[rev(order(y_sum))]
y_label <- y_label[y_label %in% cancerNames]

library(ggplot2)
typecol <- RColorBrewer::brewer.pal(8, "Set2")

pdf(
  file.path(SummaryPSM_folder, "SenScore_associated_signatures_summary.pdf"),
  width  = 7,
  height = 9,
  useDingbats = FALSE
)
ggplot(PSM.summary, aes(x = Signature, y = Type)) +
  geom_point(aes(size = Percentage, col = factor(Signature))) +
  scale_color_manual(
    limits = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome"),
    values = typecol,
    guide  = FALSE
  ) +
  scale_size_continuous(
    limit  = c(0.00001, 1),
    range  = c(0, 10),
    breaks = seq(0.25, 1, length.out = 4),
    labels = seq(0.25, 1, length.out = 4),
    name   = "Normalized fraction\nof significant features"
  ) +
  scale_x_discrete(
    limits = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome"),
    labels = c("mRNA", "miRNA", "Protein", "Methy", "Mutation", "SCNA", "Microbiome")
  ) +
  scale_y_discrete(limit = y_label, expand = c(0.03, 1)) +
  theme(
    panel.background = element_rect(colour = "gray", fill = "white", size = 2),
    panel.grid.major = element_line(colour = "grey", linetype = "dashed", size = 0.3),
    axis.title       = element_blank(),
    axis.text.y      = element_text(size = 16, colour = "black", angle = 0),
    axis.text.x      = element_text(size = 15, colour = "black", angle = 90),
    axis.ticks       = element_line(color = "gray"),
    legend.text      = element_text(size = 14),
    legend.title     = element_text(size = 16, face = "bold"),
    legend.key       = element_rect(fill = "white", colour = "white"),
    legend.position  = "top",
    legend.direction = "horizontal"
  )
dev.off()

# ------------------------------------------------------------------
# High vs low SenScore feature direction distribution
# ------------------------------------------------------------------
PSM.All$enriched <- "h"
PSM.All["enriched"][PSM.All["coef.sig"] < 0] <- "l"
PSM.All$signatures <- factor(
  PSM.All$signatures,
  levels = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome"),
  labels = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome")
)

PSM.All[,"enriched"][
  substr(PSM.All$feature.sig, 1, 8) == "Deletion" & PSM.All$coef.sig > 0
] <- "l"
PSM.All[,"enriched"][
  substr(PSM.All$feature.sig, 1, 8) == "Deletion" & PSM.All$coef.sig < 0
] <- "h"

PSM.All.m <- sapply(
  split(PSM.All[, "enriched"], list(PSM.All$class, PSM.All$signatures)),
  function(x) table(factor(x, levels = c("h", "l")))
)
PSM.All.m <- data.frame(t(PSM.All.m))
PSM.All.m[, c("class", "signatures")] <- data.frame(
  do.call(rbind, strsplit(rownames(PSM.All.m), "\\."))
)
PSM.All.mm <- reshape2::melt(
  PSM.All.m,
  id.vars      = c("class", "signatures"),
  measure.vars = c("h", "l")
)
colnames(PSM.All.mm) <- c("class", "signatures", "enriched", "value")
PSM.All.mm$signatures <- factor(
  PSM.All.mm$signatures,
  levels = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome")
)

pdf(
  file.path(SummaryPSM_folder, "Distribution_of_significant_feature_counts.pdf"),
  width  = 8,
  height = 7
)
ggplot(PSM.All.mm, aes(x = class, y = value, fill = factor(enriched))) +
  geom_bar(position = "dodge", color = NA, stat = "identity") +
  facet_wrap(~signatures, scale = "free_x", ncol = 8) +
  coord_flip() +
  scale_x_discrete(limit = y_label, expand = c(0.03, 1)) +
  scale_fill_manual(
    limits = c("h", "l"),
    values = c("#F67E4A", "#A5D4E6"),
    labels = c("SenScore - high", "SenScore - low"),
    name   = ""
  ) +
  theme(
    panel.background   = element_rect(colour = NA, fill = "white"),
    panel.grid.major   = element_line(colour = NA),
    panel.grid.minor   = element_line(colour = NA),
    axis.line.x        = element_line(color = "black", size = 0.8),
    axis.title         = element_blank(),
    axis.text.x        = element_text(size = 12, color = "black", angle = 90, hjust = 1, vjust = 0.5),
    axis.ticks.y       = element_blank(),
    axis.ticks.length  = unit(0.2, "cm"),
    strip.text         = element_text(size = 12),
    strip.background   = element_rect(fill = NA),
    legend.key         = element_blank(),
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    legend.text        = element_text(size = 12, color = "black")
  )
dev.off()

# ------------------------------------------------------------------
# Pie plots: cancer vs feature layers
# ------------------------------------------------------------------
library(dplyr)
library(magrittr)

pie_layers <- table(PSM.All$signatures, PSM.All$class) %>%
  data.frame() %>%
  setNames(c("signatures", "cancer", "count"))

pie_plot <- sapply(
  split(pie_layers[, c("signatures", "count")], pie_layers$cancer),
  function(x) c(
    length(x$signatures[x$count > 0]),
    length(x$signatures[x$count == 0])
  )
) %>%
  t() %>%
  data.frame() %>%
  setNames(c("Yes", "No"))

pie_plot$class <- rownames(pie_plot)
pie_plot <- reshape2::melt(
  pie_plot,
  id.vars      = c("class"),
  measure.vars = c("Yes", "No")
)
pie_plot$class <- factor(pie_plot$class, levels = rev(y_label))

pdf(
  file.path(SummaryPSM_folder, "CancerFeatureLayers_pie.pdf"),
  width  = 8,
  height = 8
)
p <- ggplot(pie_plot, aes(y = factor(1), x = value, fill = factor(variable))) +
  geom_bar(stat = "identity", position = "stack", color = NA) +
  scale_x_continuous(limits = c(0, 7), expand = c(0, 0)) +
  coord_polar("x") +
  facet_grid(class ~ .) +
  theme(
    axis.text       = element_blank(),
    axis.title      = element_blank(),
    panel.background = element_blank(),
    panel.grid      = element_blank(),
    legend.title    = element_blank(),
    axis.ticks      = element_blank(),
    strip.text.y    = element_text(angle = 0, hjust = 0, color = "black", size = 8),
    strip.background = element_blank(),
    strip.text.x    = element_text(color = "black", size = 7, angle = 90, vjust = 0),
    legend.text     = element_text(size = 10),
    legend.position = "bottom",
    panel.spacing   = unit(0.01, "lines")
  ) +
  scale_fill_manual(
    limits = c("Yes", "No"),
    values = c("#CAABD8", "lightgrey")
  )
print(p)
dev.off()

pie_layers <- table(PSM.All$class, PSM.All$signatures) %>%
  data.frame() %>%
  setNames(c("cancer", "signatures", "count"))

pie_plot <- sapply(
  split(pie_layers[, c("cancer", "count")], pie_layers$signatures),
  function(x) c(
    length(x$cancer[x$count > 0]),
    length(x$cancer[x$count == 0])
  )
) %>%
  t() %>%
  data.frame() %>%
  setNames(c("Yes", "No"))

pie_plot$class <- rownames(pie_plot)
pie_plot <- reshape2::melt(
  pie_plot,
  id.vars      = c("class"),
  measure.vars = c("Yes", "No")
)
pie_plot$class <- factor(
  pie_plot$class,
  levels = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome")
)

pdf(
  file.path(SummaryPSM_folder, "FeatureCancerLayers_pie.pdf"),
  width  = 4,
  height = 4
)
p <- ggplot(pie_plot, aes(x = factor(1), y = value, fill = factor(variable))) +
  geom_bar(stat = "identity", position = "stack", color = NA) +
  scale_y_continuous(limits = c(0, 26), expand = c(0, 0)) +
  coord_polar("y") +
  facet_grid(~class) +
  theme(
    axis.text       = element_blank(),
    axis.title      = element_blank(),
    panel.background = element_blank(),
    panel.grid      = element_blank(),
    legend.title    = element_blank(),
    axis.ticks      = element_blank(),
    strip.text.y    = element_text(angle = 0, hjust = 0, color = "black", size = 8),
    strip.background = element_blank(),
    strip.text.x    = element_text(color = "black", size = 7, angle = 90, vjust = 0.5),
    legend.text     = element_text(size = 10),
    legend.position = "bottom",
    panel.spacing   = unit(0.01, "lines")
  ) +
  scale_fill_manual(
    limits = c("Yes", "No"),
    values = c("#FDB462", "lightgrey")
  )
print(p)
dev.off()

pie_layers <- table(PSM.All$class, PSM.All$signatures) %>%
  data.frame() %>%
  setNames(c("cancer", "signatures", "count"))

pie_plot <- sapply(
  split(pie_layers[, c("cancer", "count")], pie_layers$signatures),
  function(x) c(
    length(x$cancer[x$count > 0]),
    length(x$cancer[x$count == 0])
  )
) %>%
  t() %>%
  data.frame() %>%
  setNames(c("Yes", "No"))

pie_plot$class <- rownames(pie_plot)
pie_plot <- reshape2::melt(
  pie_plot,
  id.vars      = c("class"),
  measure.vars = c("Yes", "No")
)
pie_plot$class <- factor(
  pie_plot$class,
  levels = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome")
)

pdf(
  file.path(SummaryPSM_folder, "FeatureCancerLayers_count.pdf"),
  width  = 11,
  height = 8
)
ggplot(pie_layers, aes(y = signatures, x = cancer, fill = signatures)) +
  geom_tile(linejoin = "round") +
  coord_fixed() +
  scale_x_discrete(limit = y_label) +
  scale_y_discrete(
    limits = rev(c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome"))
  ) +
  geom_text(aes(y = signatures, x = cancer, label = count)) +
  scale_fill_manual(
    limits = c("mRNA", "miRNA", "Protein", "Methylation", "Mutation", "SCNA", "Microbiome"),
    values = typecol,
    guide  = FALSE
  ) +
  theme(
    axis.text.y      = element_text(color = "black"),
    legend.title     = element_blank(),
    axis.text.x      = element_text(color = "black", angle = 90, hjust = 1, vjust = 0.5),
    strip.background = element_blank(),
    axis.title       = element_blank(),
    strip.text.x     = element_text(color = "black", size = 12, vjust = 0),
    legend.text      = element_text(size = 10),
    legend.position  = "bottom"
  )
dev.off()

# ------------------------------------------------------------------
# 3. Methylation and mRNA overlap (SenScore bias)
# ------------------------------------------------------------------
setwd(SummaryPSM_folder)

methy.PSM <- read.delim(
  file.path(file_home, "3.3methy", "methy.genes.across.cancer.typesAll.txt"),
  stringsAsFactors = FALSE
)
sign.methy.PSM <- methy.PSM[
  abs(methy.PSM$coef.sig) > 0 & methy.PSM$class %in% cancerNames,
]
sign.methy.PSM$feature.sig <- data.frame(
  do.call(
    rbind,
    strsplit(as.character(sign.methy.PSM$feature.sig), "_")
  )
)$X2

mRNA.PSM <- read.delim(
  file.path(file_home, "3.1mRNA", "mRNAseqlog2.genes.SenScore.txt"),
  stringsAsFactors = FALSE
)
mRNA.PSM.filter <- mRNA.PSM[
  mRNA.PSM$feature.sig != "?" & abs(mRNA.PSM$coef.sig) > 1,
]
mRNA.PSM.filter$class <- factor(
  mRNA.PSM.filter$class,
  levels = unique(mRNA.PSM.filter$class)
)

mRNA.methy.OverlapCancer <- intersect(
  sign.methy.PSM$class,
  mRNA.PSM.filter$class
)

mRNA.methy.PSM <- merge(
  sign.methy.PSM[, c("coef.sig", "class", "feature.sig")],
  mRNA.PSM.filter[, c("coef.sig", "class", "feature.sig")],
  by = c("feature.sig", "class")
)
colnames(mRNA.methy.PSM) <- c("GeneSymbol", "Type", "methy", "mRNA")

mRNA.methy.PSM[3:4][mRNA.methy.PSM[3:4] > 0] <- "High"
mRNA.methy.PSM[3:4][mRNA.methy.PSM[3:4] < 0] <- "Low"

mRNA.methy.PSMOverlap <- data.frame(
  sapply(
    split(mRNA.methy.PSM[, 3:4], mRNA.methy.PSM$Type),
    table
  )
)
mRNA.methy.PSMOverlap$class <- c(
  "high SenScore increase methy & high SenScore increase mRNA",
  "high SenScore decrease methy & high SenScore increase mRNA",
  "high SenScore increase methy & high SenScore decrease mRNA",
  "high SenScore decrease methy & high SenScore decrease mRNA"
)

mRNA.methy.PSMOverlap <- mRNA.methy.PSMOverlap[
  , c(grep("Freq", colnames(mRNA.methy.PSMOverlap)), ncol(mRNA.methy.PSMOverlap))
]
mRNA.methy.PSMOverlap <- mRNA.methy.PSMOverlap[
  , !colnames(mRNA.methy.PSMOverlap) %in% c("LIHC.Freq", "PRAD.Freq", "READ.Freq")
]

mRNA.methy.PSMOverlap[1:20] <- apply(
  mRNA.methy.PSMOverlap[1:20],
  2,
  function(x) x / sum(x)
)

mRNA.methy.PSMOverlap.m <- reshape2::melt(
  mRNA.methy.PSMOverlap,
  id.vars = "class"
)
mRNA.methy.PSMOverlap.m$class <- factor(
  mRNA.methy.PSMOverlap.m$class,
  levels = unique(mRNA.methy.PSMOverlap.m$class)[c(2, 3, 1, 4)]
)
mRNA.methy.PSMOverlap.m$variable <- gsub(
  ".Freq",
  "",
  mRNA.methy.PSMOverlap.m$variable
)

write.csv(
  mRNA.methy.PSMOverlap.m,
  file      = file.path(SummaryPSM_folder, "Distribution_of_SenScore_biased_methylation_and_mRNA_genes.csv"),
  quote     = FALSE,
  row.names = FALSE
)

pdf(
  file.path(SummaryPSM_folder, "Distribution_of_SenScore_biased_methylation_and_mRNA_genes_pie.pdf"),
  width  = 15,
  height = 4
)
ggplot(mRNA.methy.PSMOverlap.m, aes(x = factor(1), y = value, fill = factor(class))) +
  geom_bar(stat = "identity", position = "stack", color = NA) +
  coord_polar("y") +
  facet_wrap(~variable, nrow = 2) +
  theme(
    axis.text       = element_blank(),
    axis.title      = element_blank(),
    panel.background = element_blank(),
    legend.title    = element_blank(),
    axis.ticks      = element_blank(),
    strip.text.x    = element_text(color = "black", size = 11, vjust = 0),
    strip.background = element_blank(),
    legend.text     = element_text(size = 12)
  ) +
  scale_fill_manual(
    values = c("#e4ce84", "#c3556f", "#7d7db2", "#65a99e")[c(2, 4, 3, 1)],
    name   = "DNA methylation associated with gene silencing"
  )
dev.off()

mRNA.methy.PSMF <- mRNA.methy.PSM[!mRNA.methy.PSM$Type %in% c("LIHC", "READ", "PRAD"), ]
sapply(
  split(mRNA.methy.PSMF[, 3:4], mRNA.methy.PSMF$Type),
  function(x) {
    try(fisher.test(table(x))$p.value)
  }
)

fisherPval <- format.pval(
  sapply(
    split(mRNA.methy.PSMF[, 3:4], mRNA.methy.PSMF$Type),
    function(x) {
      try(fisher.test(table(x))$p.value)
    }
  ),
  digits = 1
)

names(fisherPval) <- unique(mRNA.methy.PSMF$Type)
fisherPval <- data.frame(
  variable = names(fisherPval),
  Pval     = as.character(fisherPval),
  stringsAsFactors = FALSE
)

fisherPval[,"Pval"][fisherPval[,"Pval"] != "<2e-16"] <-
  paste("= ", fisherPval[,"Pval"][fisherPval[,"Pval"] != "<2e-16"], sep = "")
fisherPval[,"Pval"][fisherPval[,"Pval"] == "<2e-16"] <-
  gsub("<", "< ", fisherPval[,"Pval"][fisherPval[,"Pval"] == "<2e-16"])

fisherPval$Pval <- paste("p ", fisherPval$Pval, sep = "")
fisherPval$y    <- 1

for (i in fisherPval$variable) {
  data_i <- mRNA.methy.PSMOverlap.m[mRNA.methy.PSMOverlap.m$variable %in% i, ]
  max_v  <- max(data_i$value) + 0.075
  fisherPval$y[fisherPval$variable %in% i] <- max_v
}

pdf(
  file.path(SummaryPSM_folder, "Distribution_of_SenScore_biased_methylation_and_mRNA_genes_barplot.pdf"),
  width  = 10,
  height = 3
)
ggplot(mRNA.methy.PSMOverlap.m, aes(x = variable, y = value, fill = factor(class))) +
  geom_bar(stat = "identity", position = "dodge", color = NA, width = 0.8) +
  annotate(
    "text",
    x     = fisherPval$variable,
    y     = 0.85,
    label = fisherPval$Pval,
    angle = 90
  ) +
  scale_x_discrete(
    limit  = sort(as.character(unique(mRNA.methy.PSMOverlap.m$variable))),
    expand = c(0.02, 0)
  ) +
  scale_y_continuous(
    limit  = c(0, 1),
    breaks = seq(0, 1, by = 0.5),
    labels = seq(0, 100, by = 50),
    expand = c(0, 0)
  ) +
  ylab("Percentage (%)") +
  theme(
    panel.background = element_blank(),
    axis.text.x      = element_text(size = 12, colour = "black", angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y      = element_text(size = 13, colour = "black"),
    axis.title.x     = element_blank(),
    axis.line        = element_line(color = "black"),
    legend.title     = element_blank(),
    legend.text      = element_text(size = 8)
  )
dev.off()