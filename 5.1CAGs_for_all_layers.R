rm(list = ls())

# --------------------------------------------------------------
# Paths
# --------------------------------------------------------------
project_home <- "results/Pancancer"  # base folder for this project
file_home    <- project_home

gene_drug_file   <- file.path(file_home, "Data", "GeneDrugInformation.csv")
CAGs_folder      <- file.path(file_home, "4.AfterPSM", "4.11CAGs")
SummaryPSM_folder <- file.path(file_home, "4.AfterPSM", "4.0SummaryPSMResult")
drug_resp_file   <- file.path(file_home, "2.Drugs", "Data", "DrugResponse.SenScoreCorrSign.tab")

if (!dir.exists(CAGs_folder)) dir.create(CAGs_folder, recursive = TRUE)

# --------------------------------------------------------------
# Clinically actionable genes – SenScore-associated molecular signatures
# --------------------------------------------------------------
gene_drugparse <- read.csv(gene_drug_file, stringsAsFactors = FALSE)

PSM.AllFF <- read.delim(
  file.path(SummaryPSM_folder, "All.signatures.summary_for_CGAs.tab"),
  stringsAsFactors = FALSE
)

PSM.All.CAG <- PSM.AllFF[PSM.AllFF$feature.sig %in% gene_drugparse$associate_genes, ]
PSM.All.CAG <- PSM.All.CAG[, c("feature.sig", "coef.sig", "class", "signatures")]
PSM.All.CAG <- PSM.All.CAG[
  !duplicated(apply(PSM.All.CAG[, c(1, 3, 4)], 1, function(x) paste(x, collapse = "_"))),
]
PSM.All.CAG[2][PSM.All.CAG[2] > 0] <- 1
PSM.All.CAG[2][PSM.All.CAG[2] < 0] <- -1
PSM.All.CAG$feature.sig <- factor(PSM.All.CAG$feature.sig, levels = unique(PSM.All.CAG$feature.sig))
PSM.All.CAG <- unique(PSM.All.CAG)

write.csv(
  PSM.All.CAG,
  file      = file.path(CAGs_folder, "PSM.All.CAG.csv"),
  quote     = FALSE,
  row.names = FALSE
)

Overlap_DrugGenes <- intersect(
  gene_drugparse$associate_genes,
  PSM.All.CAG$feature.sig
)

gene_drugOverlap <- gene_drugparse[
  gene_drugparse$associate_genes %in% Overlap_DrugGenes,
]
gene_drugOverlap$team <- factor(
  gene_drugOverlap$team,
  levels = c("immunotherapy", "chemotherapy", "hormone therapy", "target therapy")
)
gene_drugOverlap <- gene_drugOverlap[order(gene_drugOverlap$team), c(3:4, 1:2)]

# --------------------------------------------------------------
# Drug–gene bipartite layout
# --------------------------------------------------------------
gene_drugOverlap$color <- rep(
  c("#e4ce84", "#c3556f", "#7d7db2", "#65a99e"),
  times = table(gene_drugOverlap$team)
)

assocaite_genes.p <- data.frame(
  associate_genes = unique(gene_drugOverlap$associate_genes),
  locate.genes    = rev(seq(3, 100, length.out = length(unique(gene_drugOverlap$associate_genes))))
)

generic_name.p <- data.frame(
  unique(gene_drugOverlap[, c("generic_name", "color", "group")]),
  locate.drugs = rev(seq(3, 100, length.out = length(unique(gene_drugOverlap$generic_name))))
)

gene_drugOverlap.m <- merge(
  merge(gene_drugOverlap, assocaite_genes.p, by = "associate_genes"),
  generic_name.p[, c("generic_name", "locate.drugs")],
  by = "generic_name"
)

group.p <- t(
  sapply(
    split(generic_name.p[, "locate.drugs"], list(generic_name.p$group)),
    function(x) c(mean(x), length(x))
  )
)
group.p <- data.frame(group.p)
group.p$group <- rownames(group.p)
group.p <- merge(
  group.p,
  unique(generic_name.p[, c("group", "color")]),
  by = "group"
)

group.pp <- group.p[group.p$X2 >= 2, ]
group.pp$Ystart <- apply(
  group.pp[, c("X1", "X2")],
  1,
  function(x) x[1] - (x[2] - 2) / 2 * 1.15 - 1
)
group.pp$Yend <- apply(
  group.pp[, c("X1", "X2")],
  1,
  function(x) x[1] + (x[2] - 2) / 2 * 1.15 + 1
)

generic_name.p$generic_name <- as.character(generic_name.p$generic_name)
generic_name.p[,"generic_name"][
  generic_name.p[,"generic_name"] == "paclitaxel,paclitaxel protein-bound particles(albumin-bound),"
] <- "paclitaxel"

library(ggplot2)

pdf(
  file.path(CAGs_folder, "actionable_drug_interaction.pdf"),
  width  = 7,
  height = 10
)
ggplot(generic_name.p) +
  geom_text(
    aes(color = color, x = 4, y = locate.drugs, label = generic_name),
    hjust = 1,
    size  = 3
  ) +
  geom_text(
    data = assocaite_genes.p,
    aes(x = 7, y = locate.genes, label = associate_genes),
    hjust = 0,
    size  = 2.5
  ) +
  geom_text(
    data = group.p,
    aes(x = 1.22, y = X1, label = group),
    size  = 3.5,
    hjust = 1
  ) +
  scale_x_continuous(limit = c(-2, 9)) +
  geom_segment(
    aes(
      x = 4, y = locate.drugs,
      xend = 6.95, yend = locate.genes,
      color = color
    ),
    data = gene_drugOverlap.m
  ) +
  geom_segment(
    aes(
      x = 1.3, y = Ystart,
      xend = 1.3, yend = Yend,
      color = color
    ),
    data = group.pp
  ) +
  geom_segment(
    aes(
      x = 1.3, y = Ystart,
      xend = 1.52, yend = Ystart,
      color = color
    ),
    data = group.pp
  ) +
  geom_segment(
    aes(
      x = 1.3, y = Yend,
      xend = 1.52, yend = Yend,
      color = color
    ),
    data = group.pp
  ) +
  scale_color_manual(
    limits = c("#e4ce84", "#c3556f", "#7d7db2", "#65a99e"),
    values = c("#e4ce84", "#c3556f", "#7d7db2", "#65a99e"),
    guide  = FALSE
  ) +
  theme(
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.title       = element_blank(),
    axis.text        = element_blank(),
    axis.ticks       = element_blank()
  )
dev.off()

# --------------------------------------------------------------
# Point heatmap of actionable genes x cancer x layer
# --------------------------------------------------------------
PSM.All.CAG.m <- PSM.All.CAG[
  PSM.All.CAG$feature.sig %in% unique(gene_drugOverlap$associate_genes),
]
cancerconsider.p <- rev(sort(table(PSM.All.CAG.m$class)[table(PSM.All.CAG.m$class) > 0]))

PSM.All.CAG.m1 <- unique(PSM.All.CAG.m)
PSM.All.CAG.m1$colCluster <- paste(PSM.All.CAG.m1$signatures, PSM.All.CAG.m1$coef.sig, sep = "_")
PSM.All.CAG.m1$Cluster    <- paste(PSM.All.CAG.m1$feature.sig, PSM.All.CAG.m1$class, sep = "_")
PSM.All.CAG.m1 <- PSM.All.CAG.m1[
  !duplicated(paste(PSM.All.CAG.m1$feature.sig, PSM.All.CAG.m1$class, PSM.All.CAG.m1$signatures, sep = "_")),
]

sss_y_label <- rev(unique(gene_drugOverlap$associate_genes))
sss_x_label <- names(cancerconsider.p)

MutipleLayers <- table(PSM.All.CAG.m1$Cluster)
TwoLayers    <- MutipleLayers[MutipleLayers == 2]
ThreeLayers  <- MutipleLayers[MutipleLayers == 3]
OneLayer     <- MutipleLayers[MutipleLayers == 1]

OneLayerAc <- PSM.All.CAG.m1[PSM.All.CAG.m1$Cluster %in% names(OneLayer), ]

TwoLayersAc <- PSM.All.CAG.m1[PSM.All.CAG.m1$Cluster %in% names(TwoLayers), ]
TwoLayersAc <- TwoLayersAc[order(TwoLayersAc$feature.sig), ]

TwoLayersAc1      <- TwoLayersAc[seq(1, nrow(TwoLayersAc) - 1, by = 2), ]
TwoLayersAc1$x    <- sapply(TwoLayersAc1$class, function(x) grep(x, sss_x_label))
TwoLayersAc1$y    <- sapply(TwoLayersAc1$feature.sig, function(x) match(x, sss_y_label))
TwoLayersAc1$x_center <- TwoLayersAc1$x - 0.3

TwoLayersAc2      <- TwoLayersAc[seq(2, nrow(TwoLayersAc), by = 2), ]
TwoLayersAc2$x    <- sapply(TwoLayersAc2$class, function(x) grep(x, sss_x_label))
TwoLayersAc2$x_center <- TwoLayersAc2$x + 0.3

ThreeLayersAc <- PSM.All.CAG.m1[PSM.All.CAG.m1$Cluster %in% names(ThreeLayers), ]
ThreeLayersAc <- ThreeLayersAc[order(ThreeLayersAc$feature.sig), ]

ThreeLayersAc1      <- ThreeLayersAc[seq(1, nrow(ThreeLayersAc) - 2, by = 3), ]
ThreeLayersAc1$x    <- sapply(ThreeLayersAc1$class, function(x) grep(x, sss_x_label))
ThreeLayersAc1$y    <- sapply(ThreeLayersAc1$feature.sig, function(x) match(x, sss_y_label))
ThreeLayersAc1$x_center <- ThreeLayersAc1$x - 0.35

ThreeLayersAc2      <- ThreeLayersAc[seq(2, nrow(ThreeLayersAc) - 1, by = 3), ]
ThreeLayersAc2$x    <- sapply(ThreeLayersAc2$class, function(x) grep(x, sss_x_label))
ThreeLayersAc2$y    <- sapply(ThreeLayersAc2$feature.sig, function(x) match(x, sss_y_label))
ThreeLayersAc2$x_center <- ThreeLayersAc2$x

ThreeLayersAc3      <- ThreeLayersAc[seq(3, nrow(ThreeLayersAc), by = 3), ]
ThreeLayersAc3$x    <- sapply(ThreeLayersAc3$class, function(x) grep(x, sss_x_label))
ThreeLayersAc3$y    <- sapply(ThreeLayersAc3$feature.sig, function(x) match(x, sss_y_label))
ThreeLayersAc3$x_center <- ThreeLayersAc3$x + 0.35

AllXY <- data.frame(
  class       = rep(unique(PSM.All.CAG.m1$class), times = length(unique(PSM.All.CAG.m1$feature.sig))),
  feature.sig = rep(unique(PSM.All.CAG.m1$feature.sig), each = length(unique(PSM.All.CAG.m1$class)))
)

library(wesanderson)
ClinicalUse <- PSM.All.CAG.m1

pdf(
  file.path(CAGs_folder, "CAGs_Fill_GeneIsTargetInRelatedCancer_point.pdf"),
  width  = 5.5,
  height = 10.5
)
ggplot(ClinicalUse) +
  geom_point(
    data = OneLayerAc,
    aes(
      x    = class,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  scale_color_manual(
    limits = c(-1, 1),
    values = c("#6DA3C2", "#DD5C3C"),
    labels = c("SenScore-low", "SenScore-high"),
    name   = "",
    guide  = FALSE
  ) +
  scale_fill_manual(
    limits = c(-1, 1),
    values = c("#6DA3C2", "#DD5C3C"),
    labels = c("SenScore-low", "SenScore-high"),
    name   = "",
    guide  = FALSE
  ) +
  scale_shape_manual(
    limits  = c("mRNA", "Protein", "Methylation", "Mutation", "SCNA"),
    values  = c(21, 22, 24, 25, 23),
    labels  = c("mRNA", "Protein", "Methylation", "Mutation", "CNA"),
    name    = ""
  ) +
  scale_y_discrete(
    limit  = rev(unique(gene_drugOverlap$associate_genes)),
    expand = c(0.01, 0.01)
  ) +
  scale_x_discrete(limit = names(cancerconsider.p)) +
  theme(
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.title       = element_blank(),
    axis.text.y      = element_text(size = 6, colour = "black"),
    axis.text.x      = element_text(size = 9, colour = "black", hjust = 0.5, angle = 90, vjust = 0),
    axis.ticks       = element_blank(),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 10, face = "bold"),
    legend.key       = element_rect(fill = "white", colour = "white"),
    legend.position  = "top",
    legend.direction = "horizontal"
  ) +
  geom_point(
    data = ThreeLayersAc1,
    aes(
      x    = x_center,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  geom_point(
    data = ThreeLayersAc2,
    aes(
      x    = x_center,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  geom_point(
    data = ThreeLayersAc3,
    aes(
      x    = x_center,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  geom_point(
    data = TwoLayersAc1,
    aes(
      x    = x_center,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  geom_point(
    data = TwoLayersAc2,
    aes(
      x    = x_center,
      y    = feature.sig,
      shape = factor(signatures),
      col   = factor(coef.sig),
      fill  = factor(coef.sig)
    ),
    size = 1.2
  ) +
  geom_tile(
    data  = AllXY,
    aes(x = class, y = feature.sig),
    fill  = NA,
    color = "lightgray"
  )
dev.off()

# --------------------------------------------------------------
# Overlap of multiple molecular levels (Venn per cancer)
# --------------------------------------------------------------
library(venn)
library(gridExtra)
library(grid)
library(gridBase)

pdf(
  file.path(CAGs_folder, "Molecular_levels_overlap.pdf"),
  width  = 10,
  height = 10
)
layout(matrix(1:20, 4, byrow = TRUE))

for (i in sort(as.character(unique(PSM.All.CAG$class)))) {
  sub <- PSM.All.CAG[PSM.All.CAG$class == i, ]
  MolecularList <- list()
  signature <- c("Mutation", "SCNA", "mRNA", "Methylation", "Protein")
  names(signature) <- signature
  for (j in signature) {
    MolecularList[[j]] <- as.character(sub[sub$signatures == j, "feature.sig"])
  }
  venn::venn(MolecularList, ilab = TRUE, zcolor = "style", cexil = 1.5, cexsn = 1.3)
  mtext(side = 3, i, line = -2.5, cex = 1.2, adj = 0)
}
dev.off()

# --------------------------------------------------------------
# Counts of molecular signatures in actionable genes
# --------------------------------------------------------------
Count <- sapply(
  split(PSM.All.CAG[, "feature.sig"], list(PSM.All.CAG$class, PSM.All.CAG$signatures)),
  function(x) length(x)
)
Count <- data.frame(Count)
Count$class     <- data.frame(do.call(rbind, strsplit(rownames(Count), "\\.")))$X1
Count$signature <- data.frame(do.call(rbind, strsplit(rownames(Count), "\\.")))$X2
Count$signature <- factor(
  Count$signature,
  levels = rev(c("mRNA", "Protein", "Methylation", "SCNA", "Mutation"))
)
Count_X <- table(PSM.All.CAG$class)[rev(order(table(PSM.All.CAG$class)))]

pdf(
  file.path(CAGs_folder, "Counts_of_molecular_alterations_in_actionable_genes.pdf"),
  width  = 6,
  height = 6
)
ggplot(Count, aes(x = class, y = Count, fill = signature)) +
  geom_bar(width = 0.9, stat = "identity") +
  coord_polar(theta = "y") +
  xlab("") + ylab("") +
  scale_x_discrete(limits = rev(names(Count_X))) +
  scale_fill_manual(
    limits = c("mRNA", "Protein", "Methylation", "SCNA", "Mutation"),
    values = RColorBrewer::brewer.pal(5, "Set1"),
    labels = c("mRNA", "Protein", "DNA methylation", "SCNA", "Mutation"),
    name   = "Signature"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 90, by = 30)
  ) +
  annotate(
    "text",
    hjust = 1,
    size  = 3,
    x     = names(Count_X),
    y     = 0,
    label = paste(names(Count_X), "(", Count_X, ")", sep = "")
  ) +
  theme_minimal() +
  theme(
    legend.position       = c(0.5, 0.36),
    legend.title          = element_text(size = 12),
    panel.grid.major      = element_blank(),
    panel.grid.minor      = element_blank(),
    axis.text             = element_blank(),
    axis.ticks            = element_blank()
  )
dev.off()

# --------------------------------------------------------------
# Drug response: CAG-related drugs vs SenScore
# --------------------------------------------------------------
DrugResponse.SenScoreCorrSign <- read.delim(
  drug_resp_file,
  stringsAsFactors = FALSE
)

GDSC_CAGsDrugsOverlap <- data.frame(
  GDSC = c(
    intersect(
      tolower(DrugResponse.SenScoreCorrSign$Drug),
      generic_name.p$generic_name
    ),
    "pf.02341066", "ap.24534", "azd.2281", "gdc0941", "bibw2992", "pd.0332991"
  ),
  CAGs = c(
    intersect(
      tolower(DrugResponse.SenScoreCorrSign$Drug),
      generic_name.p$generic_name
    ),
    "crizotinib", "ponatinib", "olaparib", "vismodegib", "afatinib", "palbociclib"
  )
)

GDSC_CAGsDrugsOverlapSen <- DrugResponse.SenScoreCorrSign[
  tolower(DrugResponse.SenScoreCorrSign$Drug) %in% GDSC_CAGsDrugsOverlap$GDSC,
]
GDSC_CAGsDrugsOverlapSen$Drug <- tolower(GDSC_CAGsDrugsOverlapSen$Drug)
GDSC_CAGsDrugsOverlapSen <- GDSC_CAGsDrugsOverlapSen[
  abs(GDSC_CAGsDrugsOverlapSen$estimate) >= 0.1,
  c(1:6, 11)
] %>% unique()

GDSC_CAGsDrugsOverlapSenCount <- sapply(
  split(GDSC_CAGsDrugsOverlapSen[, "Sign"], GDSC_CAGsDrugsOverlapSen$Drug),
  function(x) c(length(x[x == "Pos"]), length(x[x == "Neg"]))
)
GDSC_CAGsDrugsOverlapSenCount <- data.frame(t(GDSC_CAGsDrugsOverlapSenCount))
colnames(GDSC_CAGsDrugsOverlapSenCount) <- c("Sensitivity", "Resistance")
GDSC_CAGsDrugsOverlapSenCount$GDSC <- rownames(GDSC_CAGsDrugsOverlapSenCount)

GDSC_CAGsDrugsOverlapSenCount <- merge(
  GDSC_CAGsDrugsOverlap,
  GDSC_CAGsDrugsOverlapSenCount,
  by = "GDSC"
)
GDSC_CAGsDrugsOverlapSenCount <- merge(
  GDSC_CAGsDrugsOverlapSenCount,
  generic_name.p,
  by.x = "CAGs",
  by.y = "generic_name",
  all.y = TRUE
)
GDSC_CAGsDrugsOverlapSenCount[is.na(GDSC_CAGsDrugsOverlapSenCount)] <- 0

GDSC_CAGsDrugsOverlapSenCount.m <- reshape2::melt(
  GDSC_CAGsDrugsOverlapSenCount,
  id.vars     = "CAGs",
  measure.var = c("Sensitivity", "Resistance")
)

write.table(
  GDSC_CAGsDrugsOverlapSen,
  file      = file.path(CAGs_folder, "GDSC_CAGsDrugsOverlapSenScore.tab"),
  row.names = FALSE,
  quote     = FALSE,
  sep       = "\t"
)
GDSC_CAGsDrugsOverlapSen <- read.delim(
  file.path(CAGs_folder, "GDSC_CAGsDrugsOverlapSenScore.tab"),
  stringsAsFactors = FALSE
)

pdf(
  file.path(CAGs_folder, "CAGs_related_drugs_associated_with_SenScore.pdf"),
  width  = 10,
  height = 3
)
ggplot(GDSC_CAGsDrugsOverlapSenCount.m) +
  geom_bar(
    aes(x = CAGs, y = value, fill = variable),
    color = NA,
    stat  = "identity"
  ) +
  scale_x_discrete(
    limit = GDSC_CAGsDrugsOverlapSenCount[
      rev(order(GDSC_CAGsDrugsOverlapSenCount$locate.drugs)), "CAGs"
    ]
  ) +
  scale_fill_manual(
    limits = c("Sensitivity", "Resistance"),
    values = c("magenta", "green"),
    guide  = FALSE
  ) +
  theme(
    panel.background = element_blank(),
    panel.grid       = element_blank(),
    axis.title       = element_blank(),
    axis.text.x      = element_text(color = "black", angle = 90, size = 8),
    axis.ticks       = element_line(color = "black"),
    axis.line        = element_line(color = "black")
  )
dev.off()

y_label <- names(
  table(GDSC_CAGsDrugsOverlapSen$cancer_types)[
    order(table(GDSC_CAGsDrugsOverlapSen$cancer_types))
  ]
)

library(dplyr)
library(magrittr)

GDSC_CAGsDrugsOverlapSen_count <- sapply(
  split(
    GDSC_CAGsDrugsOverlapSen[, "estimate"],
    list(GDSC_CAGsDrugsOverlapSen$Drug)
  ),
  function(x) c(length(x[x > 0]), length(x[x < 0]))
) %>%
  t() %>%
  data.frame() %>%
  setNames(c("Resistant", "Sensitive")) %>%
  dplyr::mutate(Drug = row.names(.)) %>%
  dplyr::inner_join(
    unique(GDSC_CAGsDrugsOverlapSen[, c("Drug", "TARGET.PATHWAY")]),
    by = "Drug"
  ) %>%
  dplyr::arrange(TARGET.PATHWAY, Resistant - Sensitive)

pdf(
  file.path(CAGs_folder, "CAGs_related_drugs_vs_SenScore_points_by_pathway.pdf"),
  width  = 6,
  height = 4.5
)
ggplot(GDSC_CAGsDrugsOverlapSen, aes(x = Drug, y = cancer_types)) +
  geom_point(aes(size = -log10(FDR + 10^-10), col = estimate)) +
  scale_color_gradient2(
    limit     = c(-0.6, 0.6),
    low       = "green",
    mid       = "white",
    high      = "magenta",
    midpoint  = 0,
    na.value  = "white",
    breaks    = seq(-0.5, 0.5, length.out = 3),
    labels    = seq(-0.5, 0.5, length.out = 3),
    name      = "Corr."
  ) +
  scale_size_continuous(
    limit  = c(-log10(0.05), 10),
    range  = c(0.5, 6),
    breaks = c(-log10(0.05), 5, 10),
    labels = c("0.05", "1e-5", "1e-10"),
    name   = "p"
  ) +
  scale_y_discrete(limit = y_label, expand = c(0.05, 0.05)) +
  scale_x_discrete(
    limit  = GDSC_CAGsDrugsOverlapSen_count$Drug,
    expand = c(0.02, 0.01)
  ) +
  coord_fixed() +
  theme(
    panel.background = element_rect(colour = "black", fill = "white"),
    panel.grid       = element_line(colour = "grey", linetype = "dashed"),
    panel.grid.major = element_line(colour = "grey", linetype = "dashed", size = 0.2),
    axis.title       = element_blank(),
    axis.text.y      = element_text(size = 11, colour = "black"),
    axis.text.x      = element_text(size = 10, colour = "black", angle = 90, hjust = 1, vjust = 0.5),
    axis.ticks       = element_line(color = "black"),
    legend.text      = element_text(size = 10),
    legend.title     = element_text(size = 12),
    legend.key       = element_rect(fill = "white", colour = "black")
  )
dev.off()

GDSC_CAGsDrugsOverlapSen_count.m <- reshape2::melt(
  GDSC_CAGsDrugsOverlapSen_count,
  id.vars      = "Drug",
  measure.vars = c("Resistant", "Sensitive")
)

pdf(
  file.path(CAGs_folder, "CAGs_related_drugs_vs_SenScore_counts_by_pathway.pdf"),
  width  = 6,
  height = 2
)
ggplot(
  GDSC_CAGsDrugsOverlapSen_count.m,
  aes(x = Drug, fill = factor(variable), y = value)
) +
  geom_bar(stat = "identity", color = NA, width = 0.5) +
  scale_fill_manual(
    limits = c("Resistant", "Sensitive"),
    values = c("magenta", "green"),
    guide  = FALSE
  ) +
  scale_y_continuous(
    limit  = c(-0.1, 7),
    expand = c(0, 0),
    breaks = seq(0, 6, length.out = 3)
  ) +
  scale_x_discrete(
    limit  = GDSC_CAGsDrugsOverlapSen_count$Drug,
    expand = c(0.02, 0.01)
  ) +
  theme(
    panel.background   = element_rect(colour = "black", fill = "white", size = 1),
    panel.grid.major.y = element_line(linetype = "dashed", color = "lightgray"),
    panel.grid.major.x = element_blank(),
    axis.title         = element_blank(),
    axis.text.y        = element_text(size = 14, colour = "black"),
    axis.text.x        = element_blank(),
    axis.ticks.x       = element_blank(),
    legend.text        = element_text(size = 12),
    legend.title       = element_text(size = 14),
    legend.key         = element_rect(fill = "white", colour = "black")
  )
dev.off()

PathwayCount <- data.frame(table(GDSC_CAGsDrugsOverlapSen_count$TARGET.PATHWAY))

pdf(
  file.path(CAGs_folder, "CAGs_related_drugs_vs_SenScore_pathway.pdf"),
  width  = 4,
  height = 8
)
ggplot(PathwayCount, aes(x = 1, y = Freq)) +
  geom_bar(aes(fill = Var1), position = "stack", stat = "identity") +
  scale_fill_manual(values = RColorBrewer::brewer.pal(9, "Paired")) +
  theme(
    panel.background   = element_blank(),
    panel.grid.major   = element_line(colour = "grey", linetype = "dashed", size = 0.05),
    axis.title         = element_blank(),
    axis.text          = element_blank(),
    axis.ticks         = element_blank(),
    legend.text        = element_text(size = 10),
    legend.title       = element_text(size = 12),
    legend.key         = element_rect(fill = "white", colour = "black")
  )
dev.off()