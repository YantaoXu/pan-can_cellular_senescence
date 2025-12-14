rm(list = ls())
options(stringsAsFactors = FALSE)

library(GSVA)
library(openxlsx)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(homologene)

proj_home    <- "E:/Projects/IND_project/Aging_MC"
val_res_dir  <- file.path(proj_home, "Res/Pancancer/6.ValidationData")
geo_data_dir <- file.path(proj_home, "Data/GEO_validation")
sig_file     <- file.path(proj_home, "Data/Signature_final.xlsx")

if (!dir.exists(val_res_dir)) dir.create(val_res_dir, recursive = TRUE)
setwd(val_res_dir)

sig_df <- openxlsx::read.xlsx(
  sig_file,
  sheet    = 3,
  startRow = 2,
  colNames = TRUE
)

make_genelist_human <- function(df) {
  list(
    pro  = df[df$Direction %in% "promote ", "Genes"],
    anti = df[df$Direction %in% "inhibit",   "Genes"]
  )
}

make_genelist_mouse <- function(df) {
  h2m <- human2mouse(df$Genes)
  df2 <- merge(df, h2m, by.x = "Genes", by.y = "humanGene")
  list(
    pro  = df2[df2$Direction %in% "promote ", "mouseGene"],
    anti = df2[df2$Direction %in% "inhibit",   "mouseGene"]
  )
}

compute_sen_score <- function(expr_mat,
                              genelist,
                              group_vec,
                              pdf_file,
                              plot_title) {
  es <- GSVA::gsva(as.matrix(expr_mat), genelist, method = "ssgsea")
  df <- t(es) %>% data.frame()
  df$DPI       <- df$pro - df$anti
  df$DPI_scale <- as.numeric(scale(df$DPI))
  df$Group     <- group_vec
  
  print(wilcox.test(DPI_scale ~ Group, df)$p.value)
  print(t.test(DPI_scale ~ Group, df)$p.value)
  
  pdf(pdf_file, width = 4, height = 5)
  p <- ggplot(df, aes(x = Group, y = DPI_scale, fill = Group)) +
    geom_boxplot(width = 0.4, outlier.shape = NA) +
    geom_jitter(shape = 16, position = position_jitter(0.15), alpha = 1, size = 3) +
    geom_violin(alpha = 0.3, width = 0.8) +
    scale_x_discrete(limits = c("Control", "Sensescence")) +
    ggpubr::stat_compare_means(
      method      = "wilcox.test",
      comparisons = list(c("Control", "Sensescence")),
      label       = "p.format",
      size        = 3
    ) +
    ylab("Senescence score") +
    labs(title = plot_title) +
    scale_fill_manual(
      limits = c("Control", "Sensescence"),
      values = c("#65a99e", "#c3556f"),
      name   = "",
      guide  = FALSE
    ) +
    theme(
      panel.background   = element_rect(colour = NA, fill = "white", size = 0.5),
      panel.grid.major   = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.spacing      = unit(0.1, "line"),
      axis.text.x        = element_text(color = "black", angle = 45, hjust = 1, vjust = 1),
      axis.title.y       = element_text(size = 12, color = "black"),
      axis.title.x       = element_blank(),
      axis.text.y        = element_text(size = 10, color = "black"),
      axis.line          = element_line(),
      axis.ticks.x       = element_blank(),
      axis.ticks.length  = unit(0.15, "cm"),
      strip.text         = element_text(size = 10),
      strip.background   = element_rect(fill = NA),
      legend.position    = "bottom"
    )
  print(p)
  dev.off()
  
  invisible(df)
}

load_GSE229264 <- function() {
  f <- file.path(geo_data_dir, "GSE229264_2022HC196_RNA-seq_Result_DiffExpGenes.xlsx")
  d <- readxl::read_xlsx(f, sheet = 4)
  d <- as.data.frame(d[, -c(2:10, 23:31)])
  colnames(d) <- d[1, ]
  d <- d[!duplicated(d$`Gene Symbol`), ]
  rownames(d) <- d[, 1]
  d <- d[-1, -1]
  rn <- rownames(d)
  d  <- apply(d, 2, as.numeric) %>% as.data.frame()
  rownames(d) <- rn
  d
}

load_GSE223037 <- function() {
  f <- file.path(geo_data_dir, "GSE223037_Senescence_RNAseq_normalized_counts.csv")
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!duplicated(d$GeneSymbol), ]
  rownames(d) <- d$GeneSymbol
  d <- d[, -c(1:2)]
  d[, 1:6]
}

load_GSE222984_MDA <- function() {
  f <- file.path(geo_data_dir, "GSE222984_MDA-MB-231.csv")
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!duplicated(d$Gene.symbol), ]
  rownames(d) <- d$Gene.symbol
  d <- d[, -c(1:2)]
  d
}

load_GSE222984_MCF7 <- function() {
  f <- file.path(geo_data_dir, "GSE222984_MCF-7.csv")
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!duplicated(d$Gene.symbol), ]
  rownames(d) <- d$Gene.symbol
  d <- d[, -c(1:2)]
  d
}

load_GSE198396 <- function() {
  f <- file.path(geo_data_dir, "GSE198396_FPKM.xlsx")
  d <- readxl::read_xlsx(f) %>% as.data.frame()
  d <- d[!duplicated(d$gene_id), ]
  rownames(d) <- d$gene_id
  d <- d[, -c(1:2)]
  d
}

load_GSE196019 <- function() {
  f <- file.path(geo_data_dir, "GSE196019_18312R_raw_counts.txt")
  d <- read.table(f, stringsAsFactors = FALSE)
  colnames(d) <- d[1, ]
  d <- d[-1, ]
  id_conv <- bitr(d$geneid, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Mm.eg.db)
  d2 <- merge(id_conv, d, by.x = "ENSEMBL", by.y = "geneid")
  d2 <- d2[!duplicated(d2$SYMBOL), ]
  rownames(d2) <- d2$SYMBOL
  d2 <- d2[, -c(1:2)]
  rn <- rownames(d2)
  d2 <- apply(d2, 2, as.numeric) %>% as.data.frame()
  rownames(d2) <- rn
  d2
}

load_GSE182410 <- function() {
  f <- file.path(geo_data_dir, "GSE182410_TPM_countmatrix.csv")
  d <- read.csv(f, stringsAsFactors = FALSE)
  id_conv <- bitr(d$X, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
  d2 <- merge(id_conv, d, by.x = "ENSEMBL", by.y = "X")
  d2 <- d2[!duplicated(d2$SYMBOL), ]
  rownames(d2) <- d2$SYMBOL
  d2 <- d2[, -c(1:2)]
  d2 <- d2[, grep("WT", colnames(d2))]
  d2
}

load_GSE186200 <- function() {
  f <- file.path(geo_data_dir, "GSE186200_Read_counts_DA3_Proliferating_Senescent_Escaped.txt")
  d <- read.table(f, stringsAsFactors = FALSE)
  colnames(d) <- d[1, ]
  d <- d[-1, ]
  id_conv <- bitr(d$GeneID, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Mm.eg.db)
  d2 <- merge(id_conv, d, by.x = "ENSEMBL", by.y = "GeneID")
  d2 <- d2[!duplicated(d2$SYMBOL), ]
  rownames(d2) <- d2$SYMBOL
  d2 <- d2[, -c(1:2)]
  rn <- rownames(d2)
  d2 <- apply(d2, 2, as.numeric) %>% as.data.frame()
  rownames(d2) <- rn
  d2
}

load_GSE221104 <- function() {
  raw_dir <- file.path(geo_data_dir, "GSE221104_RAW")
  files   <- list.files(raw_dir, full.names = TRUE)
  d <- read.table(files[1], stringsAsFactors = FALSE)
  for (i in files[-1]) {
    tmp <- read.table(i, stringsAsFactors = FALSE)[, 2, drop = FALSE]
    d   <- cbind(d, tmp)
  }
  colnames(d) <- d[1, ]
  d <- d[-1, ]
  id_conv <- bitr(d$Tracking_ID, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
  d2 <- merge(id_conv, d, by.x = "ENSEMBL", by.y = "Tracking_ID")
  d2 <- d2[!duplicated(d2$SYMBOL), ]
  rownames(d2) <- d2$SYMBOL
  d2 <- d2[, -c(1:2)]
  rn <- rownames(d2)
  d2 <- apply(d2, 2, as.numeric) %>% as.data.frame()
  rownames(d2) <- rn
  d2
}

configs <- list(
  GSE229264 = list(
    loader      = load_GSE229264,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 9)),
    pdf         = file.path(val_res_dir, "GSE229264_MCF7_cellline.pdf"),
    title       = "GSE229264\n(MCF-7 breast cancer cell line)"
  ),
  GSE223037 = list(
    loader      = load_GSE223037,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 3)),
    pdf         = file.path(val_res_dir, "GSE223037_A549_cellline.pdf"),
    title       = "GSE223037\n(A549 NSCLC cell line)"
  ),
  GSE222984_MDA = list(
    loader      = load_GSE222984_MDA,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 6)),
    pdf         = file.path(val_res_dir, "GSE222984_MDA-MB-231_cellline.pdf"),
    title       = "GSE222984\n(MDA-MB-231 breast cancer cell line)"
  ),
  GSE222984_MCF7 = list(
    loader      = load_GSE222984_MCF7,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 6)),
    pdf         = file.path(val_res_dir, "GSE222984_MCF-7_cellline.pdf"),
    title       = "GSE222984\n(MCF-7 breast cancer cell line)"
  ),
  GSE198396 = list(
    loader      = load_GSE198396,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 6)),
    pdf         = file.path(val_res_dir, "GSE198396_HCA2_cellline.pdf"),
    title       = "GSE198396\n(HCA2 fibroblast cell line)"
  ),
  GSE196019 = list(
    loader      = load_GSE196019,
    genelist    = make_genelist_mouse(sig_df),
    group       = rep(c("Control", "Sensescence", "Control", "Sensescence"),
                      times = c(3, 3, 4, 4)),
    pdf         = file.path(val_res_dir, "GSE196019_mus_cardiac.pdf"),
    title       = "GSE196019\n(Mus musculus cardiac)"
  ),
  GSE182410 = list(
    loader      = load_GSE182410,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(17, 4)),
    pdf         = file.path(val_res_dir, "GSE182410_homo_fibroblast.pdf"),
    title       = "GSE182410\n(Homo sapiens primary fibroblast)"
  ),
  GSE186200 = list(
    loader      = load_GSE186200,
    genelist    = make_genelist_mouse(sig_df),
    group       = rep(c("Control", "Sensescence", "Control"), times = c(3, 3, 3)),
    pdf         = file.path(val_res_dir, "GSE186200_DA3-EPOR_cellline.pdf"),
    title       = "GSE186200\n(DA3-EPOR leukemia cell line)"
  ),
  GSE221104 = list(
    loader      = load_GSE221104,
    genelist    = make_genelist_human(sig_df),
    group       = rep(c("Control", "Sensescence"), times = c(3, 6)),
    pdf         = file.path(val_res_dir, "GSE221104_WI-38_cellline.pdf"),
    title       = "GSE221104\n(WI-38 fibroblast cell line)"
  )
)

for (nm in names(configs)) {
  cfg  <- configs[[nm]]
  expr <- cfg$loader()
  if (ncol(expr) != length(cfg$group)) {
    stop(paste0("Sample number mismatch for ", nm))
  }
  compute_sen_score(
    expr_mat   = expr,
    genelist   = cfg$genelist,
    group_vec  = cfg$group,
    pdf_file   = cfg$pdf,
    plot_title = cfg$title
  )
}