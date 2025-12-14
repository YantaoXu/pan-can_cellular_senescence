rm(list = ls())

# packages
library(magrittr)
library(survival)
library(survminer)
library(tidyr)
library(dplyr)
library(openxlsx)
library(GSVA)
library(readr)
library(ggplot2)
library(plyr)

options(stringsAsFactors = FALSE)

# paths (modify to your own relative paths)
data_home <- "data/"       # expression, signatures, etc.
res_home  <- "results/"    # output results

if (!dir.exists(res_home)) dir.create(res_home, recursive = TRUE)

setwd(res_home)

# ------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------
my.wilcox.test <- function(...) {
  obj <- try(wilcox.test(...), silent = TRUE)
  if (is(obj, "try-error")) {
    return(NA)
  } else {
    return(obj$p.value)
  }
}

my.cor.test <- function(...) {
  obj <- try(cor.test(...), silent = TRUE)
  if (is(obj, "try-error")) {
    return(c(NA, NA))
  } else {
    return(obj[c("estimate", "p.value")])
  }
}

# ------------------------------------------------------------------
# Part 1: Build senescence scoring system (GSVA)
# ------------------------------------------------------------------

expr <- readRDS(file.path(data_home, "pancan33_expr.rds.gz"))

group <- openxlsx::read.xlsx(
  file.path(data_home, "Signature_final.xlsx"),
  sheet = 3,
  startRow = 2,
  colNames = TRUE
)

genelist <- list(
  pro  = group[group$Direction %in% "promote ", ]$Genes,
  anti = group[group$Direction %in% "inhibit", ]$Genes
)

save(genelist, file = file.path(data_home, "genelist.RData"))

senescence_GSVA1 <- expr %>%
  dplyr::mutate(
    senescence_GSVAscore = purrr::map(
      .x = expr,
      .f = function(.x) {
        data <- .x %>% data.frame()
        data <- data[data$symbol != "?", ]
        data <- data[!duplicated(data$symbol), ]
        rownames(data) <- data$symbol
        data <- data[, !colnames(data) %in% c("symbol", "entrez_id")]
        data1 <- as.matrix(data)
        data_ES <- GSVA::gsva(data1, genelist, method = "ssgsea")
        data_ES <- t(data_ES) %>% data.frame()
        data_ES$FPI <- data_ES$pro - data_ES$anti
        return(data_ES)
      }
    )
  ) %>%
  dplyr::select(-expr)

readr::write_rds(
  senescence_GSVA1,
  path = file.path(res_home, "senescence_ssgsea_Pancancer.rds.gz")
)

# ------------------------------------------------------------------
# Part 2: Correlation with other senescence-related scores
# ------------------------------------------------------------------

rm(list = ls())

library(magrittr)
library(survival)
library(survminer)
library(tidyr)
library(dplyr)
library(openxlsx)
library(GSVA)
library(readr)
library(ggplot2)
library(plyr)

options(stringsAsFactors = FALSE)

data_home <- "data/"
res_home  <- "results/"

if (!dir.exists(res_home)) dir.create(res_home, recursive = TRUE)
setwd(res_home)

my.wilcox.test <- function(...) {
  obj <- try(wilcox.test(...), silent = TRUE)
  if (is(obj, "try-error")) {
    return(NA)
  } else {
    return(obj$p.value)
  }
}

my.cor.test <- function(...) {
  obj <- try(cor.test(...), silent = TRUE)
  if (is(obj, "try-error")) {
    return(c(NA, NA))
  } else {
    return(obj[c("estimate", "p.value")])
  }
}

expr <- readRDS(file.path(data_home, "pancan33_expr.rds.gz"))

group <- openxlsx::read.xlsx(
  file.path(data_home, "Signature_final.xlsx"),
  sheet = 3,
  startRow = 2,
  colNames = TRUE
)

# NOTE: Fridman, Wu, Nat_stem should be defined or loaded before this section
# e.g. load(file.path(data_home, "other_signatures.RData"))
# and they should be gene sets compatible with GSVA::gsva

genelist <- list(
  pro      = group[group$Direction %in% "promote ", ]$Genes,
  anti     = group[group$Direction %in% "inhibit", ]$Genes,
  Fridman  = Fridman,
  Wu       = Wu,
  Nat_stem = Nat_stem
)

senescence_GSVA_all <- expr %>%
  dplyr::mutate(
    senescence_GSVAscore = purrr::map(
      .x = expr,
      .f = function(.x) {
        data <- .x %>% data.frame()
        data <- data[data$symbol != "?", ]
        data <- data[!duplicated(data$symbol), ]
        rownames(data) <- data$symbol
        data <- data[, !colnames(data) %in% c("symbol", "entrez_id")]
        data1 <- as.matrix(data)
        data_ES <- GSVA::gsva(data1, genelist, method = "ssgsea")
        data_ES <- t(data_ES) %>% data.frame()
        data_ES$FPI <- data_ES$pro - data_ES$anti
        return(data_ES)
      }
    )
  ) %>%
  dplyr::select(-expr)

readr::write_rds(
  senescence_GSVA_all,
  path = file.path(res_home, "senescence_ssgsea_Pancancer_all.rds.gz")
)

senescence_GSVA_all <- readr::read_rds(
  file.path(res_home, "senescence_ssgsea_Pancancer_all.rds.gz")
)

# ------------------------------------------------------------------
# Correlation with Fridman
# ------------------------------------------------------------------
senescence_corr <- list()
for (i in seq_len(33)) {
  data <- senescence_GSVA_all$senescence_GSVAscore[[i]]
  res <- c(unlist(my.cor.test(data$FPI, data$Fridman)))
  senescence_corr[[senescence_GSVA_all$cancer_types[i]]] <- res
}
senescence_corr_Fridman <- plyr::ldply(senescence_corr)
colnames(senescence_corr_Fridman)[1] <- "cancer_types"
senescence_corr_Fridman$class <- "Fridman"
senescence_corr_Fridman$log10P <- -log10(senescence_corr_Fridman$p.value)
senescence_corr_Fridman$log10P[senescence_corr_Fridman$log10P > 10] <- 10

# ------------------------------------------------------------------
# Correlation with Wu
# ------------------------------------------------------------------
senescence_corr <- list()
for (i in seq_len(33)) {
  data <- senescence_GSVA_all$senescence_GSVAscore[[i]]
  res <- c(unlist(my.cor.test(data$FPI, data$Wu)))
  senescence_corr[[senescence_GSVA_all$cancer_types[i]]] <- res
}
senescence_corr_Wu <- plyr::ldply(senescence_corr)
colnames(senescence_corr_Wu)[1] <- "cancer_types"
senescence_corr_Wu$class <- "Wu"
senescence_corr_Wu$log10P <- -log10(senescence_corr_Wu$p.value)
senescence_corr_Wu$log10P[senescence_corr_Wu$log10P > 10] <- 10

# ------------------------------------------------------------------
# Correlation with Nat_stem
# ------------------------------------------------------------------
senescence_corr <- list()
for (i in seq_len(33)) {
  data <- senescence_GSVA_all$senescence_GSVAscore[[i]]
  res <- c(unlist(my.cor.test(data$FPI, data$Nat_stem)))
  senescence_corr[[senescence_GSVA_all$cancer_types[i]]] <- res
}
senescence_corr_Nat_stem <- plyr::ldply(senescence_corr)
colnames(senescence_corr_Nat_stem)[1] <- "cancer_types"
senescence_corr_Nat_stem$class <- "Milanovic"
senescence_corr_Nat_stem$log10P <- -log10(senescence_corr_Nat_stem$p.value)
senescence_corr_Nat_stem$log10P[senescence_corr_Nat_stem$log10P > 10] <- 10

# ------------------------------------------------------------------
# Combine all correlations and plot
# ------------------------------------------------------------------
senescence_corr_all <- rbind(
  senescence_corr_Fridman,
  senescence_corr_Wu,
  senescence_corr_Nat_stem
)

pdf(
  file.path(res_home, "senescence_corr_all.pdf"),
  width = 15,
  height = 8
)

ggplot(senescence_corr_all, aes(x = class, y = cancer_types, color = estimate.cor)) +
  geom_point(aes(size = log10P)) +
  scale_color_gradientn(
    limit = c(-1, 1),
    colors = colorRampPalette(c("#00bfff", "white", "#DC050C"), space = "rgb")(100),
    name = "Rs"
  ) +
  scale_size_continuous(
    limit = c(0, 10),
    range = c(0.1, 5),
    breaks = c(-log10(0.05), 5, 10),
    labels = c("0.05", "1e-5", "<1e-10"),
    name = "P value"
  ) +
  coord_fixed() +
  theme(
    panel.background = element_rect(colour = "black", fill = "white"),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_text(size = 10, colour = "black", angle = 0, hjust = 1),
    axis.text.x = element_text(size = 10, colour = "black", angle = 45, hjust = 1),
    axis.ticks = element_line(color = "black"),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    legend.position = "right",
    legend.key = element_rect(fill = "white", colour = "black")
  ) +
  geom_point(
    data = senescence_corr_all[senescence_corr_all$log10P > 1.3, ],
    aes(x = class, y = cancer_types, size = log10P),
    shape = 1,
    color = "black"
  )

dev.off()