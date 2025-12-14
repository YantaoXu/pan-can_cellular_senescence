rm(list = ls())

library(dplyr)
library(tidyr)
library(magrittr)
library(openxlsx)
library(readr)
library(dummies)

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------
# Paths (modify according to your project structure)
# ------------------------------------------------------------------
data_home <- "data/"       # raw clinical, purity, etc.
res_home  <- "results/"    # processed clinical data and outputs

processed_clinical_dir <- file.path(res_home, "Pancancer", "ProcessedClinicalData")
survival_res_dir       <- file.path(res_home, "Pancancer", "Survival")

dir.create(processed_clinical_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(survival_res_dir, recursive = TRUE, showWarnings = FALSE)

setwd(processed_clinical_dir)

# ------------------------------------------------------------------
# 1. Clean clinical data
# ------------------------------------------------------------------
ClinicalData <- read.delim(
  file.path(data_home, "TCGA_ClinicalData_20180420.txt"),
  stringsAsFactors = FALSE
)
colnames(ClinicalData)[1] <- "barcode"

ClinicalData$age_at_initial_pathologic_diagnosis <-
  as.numeric(ClinicalData$age_at_initial_pathologic_diagnosis)

ClinicalData$race[grep("Not Available|Not Evaluated|Unknown", ClinicalData$race)] <- "Unknown"
ClinicalData$race <- gsub(" ", "\\.", ClinicalData$race)

index1 <- grep("Discrepancy|Not Applicable|Not Available", ClinicalData$clinical_stage)
index2 <- grep("Discrepancy|Not Applicable|Not Available", ClinicalData$ajcc_pathologic_tumor_stage)

ClinicalData$pathologic_stage <- ClinicalData$ajcc_pathologic_tumor_stage
ClinicalData$pathologic_stage[index2] <- ClinicalData$clinical_stage[index2]
ClinicalData$pathologic_stage[
  grep("Unknown|Not Applicable|Not Available", ClinicalData$pathologic_stage)
] <- "Unknown"

ClinicalData$pathologic_stage <- gsub("a|A|b|B|C|c|1|2|Stage|S", "", ClinicalData$pathologic_stage)
ClinicalData$pathologic_stage <- gsub("I/II NO|X", "Unknown", ClinicalData$pathologic_stage)
ClinicalData$pathologic_stage <- gsub(" ", "", ClinicalData$pathologic_stage)

ClinicalData$histological_type <- gsub(
  "\\(pT2 or above\\)|- Usual Type|- Oncocytic Type|- Myxoid Type|\\(please specify\\)|\\(DLBCL\\) NOS \\(any anatomic site nodal or extranodal\\)|Giant cell 'MFH'   ",
  "",
  ClinicalData$histological_type
)
ClinicalData$histological_type <- gsub(
  "\\; |\\/|\\(|\\-|\\)",
  " ",
  ClinicalData$histological_type
)
ClinicalData$histological_type <- gsub(
  "\\||Pleomorphic 'MFH'   |   Follicular  >= 99%|  Tall Cell  >= 50%",
  " ",
  ClinicalData$histological_type
)
ClinicalData$histological_type <- gsub(
  ",| |\\:|\\, |\\ : NOS",
  " ",
  ClinicalData$histological_type
)
ClinicalData$histological_type[
  grep("Discrepancy|Not Available|#N A", ClinicalData$histological_type)
] <- "Unknown"
ClinicalData$histological_type <- gsub(" ", "\\.", ClinicalData$histological_type)

save(
  ClinicalData,
  file = file.path(data_home, "ClinicalData_2018_across_33_cancertypes.Rdata")
)

# ------------------------------------------------------------------
# 2. Senescence score (SenScore) group2 / group3 with clinical overlap
# ------------------------------------------------------------------
SenScore_obj <- readRDS(
  file.path(survival_res_dir, "senescence_ssgsea_Pancancer.rds.gz")
)

.x <- SenScore_obj$senescence_GSVAscore[[1]]

SenScore_obj <- SenScore_obj %>%
  dplyr::mutate(
    SenScore_group2 = purrr::map2(
      .x = senescence_GSVAscore,
      .y = cancer_types,
      .f = function(.x, .y) {
        print(.y)
        data <- .x %>% data.frame()
        data$barcode <- substr(gsub("\\.", "-", rownames(data)), 1, 12)
        data$SenScore_group <- ifelse(data$FPI >= median(data$FPI), "high", "low")
        data <- data[, c("FPI", "barcode", "SenScore_group")]
        data2 <- ClinicalData[ClinicalData$type %in% .y, ]
        data  <- merge(data, data2, by = "barcode")
        data
      }
    )
  )

SenScore_obj <- SenScore_obj %>%
  dplyr::mutate(
    SenScore_group3 = purrr::map2(
      .x = senescence_GSVAscore,
      .y = cancer_types,
      .f = function(.x, .y) {
        print(.y)
        data <- .x %>% data.frame()
        data$barcode <- substr(gsub("\\.", "-", rownames(data)), 1, 12)
        data <- data %>%
          dplyr::mutate(SenScore_group = dplyr::ntile(FPI, 3)) %>%
          dplyr::mutate(
            SenScore_group = dplyr::if_else(
              SenScore_group == 1, "low",
              dplyr::if_else(SenScore_group == 2, "medium", "high")
            )
          ) %>%
          dplyr::arrange(FPI)
        data <- data[, c("FPI", "barcode", "SenScore_group")]
        data2 <- ClinicalData[ClinicalData$type %in% .y, ]
        data  <- merge(data, data2, by = "barcode")
        data
      }
    )
  )

Group2 <- data.frame(
  do.call(
    rbind,
    lapply(
      SenScore_obj$SenScore_group2,
      function(sub) table(sub$SenScore_group)
    )
  )
)
Group2$cancer_types <- SenScore_obj$cancer_types

Group3 <- data.frame(
  do.call(
    rbind,
    lapply(
      SenScore_obj$SenScore_group3,
      function(sub) table(sub$SenScore_group)
    )
  )
)
Group3$cancer_types <- SenScore_obj$cancer_types

save(
  SenScore_obj,
  file = file.path(
    processed_clinical_dir,
    "SenScore_Survival_Data_across33CancerTypes.Rdata"
  )
)

consider_factors <- c(
  "barcode",
  "SenScore_group",
  "age_at_initial_pathologic_diagnosis",
  "purity",
  "gender",
  "race",
  "pathologic_stage",
  "histological_type",
  "tobacco_smoking_history"
)

cancerNames <- Group3$cancer_types[
  Group3$high >= 30 & Group3$low >= 30
]

# ------------------------------------------------------------------
# 3. Overlap SenScore with tumor purity and build per-cancer clinical tables
# ------------------------------------------------------------------
Purity <- readRDS(
  file.path(data_home, "PanCan_tumorPurity.rds.gz")
)

FactorCountsAll <- data.frame()

for (cancer in cancerNames) {
  clinical.raw <- SenScore_obj[SenScore_obj$cancer_types %in% cancer, ]$SenScore_group3[[1]]
  clinical.raw <- clinical.raw[clinical.raw$SenScore_group %in% c("high", "low"), ]
  print(paste("Total clinical samples for", cancer, ":", nrow(clinical.raw)))
  
  purity <- Purity[Purity$cancer_types %in% cancer, ]$Purity[[1]]
  purity$barcode <- substr(purity$barcode, 1, 12)
  clinical.raw <- merge(clinical.raw, purity, by = "barcode")
  print(paste("Total clinical samples for SenScore", cancer, ":", nrow(clinical.raw)))
  
  if (length(table(clinical.raw$SenScore_group)[table(clinical.raw$SenScore_group) >= 30])) {
    end.col <- ncol(clinical.raw)
    data    <- clinical.raw[, 1:end.col]
    
    consider_factors <- c(
      "barcode",
      "SenScore_group",
      "age_at_initial_pathologic_diagnosis",
      "Purity",
      "gender",
      "race",
      "pathologic_stage",
      "histological_type"
    )
    consider_factors <- intersect(consider_factors, colnames(data))
    
    # age
    if (nrow(data[!is.na(data$age_at_initial_pathologic_diagnosis), ]) <
        0.8 * nrow(data)) {
      consider_factors <- consider_factors[
        consider_factors != "age_at_initial_pathologic_diagnosis"
      ]
      data <- data[, consider_factors]
    } else {
      data <- data[!is.na(data$age_at_initial_pathologic_diagnosis), ]
    }
    
    # pathologic_stage
    if (cancer == "TGCT") {
      if (length(table(data$pathologic_stage)) == 0 ||
          sum(table(factor(data$pathologic_stage))) < 0.8 * nrow(data)) {
        consider_factors <- consider_factors[
          consider_factors != "pathologic_stage"
        ]
        data <- data[, consider_factors]
      } else {
        data$pathologic_stage <- ifelse(
          !(data$pathologic_stage %in% c("0", "I", "II", "III", "IV")),
          "Other",
          data$pathologic_stage
        )
        data$pathologic_stage <- factor(
          data$pathologic_stage,
          levels = c(
            unique(data$pathologic_stage)[unique(data$pathologic_stage) != "Other"],
            "Other"
          )
        )
        print(table(data$pathologic_stage))
      }
    } else {
      if (length(table(data$pathologic_stage)) == 0 ||
          sum(table(factor(data$pathologic_stage))) < 0.8 * nrow(data)) {
        consider_factors <- consider_factors[
          consider_factors != "pathologic_stage"
        ]
        data <- data[, consider_factors]
      } else {
        data$pathologic_stage <- ifelse(
          !(data$pathologic_stage %in% c("0", "I", "II", "III", "IV")),
          "Other",
          data$pathologic_stage
        )
        data$pathologic_stage <- factor(
          data$pathologic_stage,
          levels = c(
            unique(data$pathologic_stage)[unique(data$pathologic_stage) != "Other"],
            "Other"
          )
        )
        print(table(data$pathologic_stage))
      }
    }
    
    # gender
    if (cancer %in% c("OV", "BRCA", "UCEC", "TGCT")) {
      consider_factors <- consider_factors[
        consider_factors != "gender"
      ]
      data <- data[, consider_factors]
    } else {
      if (length(table(data$gender)) %in% c(0, 1) ||
          sum(table(data$gender)) < 0.8 * nrow(data) ||
          length(table(data$gender)[table(data$gender) >= 10]) !=
          length(table(data$gender))) {
        consider_factors <- consider_factors[
          consider_factors != "gender"
        ]
        data <- data[, consider_factors]
      } else {
        data$gender <- ifelse(
          !(data$gender %in% c("FEMALE", "MALE")),
          "Other",
          data$gender
        )
        print(table(data$gender))
      }
    }
    
    # histological_type
    if (length(table(data$histological_type)) %in% c(0, 1) ||
        sum(table(factor(data$histological_type))) < 0.8 * nrow(data)) {
      consider_factors <- consider_factors[
        consider_factors != "histological_type"
      ]
      data <- data[, consider_factors]
    } else {
      data[, "histological_type"][data[, "histological_type"] == "Other  specify"] <- "Other"
      data$histological_type <- ifelse(
        !(data$histological_type %in%
            names(table(data$histological_type)[table(data$histological_type) >= 10])),
        "Other",
        data$histological_type
      )
      data$histological_type <- gsub(
        "\"|,|-|\\(|\\)",
        "",
        data$histological_type
      )
      if (length(table(data$histological_type)) == 2 &&
          nrow(data[data$histological_type == "Other", ]) < 10) {
        consider_factors <- consider_factors[
          consider_factors != "histological_type"
        ]
        data <- data[, consider_factors]
      } else {
        data <- data[, consider_factors]
        data$histological_type <- factor(
          data$histological_type,
          levels = c(
            unique(data$histological_type)[
              unique(data$histological_type) != "Other"
            ],
            "Other"
          )
        )
        print(table(data$histological_type))
      }
    }
    
    # race
    if (length(table(data$race)) %in% c(0, 1) ||
        sum(table(data$race)) < 0.8 * nrow(data)) {
      consider_factors <- consider_factors[
        consider_factors != "race"
      ]
      data <- data[, consider_factors]
    } else {
      data$race <- ifelse(
        !(data$race %in% names(table(data$race)[table(data$race) > 5])),
        "Other",
        data$race
      )
      if (length(table(data$race)) == 2 &&
          nrow(data[data$race == "Other", ]) < 10) {
        consider_factors <- consider_factors[
          consider_factors != "race"
        ]
        data <- data[, consider_factors]
      } else {
        data <- data[, consider_factors]
        print(table(data$race))
      }
    }
    
    print(consider_factors)
    data <- unique(data)
    
    out_csv <- file.path(
      processed_clinical_dir,
      paste0(cancer, "_SenScore_TumorPurity_ClinicalData.csv")
    )
    write.csv(
      data,
      file      = out_csv,
      quote     = FALSE,
      row.names = FALSE
    )
    
    All_factors <- c(
      "barcode",
      "SenScore_group",
      "gender",
      "race",
      "pathologic_stage",
      "histological_type"
    )
    
    OverlapFactors <- intersect(colnames(data), All_factors)
    
    FactorCounts <- lapply(
      split(data[, OverlapFactors], data$SenScore_group),
      function(x) {
        x.dum <- dummy.data.frame(
          x,
          names = OverlapFactors[
            !(OverlapFactors %in% c("barcode", "SenScore_group"))
          ]
        )
        class_vec <- apply(
          x.dum[, !colnames(x.dum) %in% c("barcode", "SenScore_group")],
          2,
          sum
        )
        classCount <- data.frame(
          class  = names(class_vec),
          Number = class_vec
        )
        classCount
      }
    )
    
    FactorCounts <- dplyr::bind_rows(FactorCounts) %>%
      dplyr::mutate(
        SenScore_group = rep(
          names(FactorCounts),
          unlist(lapply(FactorCounts, nrow))
        )
      )
    FactorCounts$cancer_types <- rep(cancer, nrow(FactorCounts))
    FactorCountsAll <- rbind(FactorCountsAll, FactorCounts)
  }
}

write.csv(
  FactorCountsAll,
  file      = file.path(processed_clinical_dir, "SummaryClinical_SenScore.csv"),
  quote     = FALSE,
  row.names = FALSE
)