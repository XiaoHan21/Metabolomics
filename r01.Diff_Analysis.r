### 23/04/2025
### XIAO Han Shawn
### Purpose:
### *** 1. Cecum data 
###     2. Differential analysis

library(tidyverse)
library(limma)
library(impute)
library(dplyr)
library(openxlsx)

## 1. Load data
#-------------------------------------------------------------------------------
sample <- 'Cecum'
wkdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/02.script/"
indir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/"
outdir <- paste0("/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics//03.result/01.Diff/",sample)

if(!dir.exists(wkdir)){dir.create(wkdir,recursive = T)}
if(!dir.exists(indir)){dir.create(indir,recursive = T)}
if(!dir.exists(outdir)){dir.create(outdir,recursive = T)}

setwd(outdir)

infile <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/Sample_data_Cecum_Level1.xlsx"
raw_data <- read.xlsx(infile, sheet = 2, rowNames = T)
head(raw_data)
which(is.na(raw_data))

data <- raw_data %>% select(-starts_with("QC"))

missing_percent <- apply(data, 1, function(x) sum(is.na(x))/length(x))
head(missing_percent)
data_clean <- data[missing_percent < 0.2, ] 
dim(data)
dim(data_clean)

# data_imputed <- impute.knn(as.matrix(data_clean))$data

data_log <- log2(data_clean + 1)
head(data_log)

library(limma)
data_norm <- normalizeQuantiles(data_log)

# 示例列名：cecum_content_group_AC_411 → 组别为AC
group <- str_extract(colnames(data_norm), "(?<=_group_)[A-Z]+")
design <- model.matrix(~0 + factor(group, levels = c("YS", "YC", "AS", "AC")))
colnames(design) <- c("YS", "YC", "AS", "AC")
head(design)

contrast.matrix <- makeContrasts(
  AC_vs_AS = AC - AS,
  YC_vs_YS = YC - YS,
  AC_vs_YC = AC - YC,
  AS_vs_YS = AS - YS,
  levels = design
)

color.panel <- c(`YS` = "#a9d08f", `YC` = "#f4af85", `AS` = "#5a99d6", `AC` = "#e696b6")
color.panel

library(FactoMineR)
pca_res <- PCA(t(data_norm), graph = FALSE)
df <- as.data.frame(pca_res$ind$coord)
df$group <- group
pca.p <- ggplot(df,aes(x=Dim.1,y=Dim.2,color=group)) + 
      geom_point(size=3) + theme_bw() +
      labs(x = "PC1", y = "PC2") +
      stat_ellipse() +
      # ggtitle(paste0("Method: ", i)) +
      scale_color_manual(values = color.panel) +
      theme_bw() +
      theme(panel.background = element_blank(),
          # axis.title.x = element_blank(),
          axis.title = element_text(color = "black", size = 16),
          axis.text = element_text(color = "black", size = 16),
          axis.ticks = element_line(color = "black"),
          axis.ticks.length = unit(0.2, "cm"),
          panel.border = element_rect(color = "black", linewidth = 1)
        )
pca.p
pdf(paste0(outdir,"/o2.",sample,".pcaplot.pdf"),width = 7,height = 7)
pca.p
dev.off()

## 3. Differential analysis

fit <- lmFit(data_norm, design)

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

results_ACvsAS <- topTable(fit2, coef = "AC_vs_AS", number = Inf, adjust.method = "BH")
results_YCvsYS <- topTable(fit2, coef = "YC_vs_YS", number = Inf, adjust.method = "BH")
results_ACvsYC <- topTable(fit2, coef = "AC_vs_YC", number = Inf, adjust.method = "BH")
results_ASvsYS <- topTable(fit2, coef = "AS_vs_YS", number = Inf, adjust.method = "BH")

head(results_ASvsYS)

significant_ACvsAS <- subset(results_ACvsAS, abs(logFC) > 1 & P.Value < 0.05 & adj.P.Val < 0.1)
significant_YCvsYS <- subset(results_YCvsYS, abs(logFC) > 1 & P.Value < 0.05 & adj.P.Val < 0.1)
significant_ACvsYC <- subset(results_ACvsYC, abs(logFC) > 1 & P.Value < 0.05 & adj.P.Val < 0.1)
significant_ASvsYS <- subset(results_ASvsYS, abs(logFC) > 1 & P.Value < 0.05 & adj.P.Val < 0.1)

add_expression_flag <- function(df) {
  # 根据筛选条件添加表达方向标记列
  df %>%
    mutate(
      Direction = case_when(
        abs(logFC) > 1 & P.Value < 0.05 & adj.P.Val < 0.1 ~ if_else(logFC > 0, "U", "D"),
        TRUE ~ "_"
      )
    )
}

results_ACvsAS2 <- add_expression_flag(results_ACvsAS)
results_YCvsYS2 <- add_expression_flag(results_YCvsYS)
results_ACvsYC2 <- add_expression_flag(results_ACvsYC)
results_ASvsYS2 <- add_expression_flag(results_ASvsYS)

stat_df <- map_dfr(
  list(ACvsAS = results_ACvsAS2, YCvsYS = results_YCvsYS2,
       ACvsYC = results_ACvsYC2, ASvsYS = results_ASvsYS2),
  ~ count(., Direction),
  .id = "Comparison"
)
stat_df

write.xlsx(list(
    ACvsAS = results_ACvsAS2, YCvsYS = results_YCvsYS2,
    ACvsYC = results_ACvsYC2, ASvsYS = results_ASvsYS2,
    Stat = stat_df),paste0(outdir,"/o1.",sample,"_DiffRes.xlsx"),colNames=T,rowNames=T)

check.df <- as.data.frame(t(data_norm))
check.df$group <- group
all(gsub("cecum_content_group_|_[0-9]+","",rownames(check.df)) == check.df$group)

grouped_mean <- check.df %>%
  group_by(group) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE))

head(check.df)

grouped_mean[1,2] - grouped_mean[2,2]

check.df <- as.data.frame(t(data_clean))
check.df$group <- group
all(gsub("cecum_content_group_|_[0-9]+","",rownames(check.df)) == check.df$group)

grouped_mean <- check.df %>%
  group_by(group) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE))

grouped_mean

log2(grouped_mean[1,2] / grouped_mean[2,2])

results_ACvsAS2["Isoleucine",]

## quantile normalization check

all(sort(data_norm$`cecum_content_group_AC_411`)==sort(data_norm$`cecum_content_group_AC_412`))
all(sort(as.numeric(data_norm[1,]))==sort(as.numeric(data_norm[2,])))

class(data_norm[1,,drop=T])

as.numeric(data_norm[1,])

dt <- decideTests(fit2, p.value = 0.05, lfc = 0)
vennDiagram(dt[,1:4])


