### 05/05/2025
### XIAO Han Shawn
### Purpose:
### *** 1. Correlation analysis between mircrobes and metabolites
###     2. 
###     3. 

suppressMessages(library(dplyr))
suppressMessages(library(openxlsx))
suppressMessages(library(pheatmap))
suppressMessages(library(viridis))
suppressMessages(library(colorspace))
## 1. Load data
#-------------------------------------------------------------------------------
wkdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/02.script"
indir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/"
outdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result/03.Correlation"

if(!dir.exists(wkdir)){dir.create(wkdir,recursive = T)}
if(!dir.exists(indir)){dir.create(indir,recursive = T)}
if(!dir.exists(outdir)){dir.create(outdir,recursive = T)}

setwd(outdir)

metabolites.fpath <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/Sample_data_Cecum_Level1.xlsx"
metabolites <- read.xlsx(metabolites.fpath, sheet = 2, rowNames = T) %>% select(-starts_with("QC"))
metabolites[1:5,1:3]
dim(metabolites)

# 清理列名函数
clean_column_names <- function(df) {

  colnames(df) <- sub("_",".",sub(".*group_", "", colnames(df)))
  return(df)
}

metabolites <- clean_column_names(metabolites)

metabolites[1:5,1:3]
dim(metabolites)
colnames(metabolites)

microbes.fpath <- "/home/han_xiao/xiaohan/Others/Kangxing/01.MetaDiff/03.result/v2_readnum/o3.AbsRel_RmOutlier_CutoffZZZO.xlsx"
microbes.rel <- read.xlsx(microbes.fpath,sheet = 2,rowNames = T)
microbes.rel[1:5,1:3]
dim(microbes.rel)

# 替换行为：提取species名称作为行名
clean_species_names <- function(df) {
  # 保留原行名（如含 g__;s__ 等）
  original_names <- rownames(df)
  
  # 提取 s__ 开头后的物种名
  cleaned_names <- sub(".*s__", "", original_names)
  
  # 替换 rownames
  rownames(df) <- cleaned_names
  
  return(df)
}

microbes <- clean_species_names(microbes.rel)
microbes[1:5,1:3]

metabolites2 <- metabolites[,colnames(microbes)]

## 2. Calculate correlation
#-------------------------------------------------------------------------------

# 读取数据（假设为csv文件，行名是物种或代谢物，列名是样本）
species <- microbes
metabolites <- metabolites2

# 转置为：行是样本，列是特征
species_t <- t(species)
metabolites_t <- t(metabolites)

# 保留两者都有的样本
common_samples <- intersect(rownames(species_t), rownames(metabolites_t))
# length(common_samples)

species_t <- species_t[common_samples, ]
metabolites_t <- metabolites_t[common_samples, ]

# 函数：计算相关性矩阵（物种 vs 代谢物）
calc_corr_matrix <- function(species_df, metabolite_df, method = "pearson") {
  cor_matrix <- matrix(NA, nrow = ncol(species_df), ncol = ncol(metabolite_df))
  rownames(cor_matrix) <- colnames(species_df)
  colnames(cor_matrix) <- colnames(metabolite_df)
  
  for (i in seq_len(ncol(species_df))) {
    for (j in seq_len(ncol(metabolite_df))) {
      cor_matrix[i, j] <- cor(species_df[, i], metabolite_df[, j], method = method)
    }
  }
  return(cor_matrix)
}

# 分别计算3种相关性
cor_pearson <- calc_corr_matrix(species_t, metabolites_t, method = "pearson")
cor_spearman <- calc_corr_matrix(species_t, metabolites_t, method = "spearman")
cor_kendall <- calc_corr_matrix(species_t, metabolites_t, method = "kendall")

# 保存结果
write.csv(cor_pearson, paste0(outdir,"/o1.correlation_pearson.csv"))
write.csv(cor_spearman, paste0(outdir,"/o1.correlation_spearman.csv"))
write.csv(cor_kendall, paste0(outdir,"/o1.correlation_kendall.csv"))


dim(cor_pearson)

## 2. Subset species and metabolites
#-------------------------------------------------------------------------------

species.of.interest <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/o2.WithinGroup_SignDiff.xlsx",sheet = 1)$Species
length(species.of.interest)
head(species.of.interest)

infile <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result/01.Diff/Cecum/o1.Cecum_DiffRes.xlsx"

metabolites.ACvsAS.diff.cecum <- read.xlsx(infile,sheet = 1) %>%
    filter(Direction!="_") %>% pull(MS2_name)
metabolites.YCvsYS.diff.cecum <- read.xlsx(infile,sheet = 2) %>%
    filter(Direction!="_") %>% pull(MS2_name)
metabolites.ACvsYC.diff.cecum <- read.xlsx(infile,sheet = 3) %>%
    filter(Direction!="_") %>% pull(MS2_name)
metabolites.ASvsYS.diff.cecum <- read.xlsx(infile,sheet = 4) %>%
    filter(Direction!="_") %>% pull(MS2_name)

metabolites.of.interest <- Reduce(union, list(metabolites.ACvsAS.diff.cecum, 
                                              metabolites.YCvsYS.diff.cecum,
                                              metabolites.ACvsYC.diff.cecum,
                                              metabolites.ASvsYS.diff.cecum))
length(metabolites.of.interest)
head(metabolites.of.interest)

cor.pearson.smoi <- cor_pearson[species.of.interest,metabolites.of.interest]
cor.spearman.smoi <- cor_spearman[species.of.interest,metabolites.of.interest]
cor.kendall.smoi <- cor_kendall[species.of.interest,metabolites.of.interest]

write.csv(cor.pearson.smoi, paste0(outdir,"/o2.correlation_pearson.SpMb_of_Interest.csv"))
write.csv(cor.spearman.smoi, paste0(outdir,"/o2.correlation_spearman.SpMb_of_Interest.csv"))
write.csv(cor.kendall.smoi, paste0(outdir,"/o2.correlation_kendall.SpMb_of_Interest.csv"))


## 4. Visualization
#-------------------------------------------------------------------------------

col.panel1 = diverge_hcl(300, palette = "Blue-Red 3")
col.panel2 = viridis(n = 300, option = "turbo")
col.panel3 = viridis(n = 300, option = "viridis")
col.panel5 = c(viridis(150,begin = 1, end = 0,option="mako",direction = 1),
               viridis(150,begin = 1, end = 0,option="rocket", direction = -1))


col.panel4 = c(
  "#3300cc", "#3306ce", "#330cd0", "#3312d2", "#3318d4", "#331ed6",
  "#3325d8", "#332bda", "#3331dc", "#3337de", "#333de0", "#3344e2",
  "#334ae4", "#3350e6", "#3356e8", "#335cea", "#3362ec", "#3369ef",
  "#336ff1", "#3375f3", "#337bf5", "#3381f7", "#3388f9", "#338efb",
  "#3394fd", "#359aff", "#3d9eff", "#45a2ff", "#4da6ff", "#56aaff",
  "#5eaeff", "#66b2ff", "#6eb6ff", "#77bbff", "#7fbfff", "#87c3ff",
  "#8fc7ff", "#97cbff", "#a0cfff", "#a8d3ff", "#b0d7ff", "#b8dbff",
  "#c1e0ff", "#c9e4ff", "#d1e8ff", "#d9ecff", "#e2f0ff", "#eaf4ff",
  "#f2f8ff", "#fafcff", "#fffafa", "#fff2f2", "#ffeaea", "#ffe2e2",
  "#ffd9d9", "#ffd1d1", "#ffc9c9", "#ffc1c1", "#ffb8b8", "#ffb0b0",
  "#ffa8a8", "#ffa0a0", "#ff9797", "#ff8f8f", "#ff8787", "#ff7f7f",
  "#ff7676", "#ff6e6e", "#ff6666", "#ff5e5e", "#ff5656", "#ff4d4d",
  "#ff4545", "#ff3d3d", "#ff3535", "#fd3131", "#fb2f2f", "#f92d2d",
  "#f72b2b", "#f52929", "#f32727", "#f12525", "#ef2323", "#ec2020",
  "#ea1e1e", "#e81c1c", "#e61a1a", "#e41818", "#e21616", "#e01414",
  "#de1212", "#dc1010", "#da0e0e", "#d80c0c", "#d60a0a", "#d40808",
  "#d20606", "#d00404", "#ce0202", "#cc0000"
)

p1 = pheatmap(mat = cor.pearson.smoi,
              breaks = seq(-1,1,length.out = 100),
              cluster_rows = F,
              cluster_col = T,
              scale = "none",
              color = col.panel4,
              show_rownames = T,
              show_colnames = T,
              border_color = NA,
              legend_breaks = seq(-1,1,0.5),
              filename = paste0(outdir,"/o3.Pearson_Heatmap.pdf"),
              width = 60, 
              height = 20)

p1 = pheatmap(mat = cor.pearson.smoi,
              breaks = seq(-1,1,length.out = 100),
              cluster_rows = T,
              cluster_col = T,
              scale = "none",
              color = col.panel4,
              show_rownames = T,
              show_colnames = T,
              border_color = NA,
              legend_breaks = seq(-1,1,0.5),
              filename = paste0(outdir,"/o3.Pearson_Heatmap_ClusterRow.pdf"),
              width = 60, 
              height = 20)

p1 = pheatmap(mat = cor.pearson.smoi,
              breaks = seq(-1,1,length.out = 100),
              cluster_rows = F,
              cluster_col = T,
              scale = "none",
              color = col.panel4,
              show_rownames = T,
              show_colnames = T,
              border_color = NA,
              legend_breaks = seq(-1,1,0.5),
              filename = paste0(outdir,"/o3.Pearson_Heatmap.pdf"),
              width = 60, 
              height = 20)

p3 = pheatmap(mat = cor.kendall.smoi,
              breaks = seq(-1,1,length.out = 100),
              cluster_rows = F,
              cluster_col = T,
              scale = "none",
              color = col.panel4,
              show_rownames = T,
              show_colnames = T,
              border_color = NA,
              legend_breaks = seq(-1,1,0.5),
              filename = paste0(outdir,"/o3.Kendall_Heatmap.pdf"),
              width = 60, 
              height = 20)


