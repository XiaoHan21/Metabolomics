### 21/05/2025
### XIAO Han Shawn
### Purpose:
### *** 1. Pathway enrichment analysis 
###     2. Sample: Cecum
###     3. 

suppressMessages(library(dplyr))
suppressMessages(library(openxlsx))
suppressMessages(library(pheatmap))
suppressMessages(library(viridis))
suppressMessages(library(colorspace))

sample <- "Cecum"

## 1. Load data
#-------------------------------------------------------------------------------
wkdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/02.script"
indir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result//01.Diff/Cecum/"
outdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result/04.PathEnrich/Cecum"

if(!dir.exists(wkdir)){dir.create(wkdir,recursive = T)}
if(!dir.exists(indir)){dir.create(indir,recursive = T)}
if(!dir.exists(outdir)){dir.create(outdir,recursive = T)}

setwd(outdir)

infile <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result/01.Diff/Cecum//o1.Cecum_DiffRes.xlsx"

metabolites.ACvsAS.diff <- read.xlsx(infile,sheet = 1)
metabolites.YCvsYS.diff <- read.xlsx(infile,sheet = 2)
metabolites.ACvsYC.diff <- read.xlsx(infile,sheet = 3)
metabolites.ASvsYS.diff <- read.xlsx(infile,sheet = 4)

dim(metabolites.ACvsAS.diff)

## 2. HMDB ID to KEGG Compound ID
#-------------------------------------------------------------------------------
## web tool for id convert:
## https://www.metaboanalyst.ca/MetaboAnalyst/upload/ConvertView.xhtml

mapid.df <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/Sample_data_Plasma_Level1.xlsx",sheet = 1) %>% 
                select(MS2_name,HMDB,KEGG.COMPOUND.ID)
head(mapid.df)

## 3. KEGG pathway enrichment
#-------------------------------------------------------------------------------

results_ACvsAS2 <- merge(metabolites.ACvsAS.diff,mapid.df,by = "MS2_name")
results_YCvsYS2 <- merge(metabolites.YCvsYS.diff,mapid.df,by = "MS2_name")
results_ACvsYC2 <- merge(metabolites.ACvsYC.diff,mapid.df,by = "MS2_name")
results_ASvsYS2 <- merge(metabolites.ASvsYS.diff,mapid.df,by = "MS2_name")

head(results_ACvsAS2)

write.xlsx(list(
    ACvsAS = results_ACvsAS2, YCvsYS = results_YCvsYS2,
    ACvsYC = results_ACvsYC2, ASvsYS = results_ASvsYS2),
    paste0(outdir,"/o1.",sample,"_DiffRes_Merge.xlsx"),colNames=T,rowNames=T)

## reference enrichment code
if(FALSE){
    # PID of current job: 3559641
    mSet<-InitDataObjects("conc", "pathora", FALSE)
    cmpd.vec<-c("C01152","C04036","C01673","C00334","C01157","D02578","D01518","C01262","C00386","C18043","C00791","C03205","C06537","C00884","C20826","C11332","C00047","C01384","C02294","C05828","C13883","C03017","C00199","C10172","D08605")
    mSet<-Setup.MapData(mSet, cmpd.vec);
    mSet<-CrossReferencing(mSet, "kegg");
    mSet<-CreateMappingResultTable(mSet)
    mSet<-PerformDetailMatch(mSet, "D02578");
    mSet<-GetCandidateList(mSet);
    mSet<-PerformDetailMatch(mSet, "D08605");
    mSet<-GetCandidateList(mSet);
    mSet<-SetKEGG.PathLib(mSet, "mmu", "current")
    mSet<-SetMetabolomeFilter(mSet, F);
    mSet<-CalculateOraScore(mSet, "rbc", "hyperg")
    mSet<-PlotPathSummary(mSet, F, "path_view_0_", "png", 72, width=NA, NA, NA )
    mSet<-SaveTransformedData(mSet)
}

## 4. Visualization

outdir

ACvsAS.U.df <- read.csv(paste0(outdir,"/ACvsAS_U/pathway_results.csv"),row.names = 1) %>% filter(Raw.p < 0.05) %>% select(X.log10.p.,Impact)
ACvsAS.D.df <- read.csv(paste0(outdir,"/ACvsAS_D/pathway_results.csv"),row.names = 1) %>% filter(Raw.p < 0.05) %>% select(X.log10.p.,Impact)
YCvsYS.U.df <- read.csv(paste0(outdir,"/YCvsYS_U/pathway_results.csv"),row.names = 1) %>% filter(Raw.p < 0.05) %>% select(X.log10.p.,Impact)
YCvsYS.D.df <- read.csv(paste0(outdir,"/YCvsYS_D/pathway_results.csv"),row.names = 1) %>% filter(Raw.p < 0.05) %>% select(X.log10.p.,Impact)

ACvsAS.U.df
ACvsAS.D.df
YCvsYS.U.df
YCvsYS.D.df

col.panel <- c(`YS` = "#a9d08f", `YC` = "#f4af85", 
               `AS` = "#5a99d6", `AC` = "#e696b6")

library(ggplot2)
library(dplyr)
library(Hmisc)

up_df <- ACvsAS.U.df
down_df <- ACvsAS.D.df
title = "ACvsAS_Cecum"

# 添加方向标签
up_df <- up_df %>%
mutate(Direction = "Up", 
       log10P = as.numeric(X.log10.p.), 
       Impact = as.numeric(Impact),
       Pathway = capitalize(rownames(.)))
down_df <- down_df %>%
mutate(Direction = "Down", 
       log10P = as.numeric(X.log10.p.), 
       Impact = as.numeric(Impact),
       Pathway = capitalize(rownames(.)))

summary(up_df$log10P)
summary(down_df$log10P)

# 合并数据框
combined_df <- bind_rows(up_df, down_df) %>% 
                arrange(Direction,log10P) %>% 
                mutate(color_p = ifelse(Direction == "Down", -log10P,log10P))

plot_df <- combined_df

plot_df

# 设置通路名称的因子顺序
plot_df$Pathway <- factor(plot_df$Pathway, levels = unique(plot_df$Pathway))

# options(repr.plot.width=8, repr.plot.height=8)

# 绘制气泡图
p1 <- ggplot(plot_df, 
    aes(x = ifelse(Direction == "Down", -log10P,log10P),
        y = Pathway, size = Impact, color = color_p)) +
    geom_point() +
    scale_color_gradient2(low = col.panel["AS"],
                          mid =  "lightgray",
                          high = col.panel["AC"],
                          limits = c(-4.3,4.3),
                          breaks = seq(-4, 4, 2),
                          labels = abs(seq(-4, 4, 2))
                         ) +
    scale_size(range = c(3, 10)) +
    # Adjust x-axis labels (show absolute values)
    scale_x_continuous(
        limits = c(-6,6),
        breaks = seq(-6, 6, 2),
        labels = abs(seq(-6, 6, 2)),
    # limits = c(-max(abs(plot_data$log10_q)), max(abs(plot_data$log10_q)))
    ) +
    # Labels and title
    labs(x = "-log10(P value)", y = "", 
       title = title) +
    # Theme optimization
    theme_classic() +
    theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 12, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "top"
    )
p1

ggsave(paste0(outdir,"/o1.",title,".pdf"),width = 10,height = 6)

up_df <- YCvsYS.U.df
down_df <- YCvsYS.D.df
title = "YCvsYS_Cecum"

# 添加方向标签
up_df <- up_df %>%
mutate(Direction = "Up", 
       log10P = as.numeric(X.log10.p.), 
       Impact = as.numeric(Impact),
       Pathway = capitalize(rownames(.)))
down_df <- down_df %>%
mutate(Direction = "Down", 
       log10P = as.numeric(X.log10.p.), 
       Impact = as.numeric(Impact),
       Pathway = capitalize(rownames(.)))

summary(up_df$log10P)
summary(down_df$log10P)

# 合并数据框
combined_df <- bind_rows(up_df, down_df) %>% 
                arrange(Direction,log10P) %>% 
                mutate(color_p = ifelse(Direction == "Down", -log10P,log10P))

plot_df <- combined_df

plot_df

# 设置通路名称的因子顺序
plot_df$Pathway <- factor(plot_df$Pathway, levels = unique(plot_df$Pathway))

# options(repr.plot.width=8, repr.plot.height=8)

# 绘制气泡图
p1 <- ggplot(plot_df, 
    aes(x = ifelse(Direction == "Down", -log10P,log10P),
        y = Pathway, size = Impact, color = color_p)) +
    geom_point() +
    scale_color_gradient2(low = col.panel["YS"],
                          mid =  "lightgray",
                          high = col.panel["YC"],
                          limits = c(-3.3,4.3),
                          breaks = seq(-4, 4, 2),
                          labels = abs(seq(-4, 4, 2))
                         ) +
    scale_size(range = c(3, 10)) +
    # Adjust x-axis labels (show absolute values)
    scale_x_continuous(
        limits = c(-6,6),
        breaks = seq(-6, 6, 2),
        labels = abs(seq(-6, 6, 2)),
    # limits = c(-max(abs(plot_data$log10_q)), max(abs(plot_data$log10_q)))
    ) +
    # Labels and title
    labs(x = "-log10(P value)", y = "", 
       title = title) +
    # Theme optimization
    theme_classic() +
    theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor.x = element_blank(),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 12, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "top"
    )
p1

ggsave(paste0(outdir,"/o1.",title,".pdf"),width = 10,height = 6)

-log10(0.05)


