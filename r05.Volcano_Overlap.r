### 02/06/2025
### XIAO Han Shawn
### Purpose:
### *** 1. Cecum data 
###     2. OverlapVolcano plot

suppressMessages(library(dplyr))
suppressMessages(library(openxlsx))
suppressMessages(library(ggplot2))
suppressMessages(library(ggrepel))

## 1. Load data
#-------------------------------------------------------------------------------
sample <- 'Cecum'
wkdir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/02.script/"
indir <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/01.data/"
outdir <- paste0("/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics//03.result/02.Volcano/",sample)

if(!dir.exists(wkdir)){dir.create(wkdir,recursive = T)}
if(!dir.exists(indir)){dir.create(indir,recursive = T)}
if(!dir.exists(outdir)){dir.create(outdir,recursive = T)}

setwd(outdir)

infile <- "/home/han_xiao/xiaohan/Others/Kangxing/02.Metabolomics/03.result/01.Diff/Cecum/o1.Cecum_DiffRes.xlsx"
ACvsAS.indf <- read.xlsx(infile, sheet = "ACvsAS")
YCvsYS.indf <- read.xlsx(infile, sheet = "YCvsYS")

head(ACvsAS.indf)
head(YCvsYS.indf)

hl.genes1 <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/05.PvsA_Diet_MultiOmics/03.result/01.Correlation/o1.Metabolites_Overlap_ACvsAS.xlsx",sheet = 1,colNames=F)$X1
hl.genes2 <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/05.PvsA_Diet_MultiOmics/03.result/01.Correlation/o1.Metabolites_Overlap_ACvsAS.xlsx",sheet = 2,colNames=F)$X1

hl.genes.all <- union(hl.genes1,hl.genes2)
hl.genes.all
length(hl.genes.all)

color.panel <- c(`YS` = "#a9d08f", `YC` = "#f4af85", `AS` = "#5a99d6", `AC` = "#e696b6")
color.panel

top5.genes <- unique(hl.genes.all)

plotdata1 <- ACvsAS.indf %>% select(MS2_name,logFC,P.Value,adj.P.Val,Direction)

colnames(plotdata1) <- c('GeneSymbol','Log2FC','pvalue','padj','CASE.vs.CTRL')

plotdata2 <- plotdata1 %>% 
            mutate(y=-log10(padj),regulation=CASE.vs.CTRL) # %>%
           # mutate(y=ifelse(y>20,20,y))
summary(plotdata2$Log2FC)


color.panel <- c("#e696b6","#bebebe","#5a99d6")
names(color.panel) <- c("U","_","D")

p1 <- ggplot(data = plotdata2,mapping = aes(x = Log2FC, y = y, color = regulation)) +
            geom_point(size = 1) +
            theme_bw() +
            theme(panel.grid = element_blank(),
                  axis.text = element_text(colour = "black")) +
            scale_color_manual(values = color.panel) + 
            # geom_text(data = subset(plotdata2, GeneSymbol %in% top5.genes),aes(label = GeneSymbol), vjust = 1.5, hjust = 0.5, size = 3,color = "black") +
            geom_text_repel(max.overlaps = Inf,
                  data = subset(plotdata2, GeneSymbol %in% top5.genes),
                  aes(label = GeneSymbol), 
                  size = 1.5, 
                  color = "black") +
            geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "black", linewidth = 0.5) +
            geom_vline(xintercept = -log2(2), linetype = "dashed", color = "black", linewidth = 0.5) +
            geom_vline(xintercept = log2(2), linetype = "dashed", color = "black", linewidth = 0.5) +
            labs(x = "Log2FC", y = "-Log10(AdjustPvalue)") +
          scale_x_continuous(limits = c(-17,17),breaks = seq(-15,15,5))

p1

pdf(paste0(outdir,"/o2.ACvsAS.ValcanoPlot.Overlap.pdf"),width = 5,height = 4)
p1
dev.off()

hl.genes1 <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/05.PvsA_Diet_MultiOmics/03.result/01.Correlation/o1.Metabolites_Overlap_YCvsYS.xlsx",sheet = 1,colNames=F)$X1
hl.genes2 <- read.xlsx("/home/han_xiao/xiaohan/Others/Kangxing/05.PvsA_Diet_MultiOmics/03.result/01.Correlation/o1.Metabolites_Overlap_YCvsYS.xlsx",sheet = 2,colNames=F)$X1

hl.genes.all <- union(hl.genes1,hl.genes2)
hl.genes.all
length(hl.genes.all)

top5.genes <- unique(hl.genes.all)

plotdata1 <- YCvsYS.indf %>% select(MS2_name,logFC,P.Value,adj.P.Val,Direction)

colnames(plotdata1) <- c('GeneSymbol','Log2FC','pvalue','padj','CASE.vs.CTRL')

plotdata2 <- plotdata1 %>% 
            mutate(y=-log10(padj),regulation=CASE.vs.CTRL) # %>%
           # mutate(y=ifelse(y>20,20,y))
summary(plotdata2$Log2FC)

color.panel <- c("#f4af85","#bebebe","#a9d08f")
names(color.panel) <- c("U","_","D")

p1 <- ggplot(data = plotdata2,mapping = aes(x = Log2FC, y = y, color = regulation)) +
            geom_point(size = 1) +
            theme_bw() +
            theme(panel.grid = element_blank(),
                  axis.text = element_text(colour = "black")) +
            scale_color_manual(values = color.panel) + 
            # geom_text(data = subset(plotdata2, GeneSymbol %in% top5.genes),aes(label = GeneSymbol), vjust = 1.5, hjust = 0.5, size = 3,color = "black") +
            geom_text_repel(max.overlaps = Inf,
                  data = subset(plotdata2, GeneSymbol %in% top5.genes),
                  aes(label = GeneSymbol), 
                  size = 1.5, 
                  color = "black") +
            geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "black", linewidth = 0.5) +
            geom_vline(xintercept = -log2(2), linetype = "dashed", color = "black", linewidth = 0.5) +
            geom_vline(xintercept = log2(2), linetype = "dashed", color = "black", linewidth = 0.5) +
            labs(x = "Log2FC", y = "-Log10(AdjustPvalue)") +
          scale_x_continuous(limits = c(-17,17),breaks = seq(-15,15,5))

p1

pdf(paste0(outdir,"/o2.YCvsYS.ValcanoPlot.Overlap.pdf"),width = 5,height = 4)
p1
dev.off()


