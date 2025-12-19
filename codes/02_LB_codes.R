### Work directory
setwd("C:/Users/...")
getwd()
dir()

### affy & limma
library(affy)
library(limma)

### Read
targets <- readTargets(file = "Targets_LB_paired.TXT", sep = "\t")
rownames(targets) <- targets$FileName 

### Normalization
eset <- justRMA(filenames = targets$FileName, compress = F, normalize = T,
                background = T, phenoData = targets)

### Annotation
ids <- featureNames(object = eset)
library(hgu133plus2.db)
library(annotate)
columns(hgu133plus2.db) ## or keytypes(hgu95av2.db)
k <- select(x = hgu133plus2.db, keys = ids, keytype = "PROBEID",
            columns = c("SYMBOL", "GENENAME", "ACCNUM"))
head(k)
fx <- function(x){paste(unique(x), sep = "", collapse = "//")} 
annot <- aggregate(x = k, by= list(k$PROBEID), fx)
rownames(annot) <- annot$PROBEID
annot <- annot[, -1]
fData(eset) <- annot

### Gene filter
dim(eset)
library(genefilter)
IQRs <- esApply(eset, 1, IQR)
f1 <- pOverA(0.25, log2(100))
f2 <- function(x){IQR(x) > median(IQRs)}
ff <- filterfun(f1, f2)
selected <- genefilter(eset, ff)
sum(selected) 
data.present <- eset[selected, ]
class(eset)
class(data.present)
dim(eset)
dim(data.present)

### Update & complete normal data
normdata <- data.present@assayData[["exprs"]] 
fdata <- data.present@featureData@data 

### Batch
## With limma (recommended)
batch1 <- factor(targets$Age)
batch2 <- factor(targets$Race)
group <- factor(x = targets$Condition, levels = unique(targets$Condition))
design1 <- model.matrix(~0+group)
nb <- removeBatchEffect(normdata, batch = batch1, batch2 = batch2,
                        design = design1) 

### Quality control
library(ggplot2) 
normdata.scale <- t(scale(t(nb), scale = F)) 
pc <- prcomp(normdata.scale) 
pcr <- data.frame(pc$rotation, Group = targets$Condition) 
sp <- ggplot(pcr, aes(PC1, PC2, color = Group)) + geom_point(size = 3) 
sp
sp + scale_color_manual(values=c("blue", "red"))
sp+geom_label(aes(label = targets$FileName))
library(AgiMicroRna)
boxplotMicroRna(object = nb)
RleMicroRna(object = nb)
hierclusMicroRna(object = nb, methdis = "euclidean", methclu = "complete",
                 sel = F)
normdata2 <- nb 
colnames(normdata2) <- targets$Condition
hierclusMicroRna(object = normdata2, methdis = "euclidean",
                 methclu = "complete", sel = F)
library(pheatmap)
library(gplots)
# pheatmap(cor(nb), labels_row = targets$Condition, labels_col = targets$Condition, 
# color = bluered(256), border_color = NA, 
# clustering_distance_rows = "correlation", 
# clustering_distance_cols = "correlation")

## Plot saving
tiff('boxplot_LB.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
par(mar=c(7,3,0,0)) 
boxplotMicroRna(object = nb, ylab = "Gene expression", xlab = "")
dev.off()

tiff('PCA_LB.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
sp <- ggplot(pcr, aes(PC1, PC2, color = Group)) + geom_point(size = 3) ## Zarchi
sp + scale_color_manual(values=c("blue", "red"))
dev.off()
par(mar=c(0,3,3,0)) 

tiff('heatmap_LB.tiff', units="in", width=7, height=7, res=600, compression = 'lzw')
pheatmap(cor(normdata.scale), labels_row = targets$Condition, labels_col = targets$Condition, 
         color = bluered(256), border_color = NA, 
         clustering_distance_rows = "correlation", 
         clustering_distance_cols = "correlation")
dev.off()

### Statistical analysis
## Groups
rownames(design1) <- rownames(targets)
## Means
fit <- lmFit(object = nb, design = design1) 
o <- order(fit$Amean, decreasing = T)
dup <- duplicated(data.present@featureData@data[["SYMBOL"]] [o])
fit.unique <- fit[o,][!dup,]
dfit <- data.frame(fit.unique)
## log2FC
cm <- makeContrasts(contrasts = c("groupSCZ - groupCTL"), 
                    levels = design1) 
fit2 <- contrasts.fit(fit = fit.unique, contrasts = cm)
head(fit2[["coefficients"]])
dfit2 <- data.frame(fit2)
## p.Value & adj.p.Value
fit3 <- eBayes(fit = fit2)
output <- topTable(fit = fit3, coef = "groupSCZ - groupCTL", number = Inf,
                   adjust.method = "BH", sort.by = "logFC")
output$PROBEID <- rownames(output)
output.annot <- merge(x = output, y = annot, by = "PROBEID", all.x = T)
genes <- subset(x = output.annot, abs(logFC) >= 0.69 & adj.P.Val < 0.001)
genes_up <- subset(x = output.annot, logFC >= 0.69 & adj.P.Val < 0.001)
genes_down <- subset(x = output.annot, logFC <= (-0.69) & adj.P.Val < 0.001)

### Export
write.table(x = genes, file = "LB_DEG.txt", quote = F, sep = "\t")
write.table(x = genes_up, file = "LB_DEG_up.txt", quote = F, sep = "\t")
write.table(x = genes_down, file = "LB_DEG_down.txt", quote = F, sep = "\t")

### Split
LB <- read.delim(file = "LB_DEG.txt", sep = "\t")
LB_up <- read.delim(file = "LB_DEG_up.txt", sep = "\t")
LB_down <- read.delim(file = "LB_DEG_down.txt", sep = "\t")
split <- strsplit(LB$SYMBOL, "//")
split_up <- strsplit(LB_up$SYMBOL, "//")
split_down <- strsplit(LB_down$SYMBOL, "//")
mat <- matrix(unlist(split), ncol = 1, byrow = F)
mat_up <- matrix(unlist(split_up), ncol = 1, byrow = F)
mat_down <- matrix(unlist(split_down), ncol = 1, byrow = F)
df <- as.data.frame(mat)
df_up <- as.data.frame(mat_up)
df_down <- as.data.frame(mat_down)
write.table(x = df, file = "LB_DEG_split.txt", quote = F, sep = "\t")
write.table(x = df_up, file = "LB_DEG_split_up.txt", quote = F, sep = "\t")
write.table(x = df_down, file = "LB_DEG_split_down.txt", quote = F, sep = "\t")
## Remove duplicates

### lncRNA finding
LB_2 <- read.delim(file = "LB_DEG_split.txt", sep = "\t")
LB_up_2 <- read.delim(file = "LB_DEG_split_up.txt", sep = "\t")
LB_down_2 <- read.delim(file = "LB_DEG_split_down.txt", sep = "\t")
colnames(LB_2) <- "SYMBOL"
colnames(LB_up_2) <- "SYMBOL"
colnames(LB_down_2) <- "SYMBOL"
lnc <- read.delim(file = "RNA_long_non-coding.txt", sep = "\t")
annot2 <- merge(x = lnc, y = LB_2, by = "SYMBOL", all.x = F)
annot2_up <- merge(x = lnc, y = LB_up_2, by = "SYMBOL", all.x = F)
annot2_down <- merge(x = lnc, y = LB_down_2, by = "SYMBOL", all.x = F)
write.table(x = annot2, file = "LB_lncRNA.txt", quote = F, sep = "\t")
write.table(x = annot2_up, file = "LB_lncRNA_up.txt", quote = F, sep = "\t")
write.table(x = annot2_down, file = "LB_lncRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### Blood/Brain_lncRNA/mRNA
Blood_lncRNA <- read.delim(file = "LB_lncRNA.txt", sep = "\t")
Blood_DEG <- read.delim(file = "LB_DEG_split.txt", sep = "\t")
colnames(Blood_DEG) <- "SYMBOL"
Brain_lncRNA <- read.delim(file = "HPC_lncRNA.txt", sep = "\t")
Brain_DEG <- read.delim(file = "HPC_DEG_split.txt", sep = "\t")
colnames(Brain_DEG) <- "SYMBOL"
BB_lncRNA <- merge(x = Blood_lncRNA, y = Brain_lncRNA, by = "SYMBOL", all.x = F)
BB_DEG <- merge(x = Blood_DEG, y = Brain_DEG, by = "SYMBOL", all.x = F)
write.table(x = BB_lncRNA, file = "Blood_Brain_HPC_lncRNA.txt", quote = F, sep = "\t")
write.table(x = BB_DEG, file = "Blood_Brain_HPC_DEG.txt", quote = F, sep = "\t")

### miRNA-gene interaction
LB_miR <- read.delim(file = "LB_miRNA.TXT", sep = "\t")
miRTar <- read.delim(file = "mirTarBase_human_strong.txt", sep = "\t")
annot4 <- merge(x = miRTar, y = LB_miR, by = "miRNA", all.x = F)
write.table(x = annot4, file = "LB_miRNA_target_gene.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/mRNA finding
target_gene <- read.delim(file = "LB_target_gene.txt", sep = "\t")
DEG_split_up <- read.delim(file = "LB_DEG_split_up.txt", sep = "\t")
DEG_split_down <- read.delim(file = "LB_DEG_split_down.txt", sep = "\t")
ceRNA_mRNA_up <- merge(x = target_gene, y = DEG_split_up, by = "Gene", all.x = F)
ceRNA_mRNA_down <- merge(x = target_gene, y = DEG_split_down, by = "Gene", all.x = F)
write.table(x = ceRNA_mRNA_up, file = "LB_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_mRNA_down, file = "LB_ceRNA_mRNA_down.txt", quote = F, sep = "\t")

miRNA_target_gene <- read.delim(file = "LB_miRNA_target_gene.txt", sep = "\t")
ceRNA_mRNA_up_2 <- read.delim(file = "LB_ceRNA_mRNA_up.txt", sep = "\t")
ceRNA_mRNA_down_2 <- read.delim(file = "LB_ceRNA_mRNA_down.txt", sep = "\t")
miRNA_ceRNA_mRNA_up <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_up_2, by = "Gene", all.x = F)
miRNA_ceRNA_mRNA_down <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_down_2, by = "Gene", all.x = F)
write.table(x = miRNA_ceRNA_mRNA_up, file = "LB_miRNA_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = miRNA_ceRNA_mRNA_down, file = "LB_miRNA_ceRNA_mRNA_down.txt", quote = F, sep = "\t")

### lncRNAs
miRNA_ceRNA_mRNA_up <- read.delim(file = "LB_miRNA_ceRNA_mRNA_up.txt", sep = "\t")
miRNA_ceRNA_mRNA_down <- read.delim(file = "LB_miRNA_ceRNA_mRNA_down.txt", sep = "\t")
LncBase <- read.delim(file = "LB_LncBase.txt", sep = "\t")
lncRNA_miRNA_up <- merge(x = LncBase, y = miRNA_ceRNA_mRNA_up, by = "miRNA", all.x = F)
lncRNA_miRNA_down <- merge(x = LncBase, y = miRNA_ceRNA_mRNA_down, by = "miRNA", all.x = F)
lncRNA_miRNA_bind <- rbind(lncRNA_miRNA_up[,1:2], lncRNA_miRNA_down[,1:2])
write.table(x = lncRNA_miRNA_bind, file = "LB_lncRNA_miRNA.txt", quote = F, sep = "\t")
## Remove duplicates
lncRNA_miRNA <- read.delim(file = "LB_lncRNA_miRNA.TXT", sep = "\t")
lncRNA_pot_1 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA_up, by = "miRNA", all.x = F)
lncRNA_pot_2 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA_down, by = "miRNA", all.x = F)
write.table(x = lncRNA_pot_1, file = "LB_lncRNA_pot_miRNA_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = lncRNA_pot_2, file = "LB_lncRNA_pot_miRNA_ceRNA_mRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/lncRNA/same expression
lncRNA_pot_up <- read.delim(file = "LB_lncRNA_pot_mRNA_up.TXT", sep = "\t")
lncRNA_pot_down <- read.delim(file = "LB_lncRNA_pot_mRNA_down.TXT", sep = "\t")
lncRNA_up <- read.delim(file = "LB_lncRNA_up.TXT", sep = "\t")
lncRNA_down <- read.delim(file = "LB_lncRNA_down.TXT", sep = "\t")
annot5 <- merge(x = lncRNA_up, y = lncRNA_pot_up, by = "SYMBOL", all.x = F)
annot6 <- merge(x = lncRNA_down, y = lncRNA_pot_down, by = "SYMBOL", all.x = F)
write.table(x = annot5, file = "LB_ceRNA_lncRNA_up.txt", quote = F, sep = "\t")
write.table(x = annot6, file = "LB_ceRNA_lncRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA network
ceRNA_lncRNA_up <- read.delim(file = "LB_ceRNA_lncRNA_up.txt", sep = "\t")
ceRNA_lncRNA_down <- read.delim(file = "LB_ceRNA_lncRNA_down.txt", sep = "\t")
lncRNA_miRNA <- read.delim(file = "LB_lncRNA_miRNA.TXT", sep = "\t")
lnc_mi_up <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA_up, by = "SYMBOL", all.x = F)
lnc_mi_down <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA_down, by = "SYMBOL", all.x = F)
miRNA_ceRNA_mRNA_up <- read.delim(file = "LB_miRNA_ceRNA_mRNA_up.txt", sep = "\t")
miRNA_ceRNA_mRNA_down <- read.delim(file = "LB_miRNA_ceRNA_mRNA_down.txt", sep = "\t")
ceRNA_up <- merge(x = miRNA_ceRNA_mRNA_up, y = lnc_mi_up, by = "miRNA", all.x = F)
ceRNA_down <- merge(x = miRNA_ceRNA_mRNA_down, y = lnc_mi_down, by = "miRNA", all.x = F)
lnc_mi_up2 <- merge(x = lnc_mi_up, y = ceRNA_up, by = "miRNA", all.x = F)
lnc_mi_down2 <- merge(x = lnc_mi_down, y = ceRNA_down, by = "miRNA", all.x = F)
write.table(x = lnc_mi_up2, file = "LB_lnc_mi_up.txt", quote = F, sep = "\t")
write.table(x = lnc_mi_down2, file = "LB_lnc_mi_down.txt", quote = F, sep = "\t")
write.table(x = ceRNA_up, file = "LB_ceRNA_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_down, file = "LB_ceRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates
## Remove lncRNAs from ceRNA_up & _down
ceRNA_up2 <- read.delim(file = "LB_ceRNA_up.txt", sep = "\t")
ceRNA_down2 <- read.delim(file = "LB_ceRNA_down.txt", sep = "\t")
ceRNA_up2 <- ceRNA_up2[,1:2]
ceRNA_down2 <- ceRNA_down2[,1:2]
colnames(ceRNA_up2) <- c("miRNA", "Gene")
colnames(ceRNA_down2) <- c("miRNA", "Gene")
lnc_mi_up3 <- read.delim(file = "LB_lnc_mi_up.txt", sep = "\t")
lnc_mi_down3 <- read.delim(file = "LB_lnc_mi_down.txt", sep = "\t")
lnc_mi_up3 <- lnc_mi_up3[,1:2]
lnc_mi_down3 <- lnc_mi_down3[,1:2]
colnames(lnc_mi_up3) <- c("miRNA", "Gene")
colnames(lnc_mi_down3) <- c("miRNA", "Gene")
ceRNA_network_up <- rbind(ceRNA_up2, lnc_mi_up3)
ceRNA_network_down <- rbind(ceRNA_down2, lnc_mi_down3)
write.table(x = ceRNA_network_up, file = "LB_ceRNA_network_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_network_down, file = "LB_ceRNA_network_down.txt", quote = F, sep = "\t")

### Venn diagram
install.packages("VennDiagram")
library(VennDiagram)
venndata <- read.delim(file = "Venn.TXT", sep = "\t")
venndata[venndata==""] <- NA
venn.diagram(x = list("B46_split" = venndata$B46_split,
                      "B46_target" = venndata$B46_target),
             filename = "plot_B46.tiff", na = "remove") 
venn.diagram(x = list("HPC_split" = venndata$HPC_split,
                      "HPC_target" = venndata$HPC_target),
             filename = "plot_HPC.tiff", na = "remove") 
venn.diagram(x = list("PBMC_split" = venndata$PBMC_split,
                      "PBMC_target" = venndata$PBMC_target),
             filename = "plot_PBMC.tiff", na = "remove") 
venn.diagram(x = list("STR_split" = venndata$STR_split,
                      "STR_target" = venndata$STR_target),
             filename = "plot_STR.tiff", na = "remove") 

### Common genes
B46_split <- data.frame(na.omit(venndata$B46_split))
colnames(B46_split) <- "SYMBOL"
B46_target <- data.frame(na.omit(venndata$B46_target))
colnames(B46_target) <- "SYMBOL"
HPC_split <- data.frame(na.omit(venndata$HPC_split))
colnames(HPC_split) <- "SYMBOL"
HPC_target <- data.frame(na.omit(venndata$HPC_target))
colnames(HPC_target) <- "SYMBOL"
PBMC_split <- data.frame(na.omit(venndata$PBMC_split))
colnames(PBMC_split) <- "SYMBOL"
PBMC_target <- data.frame(na.omit(venndata$PBMC_target))
colnames(PBMC_target) <- "SYMBOL"
STR_split <- data.frame(na.omit(venndata$STR_split))
colnames(STR_split) <- "SYMBOL"
STR_target <- data.frame(na.omit(venndata$STR_.target))
colnames(STR_target) <- "SYMBOL"
annot5 <- merge(x = PBMC_split, y = PBMC_target, by = "SYMBOL", all.x = F)
write.table(x = annot5, file = "STR_venn.txt", quote = F, sep = "\t")

### DEG threshold
annot6 <- merge(x = STR_DEG, y = annot5, by = "SYMBOL", all.x = F)
