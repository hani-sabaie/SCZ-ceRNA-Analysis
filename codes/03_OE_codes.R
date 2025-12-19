### Work directory
setwd("E:/Hani/Genetics/Projects/ceRNA & SCZ_OE/OE/GSE73129_RAW_3")
getwd()
dir()

### affy & limma
library(affy)
library(limma)

### Read
targets <- readTargets(file = "Targets_OE_after_del.TXT", sep = "\t")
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
batch2 <- factor(targets$Gender)
batch3 <- factor(targets$smoking)
contrasts(batch1) <- contr.sum(levels(batch1)) 
contrasts(batch2) <- contr.sum(levels(batch2))
contrasts(batch3) <- contr.sum(levels(batch3)) 
covariates <- model.matrix(~batch1+batch2+batch3) 
covariates <- covariates[,-1]
group <- factor(x = targets$Condition, levels = unique(targets$Condition))
design1 <- model.matrix(~0+group)
nb <- removeBatchEffect(normdata, covariates=covariates,
                        design=design1) 
normaldata <- nb
write.table(x = normaldata, file = "normaldata.txt", sep = "\t")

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
hierclusMicroRna(object = heat[, 9:44], methdis = "euclidean", methclu = "complete",
                 sel = F)
normdata2 <- heat[, 9:44] ## Change name, optional 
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
tiff('boxplot_OE.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
par(mar=c(9,5,0,0)) 
boxplotMicroRna(object = nb, ylab = "Gene expression", xlab = "", colorfill = "red")
dev.off()

tiff('PCA_OE.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
sp <- ggplot(pcr, aes(PC1, PC2, color = Group)) + geom_point(size = 3) ## Zarchi
sp + scale_color_manual(values=c("blue", "red"))
dev.off()
par(mar=c(0,3,3,0)) 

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
write.table(x = output.annot, file = "for_volcano.txt", sep = "\t")
genes <- subset(x = output.annot, abs(logFC) > 1.585 & adj.P.Val < 0.001)
genes_up <- subset(x = output.annot, logFC > 1.585 & adj.P.Val < 0.001)
genes_down <- subset(x = output.annot, logFC < (-1.585) & adj.P.Val < 0.001)

### Export
write.table(x = genes, file = "OE_DEG.txt", quote = F, sep = "\t")
write.table(x = genes_up, file = "OE_DEG_up.txt", quote = F, sep = "\t")
write.table(x = genes_down, file = "OE_DEG_down.txt", quote = F, sep = "\t")

### Split
S <- read.delim(file = "OE_DEG.txt", sep = "\t")
S_up <- read.delim(file = "OE_DEG_up.txt", sep = "\t")
S_down <- read.delim(file = "OE_DEG_down.txt", sep = "\t")
split <- strsplit(S$SYMBOL, "//")
split_up <- strsplit(S_up$SYMBOL, "//")
split_down <- strsplit(S_down$SYMBOL, "//")
mat <- matrix(unlist(split), ncol = 1, byrow = F)
mat_up <- matrix(unlist(split_up), ncol = 1, byrow = F)
mat_down <- matrix(unlist(split_down), ncol = 1, byrow = F)
df <- as.data.frame(mat)
df_up <- as.data.frame(mat_up)
df_down <- as.data.frame(mat_down)
write.table(x = df, file = "OE_DEG_split.txt", quote = F, sep = "\t")
write.table(x = df_up, file = "OE_DEG_split_up.txt", quote = F, sep = "\t")
write.table(x = df_down, file = "OE_DEG_split_down.txt", quote = F, sep = "\t")
## Remove duplicates

### lncRNA finding
OE_2 <- read.delim(file = "OE_DEG_split.txt", sep = "\t")
colnames(OE_2) <- "SYMBOL"
lnc <- read.delim(file = "RNA_long_non-coding.txt", sep = "\t")
annot2 <- merge(x = lnc, y = OE_2, by = "SYMBOL", all.x = F)
write.table(x = annot2, file = "OE_lncRNA.txt", quote = F, sep = "\t")
## Remove duplicates

### Heatmap
library(pheatmap)
library(gplots)
OE_lnc <- read.delim(file = "OE_lncRNA.txt", sep = "\t")
OE_DEG <- read.delim(file = "OE_DEG.txt", sep = "\t")
hp <- merge(x = OE_DEG, y = OE_lnc, by = "SYMBOL", all.x = F)
write.table(x = hp, file = "Fmh.txt", sep = "\t")

fmh <- read.table(file = "Fmh.TXT", sep = "\t", header = 1)
normdata <- read.table(file = "normaldata.txt", sep = "\t", header = 1)
for_heatmap <- merge(x = fmh, y = normdata, by = "PROBEID", all.x = F)
write.table(x = for_heatmap, file = "For_heatmap.txt", sep = "\t")

heat <- read.table(file = "For_heatmap.txt", sep = "\t", header = 1)
annot_col <- data.frame(Sample = rep(c("CTL", "SCZ"), c(17,19)))
row.names(annot_col) <- colnames(heat[, 9:44])
tiff('Heatmap_OE.tiff', units="in", width=7, height=7, res=300, compression = 'lzw')
pheatmap(heat[, 9:44], color = bluered(256), labels_row = heat$SYMBOL, fontsize_row = 9, show_rownames = T, 
         border_color = NA, annotation_col = annot_col, clustering_distance_cols = "euclidean")
dev.off()

### Volcano plot
library(EnhancedVolcano)
res <- read.delim(file = "for_volcano.txt", sep = "\t")
tiff('Volcano_OE.tiff', units="in", width=14, height=8, res=300, compression = 'lzw')
EnhancedVolcano(res,
                lab = res$SYMBOL,
                x = 'log2FoldChange',
                y = 'adj.P.Val',
                selectLab = F,
                xlab = bquote(~Log[2]~ 'fold change (FC)'),
                ylab = bquote(~-Log[10]~ "adjusted p-value"),
                legendLabels=c('Not significant', 'Log (base 2) FC', "adjusted p-value",
                               'adjusted p-value & Log (base 2) FC'),
                pCutoff = 10e-3,
                FCcutoff = 1.585,
                pointSize = 4.0,
                labSize = 6.0,
                labCol = 'black',
                labFace = 'bold',
                boxedLabels = F,
                colAlpha = 4/5,
                legendPosition = 'right',
                legendLabSize = 14,
                legendIconSize = 4.0,
                drawConnectors = TRUE,
                widthConnectors = 1.0,
                colConnectors = 'black')
dev.off()

### miRNA-gene interaction
miR <- read.delim(file = "OE_miRNA.TXT", sep = "\t")
miRTar <- read.delim(file = "mirTarBase_human_strong.txt", sep = "\t")
annot4 <- merge(x = miRTar, y = miR, by = "miRNA", all.x = F)
write.table(x = annot4, file = "OE_miRNA_target_gene.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/mRNA finding
target_gene <- read.delim(file = "OE_target_gene.txt", sep = "\t")
DEG <- read.delim(file = "OE_DEG_split.txt", sep = "\t")
ceRNA_mRNA <- merge(x = target_gene, y = DEG, by = "Gene", all.x = F)
write.table(x = ceRNA_mRNA, file = "OE_ceRNA_mRNA.txt", quote = F, sep = "\t")

miRNA_target_gene <- read.delim(file = "OE_miRNA_target_gene.txt", sep = "\t")
ceRNA_mRNA_2 <- read.delim(file = "OE_ceRNA_mRNA.txt", sep = "\t")
miRNA_ceRNA_mRNA <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_2, by = "Gene", all.x = F)
write.table(x = miRNA_ceRNA_mRNA, file = "OE_miRNA_ceRNA_mRNA.txt", quote = F, sep = "\t")

### lncRNAs
miRNA_ceRNA_mRNA <- read.delim(file = "OE_miRNA_ceRNA_mRNA.txt", sep = "\t")
LncBase <- read.delim(file = "LncBase.txt", sep = "\t")
lncRNA_miRNA <- merge(x = LncBase, y = miRNA_ceRNA_mRNA, by = "miRNA", all.x = F)
write.table(x = lncRNA_miRNA, file = "OE_lncRNA_miRNA.txt", quote = F, sep = "\t")
## Remove duplicates
lncRNA_miRNA <- read.delim(file = "OE_lncRNA_miRNA.TXT", sep = "\t")
lncRNA_pot_1 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA, by = "miRNA", all.x = F)
write.table(x = lncRNA_pot_1, file = "OE_lncRNA_pot_miRNA_ceRNA_mRNA.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA network
ceRNA_lncRNA <- read.delim(file = "OE_ceRNA_lncRNA.txt", sep = "\t")
lncRNA_miRNA <- read.delim(file = "OE_lncRNA_miRNA.TXT", sep = "\t")
lnc_mi <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA, by = "SYMBOL", all.x = F)
miRNA_ceRNA_mRNA <- read.delim(file = "OE_miRNA_ceRNA_mRNA.txt", sep = "\t")
ceRNA <- merge(x = miRNA_ceRNA_mRNA, y = lnc_mi, by = "miRNA", all.x = F)
lnc_mi <- merge(x = lnc_mi, y = ceRNA, by = "miRNA", all.x = F)
write.table(x = lnc_mi, file = "OE_lnc_mi.txt", quote = F, sep = "\t")
write.table(x = ceRNA, file = "OE_ceRNA.txt", quote = F, sep = "\t")
## Remove duplicates
## Remove lncRNAs from ceRNA
ceRNA2 <- read.delim(file = "OE_ceRNA.txt", sep = "\t")
ceRNA2 <- ceRNA2[,1:2]
colnames(ceRNA2) <- c("miRNA", "Gene")
lnc_mi_3 <- read.delim(file = "OE_lnc_mi.txt", sep = "\t")
lnc_mi_3 <- lnc_mi_3[,1:2]
colnames(lnc_mi_3) <- c("miRNA", "Gene")
ceRNA_network <- rbind(ceRNA2, lnc_mi_3)
write.table(x = ceRNA_network, file = "OE_ceRNA_network.txt", quote = F, sep = "\t")

### Same expression
network <- read.delim(file = "OE_ceRNA_network.txt", sep = "\t")
OE_up <- read.delim(file = "OE_DEG_split_up.txt", sep = "\t")
OE_down <- read.delim(file = "OE_DEG_split_down.txt", sep = "\t")
network_up <- merge(x = network, y = OE_up, by = "Gene", all.x = F)
network_down <- merge(x = network, y = OE_down, by = "Gene", all.x = F)
write.table(x = network_up, file = "OE_ceRNA_network_same_up.txt", quote = F, sep = "\t")
write.table(x = network_down, file = "OE_ceRNA_network_same_down.txt", quote = F, sep = "\t")

### Prep
normal <- read.delim(file = "normaldata.txt", sep = "\t")
genes <- read.delim(file = "OE_DEG.txt", sep = "\t")
select <- merge(x = genes, y = normal, by = "PROBEID", all.x = F)
write.table(x = select, file = "OE_select.txt", sep = "\t")

## prepare file
select2 <- read.delim(file = "OE_select.txt", sep = "\t")
rownames(select2) <- select2$X
select2 <- select2[, -1]
network <- read.delim(file = "OE_ceRNA_network.txt", sep = "\t")
select2 <- select2[unique(network$Gene),]

select2 <- t(select2)
write.table(x = select2, file = "OE_pre_cor.txt", sep = "\t")

### Correlation
mydata <- read.delim(file = "OE_pre_cor.txt", sep = "\t", header = 1)
colnames(mydata)[c(15, 18, 20, 21, 22, 24, 25)] <- c("SOX2-OT", "JAKMIP2-AS1", "AQP4-AS1", 
                                         "VWA8-AS1", "FLG-AS1", "WDR86-AS1", "SNTG2-AS1")
rownames(mydata) <- mydata$X                      
mydata <- mydata[,-1]
res <- cor(mydata)
library("Hmisc")
res2 <- rcorr(as.matrix(mydata))
M <- res2$r
p.mat <- res2$P
library(corrplot)
tiff('cor_OE.tiff', units="in", width=16, height=11, res=600, compression = 'lzw')
par(mar=c(9,3,0,0)) # mar accepts 4 digits for the bottom, left, top, and right margin, respectively
col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot(M, method="color", col=col(200),  
         type="upper", order="original", 
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45, #Text label color and rotation
         # Combine with significance
         p.mat = p.mat, sig.level = 0.01, insig = "blank", 
         # hide correlation coefficient on the principal diagonal
         diag=FALSE 
)
dev.off()


