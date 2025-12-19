### Work directory
setwd("E:/...")
getwd()
dir()

library(affy)
data <- ReadAffy()
image(data[,1])
deg <- AffyRNAdeg(data)
plotAffyRNAdeg(deg)

### Study table
library(GEOquery)
gse <- getGEO("GSE17612")
pheno <- gse[["GSE17612_series_matrix.txt.gz"]]@phenoData@data ## Cut & paste
write.table(x = pheno, file = "Pheno.txt", quote = F, sep = "\t")

### affy & limma
library(affy)
library(limma)

### Read
targets <- readTargets(file = "Targets.txt", sep = "\t")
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
normdata <- eset@assayData[["exprs"]] 
fdata <- eset@featureData@data 

### Batch
## With limma (recommended)
batch1 <- factor(targets$Age)
batch2 <- factor(targets$Gender)
batch3 <- factor(targets$pH)
batch4 <- factor(targets$pmdelay)

contrasts(batch1) <- contr.sum(levels(batch1)) 
contrasts(batch2) <- contr.sum(levels(batch2)) 
contrasts(batch3) <- contr.sum(levels(batch3)) 
contrasts(batch4) <- contr.sum(levels(batch4)) 

covariates <- model.matrix(~batch1+batch2) 
covariates <- covariates[,-1] 
group <- factor(x = targets$Group, levels = unique(targets$Group))
design1 <- model.matrix(~0+group)
nb <- removeBatchEffect(normdata, covariates=covariates,
                        design=design1) 
normaldata <- nb
write.table(x = normaldata, file = "normaldata.txt", sep = "\t")

### Quality control
library(ggplot2) 
normdata.scale <- t(scale(t(nb), scale = F)) 
pc <- prcomp(normdata.scale) 
pcr <- data.frame(pc$rotation, Group = targets$Group) 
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

## Plot saving
tiff('Boxplot.tiff', units="in", width=14, height=6, res=300, compression = 'lzw')
par(mar=c(9,5,2,2)) 
boxplotMicroRna(object = nb, ylab = "Gene expression", xlab = "", colorfill = "blue")
dev.off()

tiff('PCA.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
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
dup <- duplicated(eset@featureData@data[["SYMBOL"]] [o])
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
write.table(x = output.annot, file = "For_volcano.txt", sep = "\t")
genes <- subset(x = output.annot, abs(logFC) >= 0.5 & adj.P.Val < 0.001)
genes_up <- subset(x = output.annot, logFC >= 0.5 & adj.P.Val < 0.001)
genes_down <- subset(x = output.annot, logFC <= (-0.5) & adj.P.Val < 0.001)

### Export
write.table(x = genes, file = "DEG.txt", quote = F, sep = "\t")
write.table(x = genes_up, file = "DEG_up.txt", quote = F, sep = "\t")
write.table(x = genes_down, file = "DEG_down.txt", quote = F, sep = "\t")

### Split
S <- read.delim(file = "DEG.txt", sep = "\t")
S_up <- read.delim(file = "DEG_up.txt", sep = "\t")
S_down <- read.delim(file = "DEG_down.txt", sep = "\t")
split <- strsplit(S$SYMBOL, "//")
split_up <- strsplit(S_up$SYMBOL, "//")
split_down <- strsplit(S_down$SYMBOL, "//")
mat <- matrix(unlist(split), ncol = 1, byrow = F)
mat_up <- matrix(unlist(split_up), ncol = 1, byrow = F)
mat_down <- matrix(unlist(split_down), ncol = 1, byrow = F)
df <- as.data.frame(mat)
df_up <- as.data.frame(mat_up)
df_down <- as.data.frame(mat_down)
write.table(x = df, file = "DEG_split.txt", quote = F, sep = "\t")
write.table(x = df_up, file = "DEG_split_up.txt", quote = F, sep = "\t")
write.table(x = df_down, file = "DEG_split_down.txt", quote = F, sep = "\t")
## Remove duplicates

### lncRNA finding
OE_2 <- read.delim(file = "DEG_split.txt", sep = "\t")
lnc <- read.delim(file = "RNA_long_non-coding.txt", sep = "\t")
annot2 <- merge(x = lnc, y = OE_2, by = "SYMBOL", all.x = F)
write.table(x = annot2, file = "LncRNA.txt", quote = F, sep = "\t")
## Remove duplicates

### Heatmap
library(pheatmap)
library(gplots)
OE_lnc <- read.delim(file = "LncRNA.txt", sep = "\t")
OE_DEG <- read.delim(file = "DEG.txt", sep = "\t")
hp <- merge(x = OE_DEG, y = OE_lnc, by = "SYMBOL", all.x = F)
write.table(x = hp, file = "Fmh.txt", sep = "\t")

fmh <- read.table(file = "Fmh.TXT", sep = "\t", header = 1)
normdata <- read.table(file = "normaldata.txt", sep = "\t", header = 1)
for_heatmap <- merge(x = fmh, y = normdata, by = "PROBEID", all.x = F)
write.table(x = for_heatmap, file = "For_heatmap.txt", sep = "\t")

heat <- read.table(file = "For_heatmap.txt", sep = "\t", header = 1)
annot_col <- data.frame(Sample = rep(c("SCZ", "CTL"), c(28,23)))
row.names(annot_col) <- colnames(heat[, 2:52])
tiff('Heatmap.tiff', units="in", width=12, height=9, res=300, compression = 'lzw')
pheatmap(heat[, 2:52], color = bluered(256), labels_row = heat$SYMBOL, fontsize_row = 9, show_rownames = T, 
         border_color = NA, annotation_col = annot_col, cluster_cols = F,clustering_distance_cols = "euclidean")
dev.off()

### Volcano plot
library(EnhancedVolcano)
res <- read.delim(file = "For_volcano.txt", sep = "\t")
tiff('Volcano.tiff', units="in", width=14, height=8, res=300, compression = 'lzw')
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
                FCcutoff = 0.5,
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
miR <- read.delim(file = "miRNA.TXT", sep = "\t")
miRTar <- read.delim(file = "mirTarBase_human_strong.txt", sep = "\t")
annot4 <- merge(x = miRTar, y = miR, by = "miRNA", all.x = F)
write.table(x = annot4, file = "miRNA_target_gene.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/mRNA finding
target_gene <- read.delim(file = "Target gene.txt", sep = "\t")
DEG <- read.delim(file = "DEG_split.txt", sep = "\t")
ceRNA_mRNA <- merge(x = target_gene, y = DEG, by = "SYMBOL", all.x = F)
write.table(x = ceRNA_mRNA, file = "ceRNA_mRNA.txt", quote = F, sep = "\t")

miRNA_target_gene <- read.delim(file = "miRNA_target_gene.txt", sep = "\t")
ceRNA_mRNA_2 <- read.delim(file = "ceRNA_mRNA.txt", sep = "\t")
miRNA_ceRNA_mRNA <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_2, by = "SYMBOL", all.x = F)
write.table(x = miRNA_ceRNA_mRNA, file = "miRNA_ceRNA_mRNA.txt", quote = F, sep = "\t")

### lncRNAs 
miRNA_ceRNA_mRNA <- read.delim(file = "miRNA_ceRNA_mRNA.txt", sep = "\t")
LncBase <- read.delim(file = "LncBase.txt", sep = "\t")
lncRNA_miRNA <- merge(x = LncBase, y = miRNA_ceRNA_mRNA, by = "miRNA", all.x = F)
write.table(x = lncRNA_miRNA, file = "lncRNA_miRNA.txt", quote = F, sep = "\t")
## Remove duplicates
lncRNA_miRNA <- read.delim(file = "lncRNA_miRNA.TXT", sep = "\t")
lncRNA_pot_1 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA, by = "miRNA", all.x = F)
write.table(x = lncRNA_pot_1, file = "lncRNA_pot_miRNA_ceRNA_mRNA.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA network
ceRNA_lncRNA <- read.delim(file = "ceRNA_lncRNA.txt", sep = "\t")
lncRNA_miRNA <- read.delim(file = "lncRNA_miRNA.TXT", sep = "\t")
lnc_mi <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA, by = "lncRNA", all.x = F)
miRNA_ceRNA_mRNA <- read.delim(file = "miRNA_ceRNA_mRNA.txt", sep = "\t")
ceRNA <- merge(x = miRNA_ceRNA_mRNA, y = lnc_mi, by = "miRNA", all.x = F)
lnc_mi2 <- merge(x = lnc_mi, y = ceRNA, by = "miRNA", all.x = F)
write.table(x = lnc_mi2, file = "lnc_mi.txt", quote = F, sep = "\t")
write.table(x = ceRNA, file = "ceRNA.txt", quote = F, sep = "\t")
## Remove duplicates
## Remove lncRNAs in SYMBOL from ceRNA
ceRNA2 <- read.delim(file = "ceRNA.txt", sep = "\t")
lnc_mi_3 <- read.delim(file = "lnc_mi.txt", sep = "\t")
colnames(lnc_mi_3) <- c("miRNA", "SYMBOL")
ceRNA_network <- rbind(ceRNA2, lnc_mi_3)
write.table(x = ceRNA_network, file = "ceRNA_network.txt", quote = F, sep = "\t")

### Same expression
network <- read.delim(file = "ceRNA_network.txt", sep = "\t")
OE_up <- read.delim(file = "DEG_split_up.txt", sep = "\t")
OE_down <- read.delim(file = "DEG_split_down.txt", sep = "\t")
network_up <- merge(x = network, y = OE_up, by = "SYMBOL", all.x = F)
network_down <- merge(x = network, y = OE_down, by = "SYMBOL", all.x = F)
write.table(x = network_up, file = "ceRNA_network_same_up.txt", quote = F, sep = "\t")
write.table(x = network_down, file = "ceRNA_network_same_down.txt", quote = F, sep = "\t")
## Check excels

### Prep
normal <- read.delim(file = "normaldata.txt", sep = "\t")
genes <- read.delim(file = "DEG.txt", sep = "\t")
select <- merge(x = genes, y = normal, by = "PROBEID", all.x = F)
write.table(x = select, file = "select.txt", sep = "\t")

## prepare file
select2 <- read.delim(file = "select.txt", sep = "\t")
rownames(select2) <- select2$X
select2 <- select2[, -1]
network <- read.delim(file = "ceRNA_network.txt", sep = "\t")
select2 <- select2[unique(network$SYMBOL),]

select2 <- t(select2)
write.table(x = select2, file = "pre_cor.txt", sep = "\t")
## Ckeck file

### Correlation
mydata <- read.delim(file = "pre_cor.txt", sep = "\t", header = 1)
rownames(mydata) <- mydata$X                      
mydata <- mydata[,-1]
#colnames(mydata)[c(95, 99, 102, 103, 104, 105, 108)] <- c("FGD5-AS1", "CYTOR/MIR4435-2HG", "ZNF667-AS1", 
                                                     #"ASAP1-IT1", "TEX41", "RBPMS-AS1", "ASAP1-IT2")
write.table(x = mydata, file = "mydata.txt", sep = "\t")

### Adjusted
install.packages("remotes")
remotes::install_github("bcdudek/bcdstats")
library(bcdstats)
res2 <- adjust.corr(x = mydata,type = "pearson", adjust = "fdr")
M <- res2[["R"]][["r"]]
adj.p.mat <- res2[["P"]]

write.table(x = adj.p.mat, file = "adjpmat.txt", sep = "\t")
write.table(x = M, file = "M.txt", sep = "\t")

### Just high cor coefficient
M2 <- M # cor matrix

M2[M2 < 0.50] <- NA 
write.table(x = M2, file = "High cors.txt", sep = "\t")

p.mat2 <- adj.p.mat
p.mat2[p.mat2 > 0.001] <- NA
write.table(x = p.mat2, file = "sig_ps.txt", sep = "\t")

M <- read.delim(file = "M.txt", sep = "\t")
rownames(M) <- M$X
M <- M[, -1]
M <- as.matrix(M)
pmat <- read.delim(file = "pmat.txt", sep = "\t")
rownames(pmat) <- pmat$X
pmat <- pmat[, -1]
pmat <- as.matrix(pmat)
library(corrplot)
tiff('cor.tiff', units="in", width=20,height=14, res=300, compression = 'lzw')
par(mar=c(9,3,0,0)) 
col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))
corrplot(M, method="color", col=col(200),  
         type="upper", order="original", 
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45, # Text label color and rotation
         # Combine with significance
         p.mat = pmat, sig.level = 0.001, insig = "blank", 
         # hide correlation coefficient on the principal diagonal
         diag=FALSE
)
dev.off()
