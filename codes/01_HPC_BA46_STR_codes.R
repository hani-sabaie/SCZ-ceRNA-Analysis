### Work directory
setwd("C:/Users/...")
getwd()
dir()

### affy & limma
library(affy)
library(limma)

### Read
targets <- readTargets(file = "Targets_BHS_after_del.TXT", sep = "\t")
rownames(targets) <- targets$FileName 

### Normalization
spnorm <- read.table(file = "Seprate_norm_after_del.TXT", sep = "\t", header = T)
rownames(spnorm) <- spnorm$X
spnorm <- spnorm[,-1]

memory.limit(size = 20000)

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
dim(spnorm)
library(genefilter)
IQRs <- apply(spnorm, 1, IQR)
f1 <- pOverA(0.25, log2(100))
f2 <- function(x){IQR(x) > median(IQRs)}
ff <- filterfun(f1, f2)
selected <- genefilter(spnorm, ff)
sum(selected) 
data.present <- spnorm[selected, ]
data.present2 <- eset[selected]
class(spnorm)
class(data.present)
dim(spnorm)
dim(data.present)

### Update & complete normal data
normdata <- data.present

### Batch
## With limma (recommended)
batch1 <- factor(targets$Pmi)
batch2 <- factor(targets$Race)
batch3 <- factor(targets$Area)
contrasts(batch1) <- contr.sum(levels(batch1)) 
contrasts(batch2) <- contr.sum(levels(batch2)) 
contrasts(batch3) <- contr.sum(levels(batch3)) 
covariates <- model.matrix(~batch1+batch2+batch3) 
covariates <- covariates[,-1]
group <- factor(x = targets$Condition, levels = unique(targets$Condition))
design1 <- model.matrix(~0+group)
nb <- removeBatchEffect(normdata, covariates=covariates,
                        design=design1)

### Quality control
library(ggplot2) 
normdata.scale <- t(scale(t(nb), scale = F))
pc <- prcomp(normdata.scale) 
pcr <- data.frame(pc$rotation, Group = targets$Condition) 
sp <- ggplot(pcr, aes(PC1, PC2, color = Group)) + geom_point(size = 2)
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
tiff('boxplot_brain.tiff', units="in", width=18, height=6, res=600, compression = 'lzw')
par(mar=c(7,3,0,0)) 
boxplotMicroRna(object = nb, ylab = "Gene expression", xlab = "")
dev.off()

tiff('PCA_brain.tiff', units="in", width=8, height=6, res=600, compression = 'lzw')
sp <- ggplot(pcr, aes(PC1, PC2, color = Group)) + geom_point(size = 3) ## Zarchi
sp + scale_color_manual(values=c("blue", "red"))
dev.off()

tiff('heatmap_brain.tiff', units="in", width=15, height=15, res=600, compression = 'lzw')
par(mar=c(0,3,3,0)) 
pheatmap(cor(normdata.scale), labels_row = targets$Condition, labels_col = targets$Condition, 
         color = bluered(256), border_color = NA, 
         clustering_distance_rows = "correlation", 
         clustering_distance_cols = "correlation")
dev.off()

tiff('A_brain.tiff', units="in", width=12, height=14, res=600, compression = 'lzw')
hierclusMicroRna(object = normdata2, methdis = "euclidean", methclu = "complete",
                 sel = F)
dev.off()

### Statistical analysis
## Groups
rownames(design1) <- rownames(targets)
## Means
fit <- lmFit(object = nb[,68:102], design = design1[68:102,]) 
o <- order(fit$Amean, decreasing = T)
dup <- duplicated(data.present2@featureData@data[["SYMBOL"]] [o])
fit.unique <- fit[o,][!dup,]
dfit <- data.frame(fit.unique)
## log2FC
cm <- makeContrasts(contrasts = c("groupSCZ - groupCTL"), 
                    levels = design1) 
fit2 <- contrasts.fit(fit = fit.unique, contrasts = cm)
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
write.table(x = genes, file = "STR_DEG.txt", quote = F, sep = "\t")
write.table(x = genes_up, file = "STR_DEG_up.txt", quote = F, sep = "\t")
write.table(x = genes_down, file = "STR_DEG_down.txt", quote = F, sep = "\t")

### Split
S <- read.delim(file = "STR_DEG.txt", sep = "\t")
S_up <- read.delim(file = "STR_DEG_up.txt", sep = "\t")
S_down <- read.delim(file = "STR_DEG_down.txt", sep = "\t")
split <- strsplit(S$SYMBOL, "//")
split_up <- strsplit(S_up$SYMBOL, "//")
split_down <- strsplit(S_down$SYMBOL, "//")
mat <- matrix(unlist(split), ncol = 1, byrow = F)
mat_up <- matrix(unlist(split_up), ncol = 1, byrow = F)
mat_down <- matrix(unlist(split_down), ncol = 1, byrow = F)
df <- as.data.frame(mat)
df_up <- as.data.frame(mat_up)
df_down <- as.data.frame(mat_down)
write.table(x = df, file = "STR_DEG_split.txt", quote = F, sep = "\t")
write.table(x = df_up, file = "STR_DEG_split_up.txt", quote = F, sep = "\t")
write.table(x = df_down, file = "STR_DEG_split_down.txt", quote = F, sep = "\t")
## Remove duplicates

### lncRNA finding
S_2 <- read.delim(file = "STR_DEG_split.txt", sep = "\t")
S_up_2 <- read.delim(file = "STR_DEG_split_up.txt", sep = "\t")
S_down_2 <- read.delim(file = "STR_DEG_split_down.txt", sep = "\t")
colnames(S_2) <- "SYMBOL"
colnames(S_up_2) <- "SYMBOL"
colnames(S_down_2) <- "SYMBOL"
lnc <- read.delim(file = "RNA_long_non-coding.txt", sep = "\t")
annot2 <- merge(x = lnc, y = S_2, by = "SYMBOL", all.x = F)
annot2_up <- merge(x = lnc, y = S_up_2, by = "SYMBOL", all.x = F)
annot2_down <- merge(x = lnc, y = S_down_2, by = "SYMBOL", all.x = F)
write.table(x = annot2, file = "STR_lncRNA.txt", quote = F, sep = "\t")
write.table(x = annot2_up, file = "STR_lncRNA_up.txt", quote = F, sep = "\t")
write.table(x = annot2_down, file = "STR_lncRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### miRNA-gene interaction
miR <- read.delim(file = "STR_miRNA.TXT", sep = "\t")
miRTar <- read.delim(file = "mirTarBase_human_strong.txt", sep = "\t")
annot4 <- merge(x = miRTar, y = miR, by = "miRNA", all.x = F)
write.table(x = annot4, file = "STR_miRNA_target_gene.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/mRNA finding
target_gene <- read.delim(file = "STR_target_gene.txt", sep = "\t")
DEG_split_up <- read.delim(file = "STR_DEG_split_up.txt", sep = "\t")
DEG_split_down <- read.delim(file = "STR_DEG_split_down.txt", sep = "\t")
ceRNA_mRNA_up <- merge(x = target_gene, y = DEG_split_up, by = "Gene", all.x = F)
ceRNA_mRNA_down <- merge(x = target_gene, y = DEG_split_down, by = "Gene", all.x = F)
write.table(x = ceRNA_mRNA_up, file = "STR_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_mRNA_down, file = "STR_ceRNA_mRNA_down.txt", quote = F, sep = "\t")

miRNA_target_gene <- read.delim(file = "STR_miRNA_target_gene.txt", sep = "\t")
ceRNA_mRNA_up_2 <- read.delim(file = "STR_ceRNA_mRNA_up.txt", sep = "\t")
ceRNA_mRNA_down_2 <- read.delim(file = "STR_ceRNA_mRNA_down.txt", sep = "\t")
miRNA_ceRNA_mRNA_up <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_up_2, by = "Gene", all.x = F)
miRNA_ceRNA_mRNA_down <- merge(x = miRNA_target_gene, y = ceRNA_mRNA_down_2, by = "Gene", all.x = F)
write.table(x = miRNA_ceRNA_mRNA_up, file = "STR_miRNA_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = miRNA_ceRNA_mRNA_down, file = "STR_miRNA_ceRNA_mRNA_down.txt", quote = F, sep = "\t")

### lncRNAs
miRNA_ceRNA_mRNA_up <- read.delim(file = "STR_miRNA_ceRNA_mRNA_up.txt", sep = "\t")
miRNA_ceRNA_mRNA_down <- read.delim(file = "STR_miRNA_ceRNA_mRNA_down.txt", sep = "\t")
LncBase <- read.delim(file = "STR_LncBase.txt", sep = "\t")
lncRNA_miRNA_up <- merge(x = LncBase, y = miRNA_ceRNA_mRNA_up, by = "miRNA", all.x = F)
lncRNA_miRNA_down <- merge(x = LncBase, y = miRNA_ceRNA_mRNA_down, by = "miRNA", all.x = F)
lncRNA_miRNA_bind <- rbind(lncRNA_miRNA_up[,1:2], lncRNA_miRNA_down[,1:2])
write.table(x = lncRNA_miRNA_bind, file = "STR_lncRNA_miRNA.txt", quote = F, sep = "\t")
## Remove duplicates
lncRNA_miRNA <- read.delim(file = "STR_lncRNA_miRNA.TXT", sep = "\t")
lncRNA_pot_1 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA_up, by = "miRNA", all.x = F)
lncRNA_pot_2 <- merge(x = lncRNA_miRNA, y = miRNA_ceRNA_mRNA_down, by = "miRNA", all.x = F)
write.table(x = lncRNA_pot_1, file = "STR_lncRNA_pot_miRNA_ceRNA_mRNA_up.txt", quote = F, sep = "\t")
write.table(x = lncRNA_pot_2, file = "STR_lncRNA_pot_miRNA_ceRNA_mRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA/lncRNA/same expression
lncRNA_pot_up <- read.delim(file = "STR_lncRNA_pot_mRNA_up.TXT", sep = "\t")
lncRNA_pot_down <- read.delim(file = "STR_lncRNA_pot_mRNA_down.TXT", sep = "\t")
lncRNA_up <- read.delim(file = "STR_lncRNA_up.TXT", sep = "\t")
lncRNA_down <- read.delim(file = "STR_lncRNA_down.TXT", sep = "\t")
annot5 <- merge(x = lncRNA_up, y = lncRNA_pot_up, by = "SYMBOL", all.x = F)
annot6 <- merge(x = lncRNA_down, y = lncRNA_pot_down, by = "SYMBOL", all.x = F)
write.table(x = annot5, file = "STR_ceRNA_lncRNA_up.txt", quote = F, sep = "\t")
write.table(x = annot6, file = "STR_ceRNA_lncRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates

### ceRNA network
ceRNA_lncRNA_up <- read.delim(file = "STR_ceRNA_lncRNA_up.txt", sep = "\t")
ceRNA_lncRNA_down <- read.delim(file = "STR_ceRNA_lncRNA_down.txt", sep = "\t")
lncRNA_miRNA <- read.delim(file = "STR_lncRNA_miRNA.TXT", sep = "\t")
lnc_mi_up <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA_up, by = "SYMBOL", all.x = F)
lnc_mi_down <- merge(x = lncRNA_miRNA, y = ceRNA_lncRNA_down, by = "SYMBOL", all.x = F)
miRNA_ceRNA_mRNA_up <- read.delim(file = "STR_miRNA_ceRNA_mRNA_up.txt", sep = "\t")
miRNA_ceRNA_mRNA_down <- read.delim(file = "STR_miRNA_ceRNA_mRNA_down.txt", sep = "\t")
ceRNA_up <- merge(x = miRNA_ceRNA_mRNA_up, y = lnc_mi_up, by = "miRNA", all.x = F)
ceRNA_down <- merge(x = miRNA_ceRNA_mRNA_down, y = lnc_mi_down, by = "miRNA", all.x = F)
lnc_mi_up2 <- merge(x = lnc_mi_up, y = ceRNA_up, by = "miRNA", all.x = F)
lnc_mi_down2 <- merge(x = lnc_mi_down, y = ceRNA_down, by = "miRNA", all.x = F)
write.table(x = lnc_mi_up2, file = "STR_lnc_mi_up.txt", quote = F, sep = "\t")
write.table(x = lnc_mi_down2, file = "STR_lnc_mi_down.txt", quote = F, sep = "\t")
write.table(x = ceRNA_up, file = "STR_ceRNA_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_down, file = "STR_ceRNA_down.txt", quote = F, sep = "\t")
## Remove duplicates
## Remove lncRNAs from ceRNA_up & _down
ceRNA_up2 <- read.delim(file = "STR_ceRNA_up.txt", sep = "\t")
ceRNA_down2 <- read.delim(file = "STR_ceRNA_down.txt", sep = "\t")
ceRNA_up2 <- ceRNA_up2[,1:2]
ceRNA_down2 <- ceRNA_down2[,1:2]
colnames(ceRNA_up2) <- c("miRNA", "Gene")
colnames(ceRNA_down2) <- c("miRNA", "Gene")
lnc_mi_up3 <- read.delim(file = "STR_lnc_mi_up.txt", sep = "\t")
lnc_mi_down3 <- read.delim(file = "STR_lnc_mi_down.txt", sep = "\t")
lnc_mi_up3 <- lnc_mi_up3[,1:2]
lnc_mi_down3 <- lnc_mi_down3[,1:2]
colnames(lnc_mi_up3) <- c("miRNA", "Gene")
colnames(lnc_mi_down3) <- c("miRNA", "Gene")
ceRNA_network_up <- rbind(ceRNA_up2, lnc_mi_up3)
ceRNA_network_down <- rbind(ceRNA_down2, lnc_mi_down3)
write.table(x = ceRNA_network_up, file = "STR_ceRNA_network_up.txt", quote = F, sep = "\t")
write.table(x = ceRNA_network_down, file = "STR_ceRNA_network_down.txt", quote = F, sep = "\t")

### Venn diagram
install.packages("VennDiagram")
library(VennDiagram)
library(RColorBrewer)

venndata <- read.delim(file = "Venn_lncRNA.TXT", sep = "\t")
venndata[venndata==""] <- NA
myCol <- brewer.pal(4, "Set2")
venn.diagram(
  x = list(venndata$HPC, venndata$BA46, venndata$STR, venndata$LB),
  category.names = c("HPC" , "BA46" , "STR", "LB"),
  filename = "venn_brain_lncRNA.tiff",
  output=TRUE,
  
  # Output features
  imagetype="tiff" ,
  resolution = 600,
  compression = "lzw",
  
  # Circles
  lwd = 2,
  lty = 'blank',
  fill = myCol,
  
  # Numbers
  cex = .6,
  fontface = "bold",
  fontfamily = "sans",
  
  # Set names
  cat.cex = 0.6,
  cat.fontface = "bold",
  cat.default.pos = "outer",
  cat.fontfamily = "sans", na = "remove") 

### Aggregate for ceRNA details
net_down <- read.table(file = "STR_ceRNA_network_down.txt", sep = "\t", header = T)
net_up <- read.table(file = "STR_ceRNA_network_up.txt", sep = "\t", header = T)
library(annotate)
fx <- function(x){paste(unique(x), sep = "", collapse = ", ")}
agg_down <- aggregate(x = net_down, by= list(net_down$miRNA), fx) 
agg_down <- agg_down[, -1]
agg_up <- aggregate(x = net_up, by= list(net_up$miRNA), fx) 
agg_up <- agg_up[, -1]
write.table(x = agg_down, file = "STR_network_down_final.txt", sep = "\t")
write.table(x = agg_up, file = "STR_network_up_final.txt", sep = "\t")
