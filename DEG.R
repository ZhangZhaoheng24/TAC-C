## For wheat, maize, rice and sorghum RNA-seq data
library(edgeR)

# Input gene expression data: RSEM expected count matrix
count=read.csv("count.csv",row.names=1,check.names=FALSE)

# Input sample group file
group=read.csv("group.csv",row.names=1)
group=factor(group[colnames(count),"group"],levels=c("Sample_1","Sample_2"))

# Differential gene expression analysis
y=DGEList(counts=count,group=group)
y=y[rowSums(y$counts)>0,,keep.lib.sizes=FALSE]
y=calcNormFactors(y)
design=model.matrix(~group)
y=estimateDisp(y,design)
fit=glmQLFit(y,design)
res=topTags(glmQLFTest(fit,coef=2),n=Inf)$table

# Filter DEGs
deg=subset(res,abs(logFC)>0 & FDR<0.05)

write.csv(res,"DEG_all.csv")
write.csv(deg,"DEG.csv")


## For SPL7&16 and ZM7698 RNA-seq data
library("DESeq2")

#input gene expression data： raw count matrix
count=read.csv("count.csv",row.names = 1)

#input sample group file
group=read.csv("group.csv")


dds=DESeqDataSetFromMatrix(countData = count,colData = group,design = ~ group)
deg=DESeq(dds)
res=results(deg)
write.csv(res,"deg.csv")
