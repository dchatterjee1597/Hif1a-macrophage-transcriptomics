.libPaths(c("environments/modern/library",.Library))
suppressPackageStartupMessages({library(DESeq2);library(ggplot2)})
source("R/display_style.R")
folder <- file.path("work/full","profiles/modern_factorial")
dds <- readRDS(file.path(folder,"dds.rds"))
pc <- readRDS(file.path(folder,"exploratory.rds"))$pca
x <- as.data.frame(mcols(dds))
stopifnot(nrow(x)==16142,sum(x$dispOutlier)==162,attr(dispersionFunction(dds),"fitType")=="parametric")
pct <- 100*pc$sdev^2/sum(pc$sdev^2)
stopifnot(isTRUE(all.equal(pct,read.delim(file.path(folder,"tables/PCA_variance.tsv"))$percent_variance,check.attributes=FALSE)),nrow(pc$rotation)==500)
out <- "work/full/manuscript/edition/figures"
theme_set(theme_bw(base_size=15,base_family=figure_family)+theme(legend.position="bottom",plot.title=element_text(face="bold")))
p <- ggplot(x,aes(baseMean)) +
 geom_point(aes(y=dispGeneEst,colour="Gene-wise estimate"),alpha=.3,size=.9) +
 geom_point(aes(y=dispersion,colour="Final estimate"),alpha=.48,size=.85) +
 geom_line(aes(y=dispFit,colour="Fitted trend"),linewidth=1.1) +
 scale_colour_manual(NULL,values=c("Gene-wise estimate"="#757D87","Final estimate"="#215BB2","Fitted trend"="#CB390D")) +
 guides(colour=guide_legend(override.aes=list(alpha=1,size=3))) +
 scale_x_log10(labels=scales::label_comma()) +
 scale_y_log10(breaks=10^(-8:0),labels=scales::label_log()) +
 labs(title="Dispersion across the expression range",x="Mean normalised count",y="Dispersion")
save_figure(p,file.path(out,"dispersion"),8,6.2)
z <- data.frame(component=1:12,pct=pct)
p <- ggplot(z,aes(component,pct)) +
 geom_line(colour="#244E71",linewidth=.85) +
 geom_point(size=3.8,colour="#007665") +
 geom_text(data=head(z,3),aes(label=sprintf("%.2f%%",pct)),nudge_x=c(.20,.65,.42),nudge_y=5.4,size=4.5) +
 scale_x_continuous(breaks=1:12,limits=c(.3,12.5)) +
 scale_y_continuous(breaks=seq(0,100,20),limits=c(0,102)) +
 labs(title="Variance explained by successive principal components",x="Principal component",y="Variance explained (%)")
save_figure(p,file.path(out,"scree"),8,5.75)



write.table(data.frame(gene=rownames(dds),x[,c("baseMean","dispGeneEst","dispFit","dispersion","dispOutlier")]),"work/full/manuscript/edition/dispersion.tsv",sep="\t",row.names=FALSE)
