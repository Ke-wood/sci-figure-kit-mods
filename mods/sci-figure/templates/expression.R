# Numeric matrix only. Sample and feature labels stay with the caller.
args <- commandArgs(TRUE)
engine <- args[1]
x <- as.matrix(read.csv("counts.csv", header=FALSE, check.names=FALSE))
g <- factor(as.integer(strsplit(args[2], "")[[1]]), levels=0:1)
stopifnot(ncol(x)==length(g), all(table(g)>=2), !anyNA(g), all(is.finite(x)))
options(digits=16)
design <- model.matrix(~g)
rownames(x) <- paste0("f",seq_len(nrow(x)))
colnames(x) <- paste0("s",seq_len(ncol(x)))
out <- data.frame(log2FC=rep(NA_real_,nrow(x)), p=NA_real_, q=NA_real_,
                  SE=NA_real_, lower95=NA_real_, upper95=NA_real_,
                  abundance=NA_real_, statistic=NA_real_, status="low_expression")
out$status[rowSums(x!=0)==0] <- "all_zero"
versions <- function(pkgs) paste(vapply(pkgs,function(p)
    paste(p,as.character(packageVersion(p))),character(1)),collapse=" / ")
if (engine=="deseq2") {
    suppressPackageStartupMessages(library(DESeq2))
    d <- DESeqDataSetFromMatrix(x, data.frame(g,row.names=colnames(x)), ~g)
    d <- DESeq(d,quiet=TRUE, minReplicatesForReplace=Inf)
    r <- results(d,contrast=c("g","1","0"),alpha=.05)
    out$abundance <- r$baseMean
    out$log2FC <- r$log2FoldChange
    out$p <- r$pvalue
    out$q <- r$padj
    out$SE <- r$lfcSE
    out$statistic <- r$stat
    out$status <- ifelse(r$baseMean==0,"all_zero",ifelse(is.na(out$p),"not_tested","independent_filter"))
    half <- qnorm(.975)*out$SE
    out$lower95 <- out$log2FC-half
    out$upper95 <- out$log2FC+half
    factors <- sizeFactors(d)
    packages <- versions("DESeq2")
} else {
    suppressPackageStartupMessages(library(limma))
    if (engine!="limma_log") {
        suppressPackageStartupMessages(library(edgeR))
        y <- DGEList(counts=x,group=g)
        keep <- filterByExpr(y,design=design)
        if(sum(keep)<2) stop("Too few features after filterByExpr")
        y <- normLibSizes(y[keep,,keep.lib.sizes=FALSE])
        factors <- y$samples$norm.factors
        packages <- versions(c("edgeR","limma"))
    } else {
        keep <- rep(TRUE,nrow(x))
        factors <- rep(1,ncol(x))
        packages <- versions("limma")
    }
    out$status[keep] <- "not_tested"
    if(engine=="edger") {
        y <- estimateDisp(y,design)
        fit <- glmQLFit(y,design)
        r <- glmQLFTest(fit,coef=2)$table
        out[keep,c("log2FC","abundance","statistic","p")] <- r[,c("logFC","logCPM","F","PValue")]
    } else {
        stopifnot(engine %in% c("limma","limma_log"))
        v <- if(engine=="limma") voom(y,design,plot=FALSE) else x
        fit <- eBayes(lmFit(v,design))
        fc <- fit$coefficients[,2]
        se <- fit$stdev.unscaled[,2]*sqrt(fit$s2.post)
        half <- qt(.975,fit$df.total)*se
        out[keep,] <- data.frame(log2FC=fc,p=fit$p.value[,2],q=NA_real_,SE=se,
            lower95=fc-half,upper95=fc+half,abundance=fit$Amean,
            statistic=fit$t[,2],status="not_tested")
    }
    out$q[keep] <- p.adjust(out$p[keep],"BH")
}
out$status[is.finite(out$q)&is.finite(out$log2FC)] <- "tested"
write.csv(out,"features.csv",row.names=FALSE,na="")
writeLines(c(R.version.string,packages,as.character(factors)),"versions.txt")
