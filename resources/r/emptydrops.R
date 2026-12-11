args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(DropletUtils))
m <- as(Matrix::readMM(args[[1]]), "CsparseMatrix")
set.seed(as.integer(args[[4]]))
setting <- if (length(args) >= 8) args[[8]] else "auto"
if (setting == "auto") {
    stats <- emptyDrops(m, lower=as.numeric(args[[2]]), niters=as.integer(args[[5]]),
                        BPPARAM=BiocParallel::SerialParam())
} else {
    stats <- emptyDrops(m, lower=as.numeric(args[[2]]), niters=as.integer(args[[5]]),
                        retain=as.numeric(setting), BPPARAM=BiocParallel::SerialParam())
}
metadata <- metadata(stats)
out <- data.frame(total=stats$Total, pvalue=stats$PValue, fdr=stats$FDR,
                  limited=stats$Limited, kept=!is.na(stats$FDR) & stats$FDR <= as.numeric(args[[3]]))
out$forced <- if (is.finite(metadata$retain)) stats$Total >= metadata$retain & out$kept else FALSE
write.table(out, args[[6]], sep="\t", quote=FALSE, row.names=FALSE)
writeLines(capture.output(sessionInfo()),args[[7]])
writeLines(c(paste0("retain=",metadata$retain),paste0("alpha=",metadata$alpha)),args[[9]])
