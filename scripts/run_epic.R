args <- commandArgs(TRUE)
stopifnot(length(args) == 3)
# Load the checksum-verified upstream release directly; no package installation.
tmp <- tempfile("epic-source-"); dir.create(tmp)
untar(args[3], exdir=tmp)
pkg <- list.dirs(tmp, recursive=FALSE)[1]
for (f in list.files(file.path(pkg,"R"), pattern="[.]R$", full.names=TRUE)) source(f)
for (f in list.files(file.path(pkg,"data"), pattern="[.]rda$", full.names=TRUE)) load(f)
# Read numeric columns directly to limit peak memory on the TCGA matrix.
n <- length(strsplit(readLines(args[1], n=1L), "\t", fixed=TRUE)[[1L]])
x <- as.matrix(read.delim(args[1], row.names=1, check.names=FALSE,
                          colClasses=c("character", rep("numeric", n - 1L))))
stopifnot(all(is.finite(x)),all(x>=0))
# Both defaults come from the downloaded release. Passing both avoids an
# implicit dependency on a separate EPIC installation in the R library.
res <- EPIC(bulk=x, reference=TRef, mRNA_cell=mRNA_cell_default)
write.csv(res$cellFractions,args[2])
write.csv(res$fit.gof,paste0(args[2],".fit.csv"))
writeLines(capture.output(sessionInfo()),paste0(args[2],".versions.txt"))
unlink(tmp,recursive=TRUE)
