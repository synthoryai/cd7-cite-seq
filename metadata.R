# Extract only the columns needed to join the published matrices.
for (visit in c("baseline","followup")){
  x <- readRDS(paste0("work/GSE314416_cell_metadata_",visit,".rds"))
  stopifnot(!anyDuplicated(rownames(x)),all(c("orig.ident","sample") %in% names(x)))
  if (visit=="baseline") {
    stopifnot(length(unique(x$orig.ident))==28)
    writeLines(as.character(unique(x$orig.ident)),"work/baseline-libraries.txt")
  } else {
    y <- data.frame(barcode=rownames(x),library=x$orig.ident,sample=x$sample,visit=x$timepoint)
    stopifnot(sum(y$visit=="baseline")==85045)
    write.table(y,"work/GSE314416-followup-barcodes.tsv",quote=FALSE,row.names=FALSE,sep="\t")
  }
}
