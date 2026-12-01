# Rebuild the released Reactome mapping from the official v98 GMT file.
# Usage: Rscript scripts/11b_prepare_reactome_mapping.R GMT_FILE OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop('Supply the official GMT file and an output directory.')
suppressPackageStartupMessages({library(org.Hs.eg.db);library(AnnotationDbi)})
out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
lines <- strsplit(readLines(args[1]),'\t')
gmt <- do.call(rbind,lapply(lines,function(x)data.frame(pathway_id=x[2],pathway_name=x[1],SYMBOL=x[-c(1,2)],stringsAsFactors=FALSE)))
symbols <- unique(gmt$SYMBOL)
valid <- intersect(symbols,keys(org.Hs.eg.db,keytype='SYMBOL'))
mapping <- select(org.Hs.eg.db,keys=valid,keytype='SYMBOL',columns='ENTREZID')
merged <- merge(gmt,mapping,by='SYMBOL')
merged <- merged[!is.na(merged$ENTREZID),]
write.csv(unique(merged[,c('pathway_id','ENTREZID')]),file.path(out,'reactome_term2gene.csv'),row.names=FALSE)
write.csv(unique(merged[,c('pathway_id','pathway_name')]),file.path(out,'reactome_term2name.csv'),row.names=FALSE)
write.csv(data.frame(symbol=setdiff(symbols,valid)),file.path(out,'reactome_gmt_unmapped_symbols.csv'),row.names=FALSE)
cat('GMT symbols:',length(symbols),'mapped human symbols:',length(valid),'unique human Entrez:',length(unique(merged$ENTREZID)),'\n')
