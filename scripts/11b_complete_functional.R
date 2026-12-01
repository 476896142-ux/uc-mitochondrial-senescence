# Complete functional annotation for the ten fixed MSR-DEGs.
# Usage: Rscript scripts/11b_complete_functional.R OUT_DIR ANNOTATION_DIR ORIGINAL_FUNCTIONAL_DIR
# Reactome mapping derives from the official v98 GMT; human official symbols are mapped to Entrez using org.Hs.eg.db 3.23.1.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop('Supply output directory, functional annotation directory, and original functional results directory.')
out_dir <- args[1]; mapping_file <- args[2]; original_dir <- args[3]
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db)})
msr <- c('CAT','ME2','SLC25A5','NBR1','PINK1','COX5B','MTHFD2','GPX4','UCP2','MAVS')
entrez <- bitr(msr,fromType='SYMBOL',toType='ENTREZID',OrgDb=org.Hs.eg.db)
stopifnot(nrow(entrez)==10L, length(unique(entrez$ENTREZID))==10L)
write.csv(entrez,file.path(out_dir,'input_gene_mapping.csv'),row.names=FALSE)
t2g <- read.csv(file.path(mapping_file,'reactome_term2gene.csv'),colClasses='character')
t2n <- read.csv(file.path(mapping_file,'reactome_term2name.csv'),colClasses='character')
write.csv(t2g,file.path(out_dir,'reactome_term2gene.csv'),row.names=FALSE)
write.csv(t2n,file.path(out_dir,'reactome_term2name.csv'),row.names=FALSE)
# No explicit universe: each database's complete annotated human-gene universe.
# minGSSize=10 and maxGSSize=500 match the original clusterProfiler defaults.
er <- enricher(gene=entrez$ENTREZID,TERM2GENE=t2g,TERM2NAME=t2n,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500)
ego <- enrichGO(gene=msr,OrgDb=org.Hs.eg.db,ont='BP',keyType='SYMBOL',pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500)
# KEGG mapping snapshots are the complete official human pathway links and names.
kg <- read.csv(file.path(mapping_file,'kegg_term2gene.csv'),colClasses='character')
kn <- read.csv(file.path(mapping_file,'kegg_term2name.csv'),colClasses='character')
write.csv(kg,file.path(out_dir,'kegg_term2gene.csv'),row.names=FALSE)
write.csv(kn,file.path(out_dir,'kegg_term2name.csv'),row.names=FALSE)
ek <- enricher(gene=entrez$ENTREZID,TERM2GENE=kg,TERM2NAME=kn,pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,minGSSize=10,maxGSSize=500)
objects <- list(Reactome=er,GO_BP=ego)
if (!is.null(ek)) objects$KEGG <- ek
summary_rows <- lapply(names(objects),function(db){
 obj <- objects[[db]]
 # @result preserves every tested term, including terms with missing q values.
 res <- if (is.null(obj)) data.frame(ID=character(),Description=character(),pvalue=numeric(),p.adjust=numeric(),qvalue=numeric(),geneID=character(),Count=integer()) else obj@result
 write.csv(res,file.path(out_dir,paste0(db,'_MSR_DEGs_full.csv')),row.names=FALSE)
 sig <- res[!is.na(res$p.adjust)&res$p.adjust<0.05,,drop=FALSE]
 write.csv(sig,file.path(out_dir,paste0(db,'_MSR_DEGs_FDR05.csv')),row.names=FALSE)
 if (db!='GO_BP' && nrow(res)) {
   res$gene_symbols <- vapply(strsplit(res$geneID,'/'),function(g)paste(entrez$SYMBOL[match(g,entrez$ENTREZID)],collapse='/'),character(1))
   write.csv(res,file.path(out_dir,paste0(db,'_MSR_DEGs_full_symbols.csv')),row.names=FALSE)
 }
 data.frame(database=db,input_genes=10,annotated_input_genes=if(nrow(res))as.integer(strsplit(res$GeneRatio[1],'/')[[1]][2])else NA,background_genes=if(is.null(obj))NA else length(obj@universe),tested_overlap_terms=nrow(res),FDR05_terms=nrow(sig),minGSSize=10,maxGSSize=500,adjustment='BH',universe='database-wide annotated genes; no explicit experimental universe')
})
write.csv(do.call(rbind,summary_rows),file.path(out_dir,'functional_test_summary.csv'),row.names=FALSE)
# Explicitly retain isolated genes when auditing the existing STRING association network.
edge_path <- file.path(original_dir,'STRING_edges.csv')
if (!file.exists(edge_path)) edge_path <- file.path(original_dir,'string_associations.csv')
edges <- read.csv(edge_path)
stopifnot(all(edges$score>=0.4),all(edges$preferredName_A%in%msr),all(edges$preferredName_B%in%msr))
write.csv(edges,file.path(out_dir,'STRING_edges_original.csv'),row.names=FALSE)
deg <- table(factor(c(edges$preferredName_A,edges$preferredName_B),levels=msr))
write.csv(data.frame(gene=msr,degree=as.integer(deg)),file.path(out_dir,'STRING_degree_all10.csv'),row.names=FALSE)
# Compare regenerated GO and KEGG with the preserved exported tables.
comparison <- lapply(intersect(c('GO_BP','KEGG'),names(objects)),function(db){
 old_path <- file.path(original_dir,paste0(db,'_MSR_DEGs.csv'))
 if (!file.exists(old_path)) old_path <- file.path(original_dir,if(db=='GO_BP')'go_biological_process_enrichment.csv' else 'kegg_enrichment.csv')
 old <- read.csv(old_path)
 new <- objects[[db]]@result
 common <- merge(old[,c('ID','pvalue','p.adjust')],new[,c('ID','pvalue','p.adjust')],by='ID',suffixes=c('_original','_rerun'))
 write.csv(common,file.path(out_dir,paste0(db,'_original_vs_rerun.csv')),row.names=FALSE)
 data.frame(database=db,original_exported_rows=nrow(old),rerun_full_rows=nrow(new),common_rows=nrow(common),original_FDR05=sum(old$p.adjust<.05),rerun_FDR05=sum(new$p.adjust<.05),max_absolute_pvalue_change=max(abs(common$pvalue_original-common$pvalue_rerun)),max_absolute_FDR_change=max(abs(common$p.adjust_original-common$p.adjust_rerun)))
})
write.csv(do.call(rbind,comparison),file.path(out_dir,'original_output_audit.csv'),row.names=FALSE)
write.csv(data.frame(package=c('clusterProfiler','DOSE','org.Hs.eg.db','GO.db'),version=vapply(c('clusterProfiler','DOSE','org.Hs.eg.db','GO.db'),function(p)as.character(packageVersion(p)),character(1))),file.path(out_dir,'R_package_versions.csv'),row.names=FALSE)
write.csv(AnnotationDbi::metadata(org.Hs.eg.db),file.path(out_dir,'org_Hs_eg_db_metadata.csv'),row.names=FALSE)
print(do.call(rbind,summary_rows));print(do.call(rbind,comparison));print(head(er@result[,c('Description','p.adjust','geneID','Count')],12))

