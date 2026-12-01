# 论文修订版全部图件：重用原始结果，不改动上游分析或原CSV精度。
# 图片文本仅黑/白；显示值统一两位小数；P值采用指定显示规则。
# 运行：Rscript figures/redraw_all_figures.R（先设置PROJECT_ROOT）
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(scales); library(pROC); library(igraph); library(ggrepel)
})
root <- Sys.getenv("PROJECT_ROOT")
if (!nzchar(root) || !dir.exists(root)) stop("Set PROJECT_ROOT to the local analysis project containing 02_data and 05_results.")
script_arg <- grep("^--file=", commandArgs(), value=TRUE)
script_dir <- if(length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]), winslash="/")) else getwd()
out_dir <- Sys.getenv("FIGURE_OUTPUT_DIR", file.path(script_dir,"../../figures"))
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
font_family <- "Times New Roman"
pal_group <- c(UC="#B44040", control="#387CA3", Control="#387CA3", Healthy="#387CA3")
pal_cohort <- c(GSE75214="#327E8D", GSE87466="#9069A2", GSE38713="#C58136")
pal_external <- c(GSE193677="#327E8D", GSE179285="#9069A2", GSE16879="#C58136")
fmt2 <- scales::label_number(accuracy=0.01)
fmt_p <- function(x) ifelse(x < 0.001, "P < 0.001", sprintf("P = %.3f", x))
black_theme <- theme(
  text=element_text(family=font_family, colour="black", size=9),
  axis.text=element_text(colour="black",size=8),
  axis.title=element_text(colour="black",size=9),
  plot.title=element_text(colour="black",size=10,face="bold",hjust=0),
  plot.subtitle=element_text(colour="black",size=8),
  plot.caption=element_text(colour="black",size=8),
  legend.text=element_text(colour="black",size=8),
  legend.title=element_text(colour="black",size=8),
  strip.text=element_text(colour="black",size=9,face="bold"),
  plot.tag=element_text(colour="black",size=10,face="bold"),
  plot.tag.position="topleft", panel.grid=element_blank(),
  axis.line=element_line(colour="black",linewidth=0.35),
  axis.ticks=element_line(colour="black",linewidth=0.3),
  plot.margin=margin(5,7,5,5), legend.key=element_blank())
theme_set(theme_classic(base_family=font_family,base_size=9)+black_theme)
load_expr <- function(g) readRDS(file.path(root,"02_data/preprocessed_discovery",paste0(g,"_expr.rds")))
load_pheno <- function(g) read.csv(file.path(root,"02_data/preprocessed_discovery",paste0(g,"_pheno.csv")))
save_fig <- function(...) invisible(NULL)

# 在内存读取现有绘图程序；屏蔽原有保存动作和空间结果表写出。
load_original <- function(filename) {
  final_output_dir <- out_dir
  code <- readLines(file.path(script_dir,"source",filename),warn=FALSE,encoding="UTF-8")
  eval(parse(text=paste(code,collapse="\n")),envir=.GlobalEnv)
  assign("out_dir",final_output_dir,envir=.GlobalEnv)
}
save_final <- function(p,name,width=183,height=130,tags=TRUE) {
  # 按论文大纲重排十张主图；原变量名保留，方便对应来源分析。
  figure_names <- c(FigureS1="Figure2",Figure2="Figure3",Figure3="Figure4",
    FigureS2="Figure5",Figure4="Figure6",FigureS3="Figure7",Figure5="Figure8",
    FigureS4="Figure9",Figure6="Figure10")
  if (name %in% names(figure_names)) name <- unname(figure_names[name])
  if (tags) p <- p + plot_annotation(tag_levels="A",tag_prefix=sub("^Figure","Figure ",name))
  p <- p & theme(text=element_text(family=font_family,colour="black"),
                 plot.tag=element_text(colour="black",size=10,face="bold"),plot.tag.position="topleft")
  grDevices::cairo_pdf(file.path(out_dir,paste0(name,".pdf")),width=width/25.4,height=height/25.4,family=font_family)
  print(p);dev.off()
  ragg::agg_png(file.path(out_dir,paste0(name,".png")),width=width,height=height,units="mm",res=300)
  print(p);dev.off()
  message("Saved ",name)
}

# Figure S1：计数、表达密度、分队列PCA。
load_original("20_fig1_2.R")
s1a <- ggplot(counts_sum,aes(cohort,n,fill=group))+
  geom_col(width=.65,colour="black",linewidth=.2)+
  geom_text(aes(label=n),position=position_stack(vjust=.5),colour="white",size=3,family=font_family)+
  scale_fill_manual(values=pal_group,name=NULL)+
  labs(x=NULL,y="Samples",title="Cohort composition")+theme(legend.position="top")
s1b <- ggplot(dens,aes(value,colour=cohort,fill=cohort))+
  geom_density(alpha=.13,linewidth=.5)+scale_colour_manual(values=pal_cohort,name=NULL)+
  scale_fill_manual(values=pal_cohort,name=NULL)+scale_y_continuous(labels=fmt2)+
  labs(x="Normalized expression",y="Density",title="Expression distributions")+
  theme(legend.position="top")
s1pcs <- lapply(levels(pca_df$cohort),function(co){
  d <- pca_df[pca_df$cohort==co,]
  ggplot(d,aes(PC1,PC2,colour=group,shape=group))+geom_point(size=1.6,alpha=.8)+
    scale_colour_manual(values=pal_group,name=NULL)+scale_shape_manual(values=c(control=16,UC=17),name=NULL)+
    labs(x=d$lab1[1],y=d$lab2[1],title=co)+theme(legend.position="none")
})
save_final((s1a|s1b)/(s1pcs[[1]]|s1pcs[[2]]|s1pcs[[3]]),"FigureS1",height=145)

# Figure 2：火山图、Meta效应森林图、队列效应热图。
load_original("21_fig3_4.R")
meta <- read.csv(file.path(root,"05_results/01_meta/meta_all_genes.csv"))
meta$gene <- toupper(meta$gene)
msr <- c("CAT","ME2","SLC25A5","NBR1","PINK1","COX5B","MTHFD2","GPX4","UCP2","MAVS")
meta$category <- ifelse(meta$gene %in% msr,"MSR-DEG",ifelse(meta$meta_BH.FDR<.05 & abs(meta$meta_logFC)>.5,"Meta-DEG","Other"))
f2a <- ggplot(meta,aes(meta_logFC,-log10(pmax(meta_BH.FDR,1e-300)),colour=category))+
  geom_point(size=.7,alpha=.6)+scale_colour_manual(values=c(`MSR-DEG`="#B44040",`Meta-DEG`="#668D9B",Other="#D3D8DC"),name=NULL)+
  geom_vline(xintercept=c(-.5,.5),linetype=2,linewidth=.3)+
  geom_hline(yintercept=-log10(.05),linetype=3,linewidth=.3)+
  ggrepel::geom_text_repel(data=meta[meta$gene %in% c("MTHFD2","COX5B","ME2"),],
    aes(label=gene),colour="black",family=font_family,size=3,max.overlaps=Inf,seed=42)+
  labs(x="Meta log fold change",y=expression(-log[10](FDR)),title="Transcriptome-wide meta-analysis")+
  theme(legend.position="top")
mm <- meta[match(msr,meta$gene),]; mm$gene<-factor(mm$gene,levels=rev(msr))
mm$low <- mm$meta_logFC-1.96*mm$meta_se; mm$high<-mm$meta_logFC+1.96*mm$meta_se
f2b <- ggplot(mm,aes(meta_logFC,gene))+
  geom_vline(xintercept=0,linetype=2,linewidth=.3)+
  geom_pointrange(aes(xmin=low,xmax=high,colour=meta_logFC>0),linewidth=.5,size=.45)+
  scale_colour_manual(values=c("TRUE"="#B44040","FALSE"="#387CA3"),guide="none")+
  scale_x_continuous(labels=fmt2)+labs(x="Meta log fold change (95% CI)",y=NULL,title="Candidate effect estimates")
ht <- do.call(rbind,lapply(c("GSE75214","GSE87466","GSE38713"),function(co)
  data.frame(gene=mm$gene,cohort=co,logFC=mm[[paste0(co,"_logFC")]])))
ht$gene <- factor(ht$gene,levels=rev(msr))
f2c <- ggplot(ht,aes(cohort,gene,fill=logFC))+geom_tile(colour="white",linewidth=.35)+
  geom_text(aes(label=sprintf("%.2f",logFC)),colour="black",family=font_family,size=2.6)+
  scale_fill_gradient2(low="#8BB4CE",mid="white",high="#DF9A91",midpoint=0,name="logFC",labels=fmt2)+
  labs(x=NULL,y=NULL,title="Cohort-specific effects")+theme(axis.text.x=element_text(angle=30,hjust=1))
save_final(f2a/(f2b|f2c),"Figure2",height=170)

# Figure 3：选择稳定性、留一队列点图、固定特征模型bootstrap分布。
st <- read.csv(file.path(root,"05_results/03_stability/stability_results_with_cohort_direction.csv"))
st <- st[order(-st$consensus_freq),][1:10,];st$gene<-factor(st$gene,levels=rev(st$gene))
f3a <- ggplot(st,aes(consensus_freq,gene,fill=gene %in% c("MTHFD2","COX5B","ME2")))+
  geom_col(width=.65)+geom_vline(xintercept=.8,linetype=2,linewidth=.3)+
  geom_text(aes(label=sprintf("%.2f",consensus_freq)),hjust=-.15,colour="black",family=font_family,size=2.7)+
  scale_fill_manual(values=c("TRUE"="#587F94","FALSE"="#C7D2D8"),guide="none")+
  scale_x_continuous(limits=c(0,1.12),breaks=c(0,.25,.5,.75,1),labels=fmt2)+
  labs(x="Consensus selection frequency",y=NULL,title="Selection across 1,000 resamples")
ld <- data.frame(cohort=names(loco),AUC=as.numeric(loco))
f3b <- ggplot(ld,aes(AUC,cohort))+
  geom_segment(aes(x=.5,xend=AUC,yend=cohort),linewidth=.6,colour="#B7CBD6")+
  geom_point(size=3,colour="#387CA3")+
  geom_text(aes(label=sprintf("%.2f",AUC)),hjust=-.3,colour="black",family=font_family,size=3)+
  geom_vline(xintercept=.5,linetype=2,linewidth=.3)+
  scale_x_continuous(limits=c(.48,1.07),breaks=c(.5,.6,.7,.8,.9,1),labels=fmt2)+
  labs(x="Held-out cohort AUC",y=NULL,title="Leave-one-cohort-out assessment")
f3c <- ggplot(data.frame(AUC=app-opt),aes(AUC))+
  geom_histogram(bins=22,fill="#A7C2CF",colour="white",linewidth=.25)+
  geom_vline(xintercept=app,linetype=2,linewidth=.5)+
  scale_x_continuous(labels=fmt2)+labs(x="Apparent AUC minus bootstrap optimism",y="Resamples",title="Bootstrap optimism correction")
save_final(f3a/(f3b|f3c),"Figure3",height=155)

# Figure S2：GO、KEGG、Reactome补充及STRING真实边网络。
load_original("22_fig5_6.R")
functional_dir <- Sys.getenv("FUNCTIONAL_RESULTS_DIR",file.path(script_dir,"../aggregate_results/functional_completion"))
reactome_file <- file.path(functional_dir,"Reactome_MSR_DEGs_full.csv")
if (!file.exists(reactome_file)) stop("Missing Reactome completion table: ",reactome_file)
reactome <- read.csv(reactome_file,stringsAsFactors=FALSE)
go10 <- go[order(go$p.adjust),][seq_len(min(6,nrow(go))),]
k10 <- kegg[order(kegg$p.adjust),][seq_len(min(6,nrow(kegg))),]
go10$desc <- vapply(go10$Description,function(x)paste(strwrap(x,38),collapse="\n"),character(1))
k10$desc <- vapply(k10$Description,function(x)paste(strwrap(x,38),collapse="\n"),character(1))
s2a <- ggplot(go10,aes(ratio,reorder(desc,ratio),size=Count,fill=-log10(p.adjust)))+
  geom_point(shape=21,colour="black",stroke=.2)+scale_size_continuous(range=c(2,5),breaks=sort(unique(go10$Count)),name="Genes")+
  scale_fill_gradient(low="#C7DDE4",high="#B44040",name=expression(-log[10](FDR)),labels=fmt2)+
  scale_x_continuous(labels=fmt2)+labs(x="Gene ratio",y=NULL,title="Gene Ontology biological processes")+
  theme(axis.text.y=element_text(size=7),legend.position="bottom")
s2b <- ggplot(k10,aes(ratio,reorder(desc,ratio)))+
  geom_segment(aes(x=0,xend=ratio,yend=reorder(desc,ratio)),colour="#B7CBD6",linewidth=.9)+
  geom_point(aes(size=Count,fill=-log10(p.adjust)),shape=21,colour="black",stroke=.2)+
  scale_size_continuous(range=c(2,5),breaks=sort(unique(k10$Count)),name="Genes")+
  scale_fill_gradient(low="#C7DDE4",high="#B44040",name=expression(-log[10](FDR)),labels=fmt2)+
  scale_x_continuous(labels=fmt2)+labs(x="Gene ratio",y=NULL,title="KEGG pathways")+
  theme(axis.text.y=element_text(size=7),legend.position="bottom")
net <- graph_from_data_frame(edges[,c("preferredName_A","preferredName_B")],directed=FALSE,vertices=data.frame(name=msr))
set.seed(42);xy<-layout_in_circle(net)
nd<-data.frame(gene=V(net)$name,x=xy[,1],y=xy[,2],degree=degree(net))
ed<-merge(edges,nd,by.x="preferredName_A",by.y="gene")
ed<-merge(ed,nd,by.x="preferredName_B",by.y="gene",suffixes=c("","end"))
s2d <- ggplot()+geom_segment(data=ed,aes(x=x,y=y,xend=xend,yend=yend),colour="#94A9B5",linewidth=.7)+
  geom_point(data=nd,aes(x,y,size=degree),shape=21,fill="#D3E3EA",colour="black",stroke=.4)+
  geom_text(data=nd,aes(x=x*1.22,y=y*1.22,label=gene,hjust=ifelse(x>.1,0,ifelse(x<-.1,1,.5))),family=font_family,colour="black",size=2.5)+
  scale_size_continuous(range=c(2,5),breaks=sort(unique(nd$degree)),name="Degree")+
  coord_cartesian(xlim=c(-1.75,1.75),ylim=c(-1.45,1.45),clip="off")+
  labs(title=paste0("STRING associations (",nrow(edges)," edges)"))+
  theme_void(base_family=font_family)+theme(legend.position="bottom",plot.title=element_text(size=10,face="bold"),
      legend.text=element_text(size=7),legend.title=element_text(size=8))
r6 <- reactome[!is.na(reactome$p.adjust) & reactome$p.adjust<.05,]
r6 <- r6[order(r6$p.adjust,r6$pvalue),][seq_len(min(6,nrow(r6))),]
r6$position <- rev(seq_len(nrow(r6)))
r6$score <- -log10(pmax(r6$p.adjust,1e-300))
r6$label <- vapply(r6$Description,function(x)paste(strwrap(x,35),collapse="\n"),character(1))
s2c <- ggplot(r6,aes(x=score,y=position))+
  geom_segment(aes(x=0,xend=score,y=position-.35,yend=position-.35),linewidth=2.5,colour="#ABC7D3")+
  geom_text(aes(x=0,y=position+.18,label=label),hjust=0,vjust=.5,colour="black",family=font_family,size=2.3,lineheight=.95)+
  scale_x_continuous(labels=fmt2,expand=expansion(mult=c(.02,.20)))+
  scale_y_continuous(limits=c(.4,nrow(r6)+.6),breaks=NULL)+
  labs(x=expression(-log[10](FDR)),y=NULL,title="Reactome enrichment",subtitle="Four pathways; FDR < 0.05")+
  theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),plot.margin=margin(5,10,5,5))
s2a <- s2a + theme(legend.position="right") + scale_x_continuous(labels=fmt2,expand=expansion(mult=c(.1,.15)))
s2b <- s2b + theme(legend.position="right") + scale_x_continuous(labels=fmt2,expand=expansion(mult=c(.1,.15)))
s2a <- s2a + labs(title="Figure 5A. GO biological processes") +
  guides(size=guide_legend(keyheight=unit(3,"mm")),fill=guide_colourbar(barheight=unit(16,"mm"))) +
  theme(legend.spacing.y=unit(1,"mm"),legend.key.height=unit(3,"mm"))
s2b <- s2b + labs(title="Figure 5B. KEGG pathways") +
  guides(size=guide_legend(keyheight=unit(3,"mm")),fill=guide_colourbar(barheight=unit(16,"mm"))) +
  theme(legend.spacing.y=unit(1,"mm"),legend.key.height=unit(3,"mm"))
s2c <- s2c + labs(title="Figure 5C. Reactome enrichment") + theme(plot.margin=margin(3,3,3,3,"mm"))
s2d <- s2d + labs(title="Figure 5D. STRING associations (7 edges)") + theme(plot.margin=margin(3,3,3,3,"mm"),plot.title=element_text(size=9))
save_final(s2a/s2b/(wrap_elements(full=s2c)|wrap_elements(full=s2d))+plot_layout(heights=c(1,1,1.25)),"FigureS2",height=180,tags=FALSE)

# Figure 4：固定系数模型的外部评估；决策曲线为数据集内数学汇总。
f4a <- ggplot(roc_df,aes(fpr,tpr,colour=dataset))+
  geom_abline(slope=1,intercept=0,linetype=2,linewidth=.3)+geom_path(linewidth=.7)+
  scale_colour_manual(values=pal_external,name=NULL)+scale_x_continuous(labels=fmt2)+scale_y_continuous(labels=fmt2)+
  coord_equal()+labs(x="1 - specificity",y="Sensitivity",title="ROC curves")+theme(legend.position="bottom")
f4b <- ggplot(cal_df,aes(predicted,observed,colour=dataset))+
  geom_abline(slope=1,intercept=0,linetype=2,linewidth=.3)+geom_line(linewidth=.6)+geom_point(size=2)+
  scale_colour_manual(values=pal_external,name=NULL)+scale_x_continuous(labels=fmt2)+scale_y_continuous(labels=fmt2)+
  coord_equal(xlim=c(0,1),ylim=c(0,1))+labs(x="Mean predicted probability",y="Observed case proportion",title="Quintile calibration")+
  theme(legend.position="bottom")
f4c <- ggplot(dc_df,aes(threshold,net_benefit,colour=dataset))+
  geom_hline(yintercept=0,linetype=2,linewidth=.3)+geom_line(linewidth=.65)+
  scale_colour_manual(values=pal_external,name=NULL)+scale_x_continuous(labels=fmt2)+scale_y_continuous(labels=fmt2)+
  labs(x="Threshold probability",y="Net benefit",title="Decision-curve summaries")+theme(legend.position="bottom")
f4d <- ggplot(auc_df,aes(AUC,dataset,colour=dataset))+
  geom_pointrange(aes(xmin=low,xmax=high),linewidth=.6,size=.5)+
  geom_text(aes(label=sprintf("%.2f (%.2f-%.2f)",AUC,low,high)),x=.76,y=as.numeric(auc_df$dataset)+.25,
            colour="black",family=font_family,size=2.8)+
  scale_colour_manual(values=pal_external,guide="none")+
  scale_x_continuous(limits=c(.4,1.06),labels=fmt2)+
  labs(x="AUC (95% confidence interval)",y=NULL,title="Discrimination estimates")
save_final((f4a|f4b)/(f4c|f4d),"Figure4",height=170)

# Figure 5与S3、S4：单细胞、组织状态及证据摘要。
load_original("23_fig7_8_9.R")
um<-read.csv(file.path(root,"05_results/09_singlecell/GSE125527_rectum_umap.csv"))
um$disease<-factor(ifelse(um$disease=="diseased","UC","Healthy"),levels=c("Healthy","UC"))
ct_cols<-c(B="#638CAE",`M/DC`="#CB8757",NK="#7D9F73",T="#B96871",unknown="#C9C9C9")
f5a<-ggplot(um,aes(UMAP1,UMAP2,colour=celltype))+geom_point(size=.35,alpha=.6)+
  scale_colour_manual(values=ct_cols,name=NULL)+labs(title="Rectal immune-cell annotations")+
  theme_void(base_family=font_family)+theme(legend.position="bottom")+
  guides(colour=guide_legend(override.aes=list(size=2,alpha=1),nrow=1))
f5b<-ggplot(um,aes(UMAP1,UMAP2,colour=disease))+geom_point(size=.35,alpha=.6)+
  scale_colour_manual(values=pal_group,name=NULL)+labs(title="Cells by disease group")+
  theme_void(base_family=font_family)+theme(legend.position="bottom")+
  guides(colour=guide_legend(override.aes=list(size=2,alpha=1)))
ex<-read.csv(file.path(root,"05_results/09_singlecell/GSE125527_gene_by_celltype_disease.csv"))
ex$celltype<-sub(" \\|.*$","",ex$group);ex$disease<-ifelse(grepl("diseased",ex$group),"UC","Healthy")
ex$celltype<-factor(ex$celltype,levels=rev(c("B","M/DC","NK","T","unknown")))
f5c<-ggplot(ex,aes(mean_expr,celltype,colour=disease))+
  geom_line(aes(group=celltype),colour="#AAB7BE",linewidth=.6)+geom_point(size=2)+
  facet_wrap(~gene,nrow=1)+scale_colour_manual(values=pal_group,name=NULL)+scale_x_continuous(labels=fmt2)+
  labs(x="Mean log-normalized expression",y=NULL,title="Expression within broad cell classes")+theme(legend.position="bottom")
ct<-read.csv(file.path(root,"05_results/09_singlecell/GSE125527_composition_tests.csv"))
ct$celltype<-factor(ct$celltype,levels=rev(c("B","M/DC","NK","T","unknown")))
f5d<-ggplot(ct,aes(FDR,celltype))+
  geom_segment(aes(x=0,xend=FDR,yend=celltype),colour="#B7CBD6",linewidth=.7)+
  geom_point(size=2.6,colour="#638CAE")+
  geom_vline(xintercept=.05,linetype=2,linewidth=.3)+
  geom_text(aes(label=ifelse(FDR<.001,"<0.001",sprintf("%.3f",FDR))),hjust=-.3,colour="black",family=font_family,size=2.8)+
  scale_x_continuous(limits=c(0,1.13),breaks=c(0,.25,.5,.75,1),labels=fmt2)+
  labs(x="Benjamini-Hochberg FDR",y=NULL,title="Patient-level composition tests")

state_plot<-function(d,title,ylab){
 ggplot(d,aes(group,value,fill=group))+geom_boxplot(width=.6,linewidth=.35,outlier.size=.8)+
  facet_wrap(~gene,nrow=1,scales="free_y")+
  scale_fill_manual(values=c("#B7C8D4","#E6CCAF","#D99270","#AF4D56"),guide="none")+
  scale_y_continuous(labels=fmt2)+labs(x=NULL,y=ylab,title=title)+
  theme(axis.text.x=element_text(angle=30,hjust=1))
}
s3a<-state_plot(d7a,"GSE38713 tissue states","Median-centered expression")
s3b<-state_plot(d7b,"GSE179285 tissue inflammation","Median-centered expression")
pb<-read.csv(file.path(root,"05_results/09_singlecell/GSE116222_pseudobulk.csv"))
pb$condition<-factor(pb$condition,levels=c("healthy","non_inflamed","inflamed"),labels=c("Healthy","Non-inflamed","Inflamed"))
s3c<-ggplot(pb,aes(condition,log2CPM,fill=condition))+
  geom_boxplot(width=.55,linewidth=.35,outlier.shape=NA)+
  geom_point(position=position_jitter(width=.08,height=0,seed=42),colour="black",size=1.8)+
  facet_wrap(~gene,nrow=1,scales="free_y")+
  scale_fill_manual(values=c("#B7C8D4","#D99270","#AF4D56"),guide="none")+
  scale_y_continuous(labels=fmt2)+labs(x=NULL,y="Aggregated normalized expression (log2)",title="GSE116222 epithelial samples")+
  theme(axis.text.x=element_text(angle=30,hjust=1))
save_final(s3a|s3b,"FigureS3",height=100)
save_final((f5a|f5b)/(f5c|f5d)/s3c+plot_layout(heights=c(1,1,0.9)),"Figure5",height=195)

ev<-data.frame(stage=factor(c("Discovery","Internal assessment","External assessment","Single-cell context","Spatial context"),
  levels=rev(c("Discovery","Internal assessment","External assessment","Single-cell context","Spatial context"))),
  detail=c("255 samples; 2,478 meta-DEGs; 10 MSR-DEGs","MTHFD2 + COX5B; corrected AUC 0.96",
  "Three cohorts; AUC 0.77-1.00","MTHFD2 and ME2; two datasets","MTHFD2 and COX5B; four sections"))
s4a<-ggplot(ev,aes(x=0,y=stage))+geom_point(shape=21,size=4,fill="#BCD2DD",colour="black")+
  geom_text(aes(x=.15,label=detail),hjust=0,colour="black",family=font_family,size=3)+
  xlim(-.05,1.7)+labs(x=NULL,y=NULL,title="Evidence by analysis level")+
  theme_void(base_family=font_family)+theme(axis.text.y=element_text(face="bold",colour="black",size=9),
                                           axis.ticks.y=element_blank())
dh<-rbind(ht,data.frame(gene=mm$gene,cohort="Meta",logFC=mm$meta_logFC))
dh$cohort<-factor(dh$cohort,levels=c("GSE75214","GSE87466","GSE38713","Meta"))
s4b<-ggplot(dh,aes(cohort,gene,fill=logFC))+geom_tile(colour="white",linewidth=.3)+
  geom_text(aes(label=sprintf("%.2f",logFC)),colour="black",family=font_family,size=2.6)+
  scale_fill_gradient2(low="#8BB4CE",mid="white",high="#DF9A91",midpoint=0,name="logFC",labels=fmt2)+
  labs(x=NULL,y=NULL,title="Effect direction across cohorts")+theme(axis.text.x=element_text(angle=30,hjust=1))
save_final(s4a/s4b,"FigureS4",height=165)

# Figure 6：重用原空间坐标和H&E，不改动spot数值。
load_original("36_spatial_gse189184.R")
spatial_panel<-function(obj,gene,title){
  ggplot(obj$df,aes(x,y,colour=.data[[gene]]))+
    annotation_raster(obj$img,xmin=0,xmax=obj$w,ymin=0,ymax=obj$h)+
    geom_point(size=.22,alpha=.75)+
    (if(gene=="score") scale_colour_gradient2(low="#387CA3",mid="white",high="#A93535",midpoint=0,
      limits=lims[[gene]],oob=scales::squish,labels=fmt2,name="Within-section z-score difference") else
      scale_colour_gradientn(colours=c("#E5E5E5","#F9D6B5","#DB7E61","#A93535"),
      limits=lims[[gene]],oob=scales::squish,labels=fmt2,name=paste(gene,"log-normalized expression")))+
    coord_fixed(xlim=c(0,obj$w),ylim=c(0,obj$h),expand=FALSE)+labs(title=title)+
    theme_void(base_family=font_family)+theme(legend.position="bottom",plot.title=element_text(size=9),
      legend.title=element_text(size=7,colour="black"),legend.text=element_text(size=7,colour="black"))+
    guides(colour=guide_colourbar(direction="horizontal",title.position="top",barwidth=unit(33,"mm"),barheight=unit(2,"mm")))
}
spplots<-unlist(lapply(objs,function(o){tag<-paste(o$df$disease[1],o$df$sample[1]);
  lapply(c("MTHFD2","COX5B","score"),function(g)spatial_panel(o,g,paste(tag,g)))
}),recursive=FALSE)
save_final(wrap_plots(spplots,ncol=3,guides="collect") & theme(legend.position="bottom"),"Figure6",height=220)

# Figure 1与图形摘要在相邻脚本生成，同时输出可编辑drawio。
script_path <- file.path(script_dir,"draw_diagrams.R")
source(script_path)
