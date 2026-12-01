# 使用R矢量图重绘英文技术路线及图形摘要；同时保存可编辑drawio。
suppressPackageStartupMessages(library(ggplot2))
if (!exists("script_dir")) {
  script_arg <- grep("^--file=",commandArgs(),value=TRUE)
  script_dir <- if(length(script_arg)) dirname(normalizePath(sub("^--file=","",script_arg[1]),winslash="/")) else getwd()
}
diagram_dir <- Sys.getenv("FIGURE_OUTPUT_DIR",file.path(script_dir,"../../figures"))
dir.create(diagram_dir,recursive=TRUE,showWarnings=FALSE)
dfont <- "Times New Roman"
xml_escape <- function(x){
  x<-gsub("&","&amp;",x,fixed=TRUE);x<-gsub("<","&lt;",x,fixed=TRUE)
  x<-gsub(">","&gt;",x,fixed=TRUE);x<-gsub('"',"&quot;",x,fixed=TRUE)
  gsub("\n","&#10;",x,fixed=TRUE)
}
draw_export <- function(nodes,edges,name,title,width=183,height=145){
  nodes$xm<-nodes$x+nodes$w/2;nodes$yt<-nodes$y+nodes$h-.32
  nodes$yb<-nodes$y+nodes$h/2-.18
  seg<-data.frame(x=numeric(),y=numeric(),xe=numeric(),ye=numeric())
  if(nrow(edges)>0)for(i in seq_len(nrow(edges))){
    a<-nodes[match(edges$from[i],nodes$id),];b<-nodes[match(edges$to[i],nodes$id),]
    if(abs(a$xm-b$xm)<.1){
      x<-a$xm;xe<-b$xm;y<-a$y;ye<-b$y+b$h
    }else if(abs(a$y-b$y)<.1){
      x<-a$x+a$w;xe<-b$x;y<-a$y+a$h/2;ye<-b$y+b$h/2
    }else{x<-a$xm;xe<-b$xm;y<-a$y;ye<-b$y+b$h}
    seg<-rbind(seg,data.frame(x=x,y=y,xe=xe,ye=ye))
  }
  p<-ggplot()+
    geom_rect(data=nodes,aes(xmin=x,xmax=x+w,ymin=y,ymax=y+h,fill=fill),colour="black",linewidth=.35)+
    scale_fill_identity()+geom_text(data=nodes,aes(x=xm,y=yt,label=heading),colour="black",fontface="bold",family=dfont,size=3.1)+
    geom_text(data=nodes,aes(x=xm,y=yb,label=body),colour="black",family=dfont,size=2.7,lineheight=1.16)+
    geom_segment(data=seg,aes(x=x,y=y,xend=xe,yend=ye),colour="black",linewidth=.4,
                 arrow=grid::arrow(length=grid::unit(1.7,"mm"),type="closed"))+
    labs(title=title)+coord_cartesian(xlim=c(0,10),ylim=c(0,9),expand=FALSE,clip="off")+
    theme_void(base_family=dfont)+theme(text=element_text(colour="black"),
      plot.title=element_text(size=13,face="bold",colour="black",hjust=.5,margin=margin(b=8)),
      plot.margin=margin(5,5,5,5,"mm"))
  grDevices::cairo_pdf(file.path(diagram_dir,paste0(name,".pdf")),width=width/25.4,height=height/25.4,family=dfont)
  print(p);dev.off()
  ragg::agg_png(file.path(diagram_dir,paste0(name,".png")),width=width,height=height,units="mm",res=300)
  print(p);dev.off()
  cells<-c('<mxCell id="0"/>','<mxCell id="1" parent="0"/>')
  cells<-c(cells,sprintf('<mxCell id="title" value="%s" style="text;html=0;align=center;verticalAlign=middle;fontSize=24;fontStyle=1;fontColor=#000000;fontFamily=Times New Roman;" vertex="1" parent="1"><mxGeometry x="0" y="0" width="1200" height="50" as="geometry"/></mxCell>',xml_escape(title)))
  for(i in seq_len(nrow(nodes))){n<-nodes[i,]
    cells<-c(cells,sprintf('<mxCell id="%s" value="%s" style="rounded=0;whiteSpace=wrap;html=0;align=center;verticalAlign=middle;fontFamily=Times New Roman;fontColor=#000000;fontSize=17;spacing=10;fillColor=%s;strokeColor=#000000;" vertex="1" parent="1"><mxGeometry x="%.2f" y="%.2f" width="%.2f" height="%.2f" as="geometry"/></mxCell>',
      n$id,xml_escape(paste(n$heading,n$body,sep="\n\n")),n$fill,n$x*120,60+(9-n$y-n$h)*100,n$w*120,n$h*100))
  }
  if(nrow(edges)>0)for(i in seq_len(nrow(edges)))cells<-c(cells,sprintf('<mxCell id="e%d" style="edgeStyle=orthogonalEdgeStyle;rounded=0;html=0;endArrow=block;endFill=1;strokeColor=#000000;" edge="1" parent="1" source="%s" target="%s"><mxGeometry relative="1" as="geometry"/></mxCell>',i,edges$from[i],edges$to[i]))
  xml<-paste0('<?xml version="1.0" encoding="UTF-8"?><mxfile host="app.diagrams.net" type="device"><diagram name="',name,'" id="',name,'"><mxGraphModel dx="1200" dy="960" grid="1" gridSize="10" page="1" pageScale="1" pageWidth="1200" pageHeight="1000"><root>',paste(cells,collapse=""),'</root></mxGraphModel></diagram></mxfile>')
  writeLines(xml,file.path(diagram_dir,paste0(name,".drawio")),useBytes=TRUE)
  message("Saved ",name," PNG/PDF/drawio")
}
nodes<-data.frame(
 id=paste0("n",1:8),x=c(.25,5.25,.25,3.58,6.91,.25,3.58,6.91),
 y=c(7.05,7.05,4.05,4.05,4.05,.65,.65,.65),
 w=c(4.5,4.5,2.84,2.84,2.84,2.84,2.84,2.84),h=c(1.7,1.7,2.05,2.05,2.05,2.25,2.25,2.25),
 heading=c("Figure 1A. Discovery cohorts","Figure 1B. Candidate definition","Figure 1C. Meta-analysis","Stability selection","Model comparison","Figure 1D. External assessment","Single-cell context","Spatial context"),
 body=c("GSE75214 / GSE87466 / GSE38713\n199 UC + 56 controls = 255 samples",
   "MitoCarta3.0 intersect (CellAge union GenAge)\n69 candidates; 64 annotated; 42 after filtering",
   "limma + random-effects REML\n2,478 meta-DEGs; 10 MSR-DEGs\nFunctional annotation:\nGO BP / KEGG / Reactome / STRING",
   "1,000 stratified bootstraps\nLASSO / random forest /\nlinear SVM-RFE\nConsensus: at least 2 methods",
   "MTHFD2 + ME2\nMTHFD2 + COX5B\nBootstrap optimism correction\nLeave-one-cohort-out",
   "Three independent cohorts\nMTHFD2 + COX5B\nAUC 0.77-1.00\nInflammation-stratified analysis",
   "GSE125527 / GSE116222\nMTHFD2 and ME2\nImmune and epithelial expression\nPatient-level cell proportions",
   "GSE189184: four sections\n2 UC / 2 healthy\nMTHFD2 and COX5B maps\nWithin-section z-score difference"),
 fill=c("#E8EFF4","#E8EFF4",rep("#F1F1F1",3),"#F4E2DF","#E8F0E5","#E8F0E5"),stringsAsFactors=FALSE)
# 图中底部两类背景分析独立呈现，避免暗示完整分类模型经过单细胞验证。
edges<-data.frame(from=c("n1","n2","n3","n4","n5"),to=c("n3","n4","n4","n5","n6"))
# 较长的外部评估连线以drawio正交线显示；R图采用直接连接。
draw_export(nodes,edges,"Figure1","Study workflow",height=160)

ga<-data.frame(id=paste0("g",1:7),x=c(.25,3.58,6.91,.25,3.58,6.91,.25),
 y=c(6.55,6.55,6.55,3.55,3.55,3.55,.5),w=c(rep(2.84,6),9.5),h=c(rep(2.1,6),1.75),
 heading=c("Human mucosal cohorts","Mitochondrial candidates","Expression pattern","Cross-cohort assessment","Cellular expression context","Spatial expression context","Inflammation-associated transcriptional pattern"),
 body=c("Three discovery cohorts\n255 samples\n199 UC / 56 controls",
  "MitoCarta3.0 + aging resources\n69 candidates; 10 MSR-DEGs\nGO BP / KEGG /\nReactome / STRING annotation",
  "MTHFD2 higher in UC\nCOX5B lower in UC\nTwo-gene expression score",
  "Three external cohorts\nAUC 0.77-1.00\nHigher AUC in inflamed tissue",
  "Two single-cell datasets\nMTHFD2 / ME2\nImmune and epithelial compartments",
  "Four Visium sections\nMTHFD2 / COX5B\nTissue-level expression maps",
  "Bulk transcriptomic associations, external discrimination, and cell/tissue expression mapping\nMTHFD2 and COX5B connect a mitochondrial gene signature with mucosal inflammatory state"),
 fill=c("#E8EFF4","#E8EFF4","#F4E2DF","#F4E2DF","#E8F0E5","#E8F0E5","#F1F1F1"),stringsAsFactors=FALSE)
ge<-data.frame(from=c("g1","g2","g1","g3"),to=c("g2","g3","g4","g6"))
draw_export(ga,ge,"Graphical_Abstract","MTHFD2-COX5B expression in ulcerative colitis",height=155)
