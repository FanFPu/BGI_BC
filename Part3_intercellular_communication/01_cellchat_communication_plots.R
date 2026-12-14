args <- commandArgs(TRUE)
root <- normalizePath(args[1])
library(CellChat)
library(ggplot2)
x <- readRDS(file.path(root,"objects","CellChat_Pooled_All_Types_High_Low.rds"))
stopifnot(is(x,"CellChat"))
output <- file.path(root,"10_Figures")
save_native <- function(stem, draw, w, h) {
  paths <- file.path(output,paste0(stem,c(".pdf",".svg",".png")))
  cairo_pdf(paths[1],w,h,bg="white"); draw(); dev.off()
  svglite::svglite(paths[2],w,h,bg="white"); draw(); dev.off()
  ragg::agg_png(paths[3],w,h,units="in",res=600,background="white"); draw(); dev.off()
}
group_n <- as.integer(table(x@idents)[rownames(x@net$count)])
for (mode in c("count","weight")) {
  save_native(paste0("Supplement_CellChat_",mode),function() {
    par(mar=c(1,1,3,1),xpd=NA)
    netVisual_circle(x@net[[mode]],vertex.weight=group_n,vertex.label.cex=.52,
      weight.scale=TRUE,label.edge=FALSE,edge.width.max=2,
      title.name=if (mode=="count") "CellChat interaction count" else "CellChat interaction strength")
  },8.4,8.4)
}
draw_bubble <- function(stem, sources, targets, ids, title) {
  keep <- intersect(ids,dimnames(x@net$prob)[[3]])
  stopifnot(length(keep)>0)
  p <- netVisual_bubble(x,sources.use=sources,targets.use=targets,
    pairLR.use=data.frame(interaction_name=keep),angle.x=45,hjust=1,vjust=1,remove.isolate=TRUE,
    title.name=title) + theme(plot.title=element_text(size=12,face="bold"),
      axis.text.x=element_text(size=8,angle=45,hjust=1,vjust=1),axis.text.y=element_text(size=9),
      plot.margin=margin(8,15,8,8))
  save_native(stem,function() print(p),8.5,5.5)
}
draw_bubble("Supplement_CellChat_Incoming",c("Macro_SPP1","Macro_C1QC"),
 c("Epi03_high","Epi03_low","Epi05_C1_high","Epi05_C1_low"),
 c("SPP1_CD44","SPP1_ITGAV_ITGB1","SPP1_ITGAV_ITGB6","TGFB1_TGFBR1_TGFBR2",
   "TGFB1_ACVR1B_TGFBR2","TGFB1_ACVR1_TGFBR1"),"Pooled CellChat · incoming interactions")
draw_bubble("Supplement_CellChat_Outgoing",
 c("Epi03_high","Epi03_low","Epi05_C1_high","Epi05_C1_low","Epi05_C2_high","Epi05_C2_low"),
 c("Macro_C1QC","APLN+ Endothelial"),
 c("LAMC1_ITGA9_ITGB1","SPP1_ITGA9_ITGB1","COL1A1_ITGA9_ITGB1","COL1A2_ITGA9_ITGB1",
   "VEGFA_VEGFR2","VEGFA_VEGFR1","VEGFA_VEGFR1R2","NAMPT_ITGA5_ITGB1"),"Pooled CellChat · outgoing interactions")
