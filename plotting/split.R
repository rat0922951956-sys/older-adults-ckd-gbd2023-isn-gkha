# Optional single-panel PDFs and transparent-background-independent 600 dpi PNGs
for(s in c('core','workflow','baseline','regional','geography','ecology','trends','forecast','models','comparison'))source(paste0(s,'.R'),encoding='UTF-8')
for(jj in 1L){
 setup(jj)
 for(z in list(t0(),t1(),t2(),t3(),t4(),t5(),t6(),t7(),t8())){
  if("--s3"%in%commandArgs(TRUE)&&!grepl("S3",z$id))next
  for(i in seq_along(z$panels)){
   b=z$panels[[i]];stem=paste0('panels/',z$id,'_',letters[i]);w=(b$w+10)/72;h=(b$h+10)/72
   cairo_pdf(paste0(stem,'.pdf'),width=w,height=h,family='Arial',bg='white')
   grid.newpage();panel(z,i,TRUE);dev.off()
   png(paste0(stem,'.png'),width=w,height=h,units='in',res=600,type='cairo',bg='white')
   grid.newpage();panel(z,i,TRUE);dev.off()
  }
  cat(z$id,'\n')
 }
}
