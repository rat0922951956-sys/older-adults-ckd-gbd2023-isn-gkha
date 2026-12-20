# Use Rscript --vanilla build.R from the directory that contains this file.
for(s in c('core','workflow','baseline','regional','geography','ecology','trends','forecast','models','comparison'))source(paste0(s,'.R'),encoding='UTF-8')
full=!'--books-only'%in%commandArgs(TRUE)
projects=c('Chronic kidney disease in older adults','Kidney cancer in older adults','Deaths and disability attributable to kidney dysfunction')
types=c('Study design',paste('Figure',1:6),'Mechanisms')
measure=function(s,sz,b=FALSE)72*convertWidth(grobWidth(textGrob(s,gp=gpar(fontfamily='Arial',fontsize=sz,fontface=if(b)'bold' else 'plain'))),'inches',valueOnly=TRUE)
fitlines=function(s,sz,w){
 a='';out=c()
 for(word in strsplit(s,' ',fixed=TRUE)[[1]]){
  b=trimws(paste(a,word))
  if(measure(b,sz)>w){out=c(out,a);a=word}else a=b
 }
 c(out,a)
}
page=function(z,k){
 grid.newpage();vport(0,0,595,842)
 x0=(595-W)/2
 tx(x0,31,projects[P],9,theme,TRUE)
 rt(595-x0,31,paste0('AGES 65+     /     ',c('GBD 2023   +   ISN-GKHA','GLOBOCAN 2024   +   GBD 2023','GBD 2023   +   WHO')[P]),7.6,dimc,TRUE)
 ln(x0,43,595-x0,43,faint,.65)
 title=paste0(c('S1',1:6,'S2','S3')[k],'   ',z$title)
 sz=min(15.7,15.7*(W-4)/measure(title,15.7,TRUE))
 tx(x0,65,title,sz,ink,TRUE)
 vport(x0,87,W,z$H);paint(z);popViewport()
 y=87+z$H+16
 ln(x0,y,595-x0,y,faint,.6)
 tx(x0,y+18,'Figure legend',9,theme,TRUE)
 lines=fitlines(z$legend,8.4,W-7)
 for(j in seq_along(lines))tx(x0,y+23+10.8*j,lines[j],8.4)
 stopifnot(y+23+10.8*length(lines)<790)
 ln(x0,801,595-x0,801,faint,.6)
 tx(x0,817,c('Supplementary figure S1',paste('Figure',1:6),'Supplementary figure S2','Supplementary figure S3')[k],8.1,theme,TRUE)
 rt(595-x0,817,paste0('0',k,'   /   09'),8.1,dimc)
 popViewport()
}
for(jj in 1L){
 setup(jj)
 figs=list(t0(),t1(),t2(),t3(),t4(),t5(),t6(),t7(),t8())
 if(full)for(z in figs)render(z)
 cairo_pdf(paste0('books/P',P,'.pdf'),width=595/72,height=842/72,family='Arial',bg='white',onefile=TRUE)
 for(k in seq_along(figs))page(figs[[k]],k)
 dev.off()
 for(k in c(1,5,7,8,9)){
  png(paste0('qa/P',P,'_page',k,'.png'),width=595/72,height=842/72,units='in',res=as.numeric(getOption('book_proof',82)),type='cairo',bg='white')
  page(figs[[k]],k);dev.off()
 }
 cat('Book',P,'complete\n')
}
aa=list(Older_adults=organ_seniors,Kidney=organ_kidney,Renal_tumour=tumour,Heart=organ_heart,Glomerulus=glomerulus,Artery=artery,Adipose_tissue=adipose,Cell_signalling=signals,Case_detection=microscope)
if(full)for(k in names(aa)){
 for(v in 1:2){
  dest=paste0('art/',k)
  if(v==1)svglite::svglite(paste0(dest,'.svg'),width=2,height=2,bg='transparent') else png(paste0(dest,'.png'),width=2,height=2,units='in',res=600,type='cairo',bg='transparent')
  grid.newpage();vport(0,0,144,144);aa[[k]](2,2,140,140);popViewport();dev.off()
 }
}
writeLines(capture.output(sessionInfo()),'qa/R_session.txt')
