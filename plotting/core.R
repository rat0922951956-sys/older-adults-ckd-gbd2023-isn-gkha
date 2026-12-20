# All drawing and export are in R. Layout coordinates are print points, top to bottom.
library(grid)
options(warn=1,scipen=12,stringsAsFactors=FALSE)
for(dir in c('fig','qa','panels','books','art'))dir.create(dir,showWarnings=FALSE)
source('organs.R',encoding='UTF-8')
ink='#142E42'; dimc='#41596A'; faint='#D8E2E6'; wash='#EFF5F6'; sky='#DCEFF5'; blue='#27669D'; teal='#007C76'; gold='#CD8B28'; rust='#C74E31'; plum='#755392'; white='#FFFFFF'
causes=c('Hypertensive nephropathy','T2DM nephropathy','Glomerulonephritis','T1DM nephropathy','Other/unspecified CKD')
cc=c(rust,blue,teal,gold,'#9A9BB8')
cp=c('Hypertension','Type 2 diabetes','Glomerulonephritis','Type 1 diabetes','Other / unspecified')
whos=c('WHO Africa','WHO Americas','WHO Eastern Mediterranean','WHO Europe','WHO South-East Asia','WHO Western Pacific')
wlab=c('Africa','Americas','Eastern Mediterranean','Europe','South-East Asia','Western Pacific')
readt=function(key)read.csv(file.path('data',paste0(key,'.csv')),check.names=FALSE,na.strings=c('NA',''),fileEncoding='UTF-8-BOM')
tb=function(key)readt(paste0(P,key))
setup=function(i){
 P<<-as.integer(i); baseyr<<-c(2023,2024,2023)[P]; theme<<-c(teal,blue,plum)[P]
 target<<-c('All CKD','Cancer','All causes')[P]
 focal<<-c('Prevalence','Incidence','DALYs')[P]
 mod<<-c('ARIMA','GAM','ARIMA')[P]
 histdata<<-subset(readt('history'),paper==P); ages<<-subset(readt('ages'),paper==P)
 country<<-tb('Country');ap<<-tb('APC');if(P==2)ap<<-ap[ap$period=='2000-2023',]
 decomp<<-tb('DasGupta')
}
mark=function(x,dig=0)formatC(x,format='f',big.mark=',',digits=dig)
pct=function(x,dig=1)paste0(mark(x,dig),'%')
roundup=function(x,m=4){k=max(x,na.rm=TRUE)/m;u=10^floor(log10(k));min(c(1,1.25,1.5,2,2.5,3,4,5,6,7,8,9,10)[c(1,1.25,1.5,2,2.5,3,4,5,6,7,8,9,10)>=k/u])*u*m}
u=function(x)unit(x/72,'inches')
tx=function(x,y,s,sz=6.4,col=ink,b=FALSE,j='left',angle=0,v='centre',ital=FALSE){
 if(names(dev.cur())=='cairo_pdf'){
  for(ii in seq_len(max(length(x),length(y),length(s)))){
   pick=function(a)a[(ii-1)%%length(a)+1]
   grid.group(textGrob(as.character(pick(s)),unit(pick(x),'native'),unit(pick(y),'native'),just=c(j,v),rot=angle,gp=gpar(col=pick(col),fontsize=sz,fontfamily='Arial',fontface=if(ital)'italic' else if(b)'bold' else 'plain',lineheight=1.1)))
  }
  return(invisible(NULL))
 }
 grid.text(as.character(s),unit(x,'native'),unit(y,'native'),just=c(j,v),rot=angle,gp=gpar(col=col,fontsize=sz,fontfamily='Arial',fontface=if(ital)'italic' else if(b)'bold' else 'plain',lineheight=1.1))
}
mid=function(x,y,s,sz=6.4,col=ink,b=FALSE)tx(x,y,s,sz,col,b,'centre')
rt=function(x,y,s,sz=6.4,col=ink,b=FALSE)tx(x,y,s,sz,col,b,'right')
ln=function(x,y,X,Y,c=faint,l=.48,d=1){grid.segments(x,y,X,Y,default.units='native',gp=gpar(col=c,lwd=l*4/3,lty=d,lineend='round'))}
linep=function(x,y,c=blue,l=1.2,d=1)grid.lines(x,y,default.units='native',gp=gpar(col=c,lwd=l*4/3,lty=d,linejoin='round',lineend='round'))
boxx=function(x,y,w,h,c=wash,k=NA,l=.5)grid.rect(x=unit(x,'native'),y=unit(y,'native'),width=u(w),height=u(h),just=c('left','top'),gp=gpar(col=k,fill=c,lwd=l*4/3))
dt=function(x,y,r=2.3,c=blue,k=NA,l=.45)grid.circle(x=unit(x,'native'),y=unit(y,'native'),r=u(r),gp=gpar(fill=c,col=k,lwd=l*4/3))
poly=function(x,y,c,k=NA,l=.45)grid.polygon(x,y,default.units='native',gp=gpar(col=k,fill=c,lwd=l*4/3,linejoin='round'))
rh=function(x,y,r,c)poly(x+c(-r,0,r,0),y+c(0,-r,0,r),c)
arr=function(x,y,X,Y,c=teal,d=1)grid.segments(x,y,X,Y,default.units='native',arrow=arrow(angle=24,length=u(4.5),type='closed'),gp=gpar(col=c,fill=c,lwd=1.05,lty=d))
key=function(x,y,c,s,type=1,sz=6.1){if(type==1)dt(x,y,2.5,c) else if(type==2)boxx(x-2.6,y-2.6,5.2,5.2,c) else if(type==3)rh(x,y,3,c) else ln(x-4,y,x+4,y,c,1.6,if(type==4)1 else 2);tx(x+6,y,s,sz)}
axisX=function(x,y,w,h,lim,ticks,labels=ticks,label=NULL){
 f=function(a)x+w*(a-lim[1])/diff(lim)
 ln(f(ticks),y,f(ticks),y+h,faint,.4);ln(x,y+h,x+w,y+h,dimc,.55)
 mid(f(ticks),y+h+7,labels,5.9)
 if(!is.null(label))mid(x+w/2,y+h+18,label,6.15)
 f
}
plotbox=function(x,y,w,h,xlim,ylim,xt,yt,xls=xt,yls=yt){
 fx=function(t)x+w*(t-xlim[1])/diff(xlim);fy=function(t)y+h-h*(t-ylim[1])/diff(ylim)
 ln(x,fy(yt),x+w,fy(yt),faint,.42);rt(x-4,fy(yt),yls,5.85);ln(x,y+h,x+w,y+h,dimc,.5)
 ln(fx(xt),y+h,fx(xt),y+h+2,dimc,.45);mid(fx(xt),y+h+8,xls,5.85)
 list(x=fx,y=fy)
}
vport=function(x,y,w,h)pushViewport(viewport(x=u(x),y=unit(1,'npc')-u(y),width=u(w),height=u(h),just=c('left','top'),xscale=c(0,w),yscale=c(h,0)))
W=183/25.4*72
spec=function(id,heights,cells,headings,draw,title,legend,cn){
 # cells are row, column and column span in a two-column layout.
 gap=14;cw=(W-14-gap)/2;H=sum(heights)+gap*(length(heights)-1)+12
 cells=matrix(cells,ncol=3,byrow=TRUE)
 panels=lapply(seq_len(nrow(cells)),function(i){
  r=cells[i,1];c0=cells[i,2];s=cells[i,3]
  list(x=7+(c0-1)*(cw+gap),y=6+sum(heights[seq_len(r-1)])+gap*(r-1),w=s*cw+(s-1)*gap,h=heights[r],r=r,col=c0,span=s)
 })
 list(id=paste0('P',P,'_',id),H=H,panels=panels,headings=headings,draw=draw,title=title,legend=legend,cn=cn)
}
panel=function(z,i,split=FALSE){
 a=z$panels[[i]];vport(if(split)5 else a$x,if(split)5 else a$y,a$w,a$h)
 x=deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);X=deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
 tx(0,5,letters[i],8.5,ink,TRUE);tx(12,5,z$headings[i],7,ink,TRUE)
 z$draw(i,a$w,a$h)
 popViewport()
 list(id=letters[i],bbox_pt=72*c(x$x,x$y,X$x,X$y),grid_id='grid1',row_start=a$r-1,row_stop=a$r,col_start=a$col-1,col_stop=a$col-1+a$span,panel_label=letters[i],panel_label_anchor_pt=c(x$x*72,X$y*72-5))
}
paint=function(z){lapply(seq_along(z$panels),function(i)panel(z,i))}
svgopen=function(path,w,h)svglite::svglite(path,width=w/72,height=h/72,bg='white',system_fonts=list(sans='Arial'),fix_text_size=FALSE)
normalise=function(p){
 x=readLines(p,encoding='UTF-8',warn=FALSE)
 x=sub("style='font-size: ([0-9.]+)px;","font-size='\\1' style='",x)
 writeLines(x,p,useBytes=TRUE)
}
proof_res=as.numeric(getOption('figure_proof',142))
render=function(z,draft=FALSE){
 n=z$id;H=z$H;cat(n,'\n');flush.console()
 png(paste0('qa/',n,'.png'),width=W/72,height=H/72,units='in',res=proof_res,type='cairo',bg='white');grid.newpage();a=paint(z);dev.off()
 if(draft)return(invisible(NULL))
 file=paste0('fig/',n)
 svgopen(paste0(file,'.svg'),W,H);grid.newpage();a=paint(z);dev.off();normalise(paste0(file,'.svg'))
 jsonlite::write_json(list(schema_version=1,backend='R-grid',figure=list(width_pt=W,height_pt=H),panels=a),paste0('qa/',n,'.layout.json'),auto_unbox=TRUE,digits=NA,pretty=TRUE)
 cairo_pdf(paste0(file,'.pdf'),width=W/72,height=H/72,family='Arial',bg='white');grid.newpage();paint(z);dev.off()
 png(paste0(file,'.png'),width=W/72,height=H/72,units='in',res=600,type='cairo',bg='white');grid.newpage();paint(z);dev.off()
 tiff(paste0(file,'.tiff'),width=W/72,height=H/72,units='in',res=600,type='cairo',bg='white',compression='lzw');grid.newpage();paint(z);dev.off()
 for(i in seq_along(a)){
  b=z$panels[[i]];svgopen(paste0('panels/',n,'_',letters[i],'.svg'),b$w+10,b$h+10);grid.newpage();panel(z,i,TRUE);dev.off();normalise(paste0('panels/',n,'_',letters[i],'.svg'))
 }
 jsonlite::write_json(z[c('id','title','cn','legend','headings')],paste0('qa/',n,'.text.json'),auto_unbox=TRUE,pretty=TRUE)
 invisible(NULL)
}
