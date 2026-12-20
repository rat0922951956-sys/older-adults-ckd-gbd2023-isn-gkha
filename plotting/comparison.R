t8=function(){
 trend=subset(tb('TableS7'),year==2050&sex=='Both')
 dm=tb('Compare')
 if(P==2){
  trend$measure_std=ifelse(trend$measure_lbl=='Incidence','Incidence','Deaths')
  dm$measure_std=ifelse(dm$measure=='Incidence','Incidence','Deaths')
  trend$cause_short=dm$cause_short=target
 }
 locs=c('Global','China','India','United States of America')
 loclabs=c('Global','China','India','United States')
 labels=c(c('Prevalent CKD cases','New kidney cancer cases','Attributable disability-adjusted life years')[P],
 c('Deaths from CKD','Kidney cancer deaths','Deaths attributable to kidney dysfunction')[P],
 c('Global CKD deaths by cause','Differences between GLOBOCAN 2024 and GBD 2023 at baseline','Cardiovascular and direct CKD deaths by location')[P])
 spec('S3',c(139,139,c(155,163,187)[P]),c(1,1,2,2,1,2,3,1,2),labels,function(i,w,h){
 if(i<3||P!=2){
  m=if(i==1)focal else 'Deaths'
  if(i<3){loc=locs;subtypes=rep(target,4);names=loclabs}
  else if(P==1){loc=rep('Global',5);subtypes=causes;names=cp}
  else{loc=rep(locs,each=2);subtypes=rep(c('Attributable CVD','Direct CKD'),4);names=paste0(rep(loclabs,each=2),', ',rep(c('CVD','CKD'),4))}
  f=trend[trend$measure_std==m,];g=dm[dm$measure_std==m,]
  f=f[match(paste(loc,subtypes),paste(f$location_std,f$cause_short)),]
  g=g[match(paste(loc,subtypes),paste(g$location,g$cause_short)),]
  stopifnot(all(is.finite(f$pred)),all(is.finite(g$projected_cases)),all(g$projected_cases>0),all(f$upper_95>=f$pred),all(f$lower_95<=f$pred))
  dif=function(v)100*(v/g$projected_cases-1)
  d=dif(f$pred);lo=dif(f$lower_95);hi=dif(f$upper_95)
  ticks=pretty(range(c(0,lo,hi)),4)
  if(length(ticks)>7)ticks=pretty(range(c(0,lo,hi)),3)
  tx(1,23,if(i==3&&P==1)'Cause' else if(i==3)'Location and cause' else 'Location',6.1,ink,TRUE)
  rt(159,23,'Fixed rates',6.15,rust,TRUE);rt(308,23,paste0(mod,' and nominal 95% PI'),6.15,blue,TRUE)
  mid(394,23,'Difference from fixed rates (%)',6.15,ink,TRUE)
  ln(0,31,w,31)
  fx=axisX(330,34,130,h-73,range(ticks),ticks)
  ln(fx(0),34,fx(0),h-39,dimc,.56,2)
  for(k in seq_along(names)){
   y=seq(41,h-46,length.out=length(names))[k]
   tx(1,y,names[k],6.1,ink,i<3&&k==1)
   rt(159,y,mark(g$projected_cases[k]),6.15,rust,TRUE)
   rt(307,y,paste0(mark(f$pred[k]),'  (',mark(f$lower_95[k]),' to ',mark(f$upper_95[k]),')'),6.15,ink)
   ln(fx(lo[k]),y,fx(hi[k]),y,blue,.95);dt(fx(d[k]),y,2.35,blue)
   rt(w-1,y,sprintf('%+.1f%%',d[k]),6.15,blue,TRUE)
  }
  tx(1,h-8,if(i==1)paste0('Counts in 2050, ages 65 years and older. The fixed-rate scenario applies ',if(P==2)'GLOBOCAN 2024' else 'GBD 2023',' rates to the projected population.') else if(i==2)paste0('The difference is the ',mod,' projection minus the fixed-rate projection, divided by the fixed-rate projection.') else 'Each cause was modelled separately. The sum of the cause-specific projections can differ from the projected total.',6.2,dimc)
 }else{
  q=tb('TableS9');q=q[match(c('Global',whos),q$location),];stopifnot(all(is.finite(q$inc_diff_pct+q$mor_diff_pct)))
  key(5,22,blue,'New cases');key(79,22,rust,'Deaths',3);rt(w-2,22,'Difference relative to GBD 2023 (%)',6.2,ink,TRUE)
  ticks=pretty(range(c(0,q$inc_diff_pct,q$mor_diff_pct)),6)
  fx=axisX(101,34,267,h-72,range(ticks),ticks)
  ln(fx(0),34,fx(0),h-38,dimc,.56,2)
  rt(435,35,'New cases',6.15,blue,TRUE);rt(501,35,'Deaths',6.15,rust,TRUE)
  for(k in 1:7){
   y=seq(46,h-44,length.out=7)[k]
   tx(1,y,c('Global',wlab)[k],6.25,ink,k==1)
   a=q$inc_diff_pct[k];b=q$mor_diff_pct[k]
   ln(fx(a),y,fx(b),y,'#94A9B4',1.1);dt(fx(a),y,2.35,blue);rh(fx(b),y,2.65,rust)
   rt(435,y,sprintf('%+.2f%%',a),6.1,blue,k==1);rt(501,y,sprintf('%+.2f%%',b),6.1,rust,k==1)
  }
  tx(1,h-7,'These cross-source differences concern different baseline years and do not estimate annual change.',6.2,dimc)
 }
 },c('CKD projections by location and aetiology','Kidney cancer projections and baseline differences','Cardiorenal projections by location and cause')[P],
 paste0('a,b, Both sexes aged 65 years and older in 2050. The ',mod,' model extrapolates GBD 1990-2023 counts. The fixed-rate scenario uses ',if(P==2)'GLOBOCAN 2024' else 'GBD 2023',' rates and UN World Population Prospects 2024. Points show the relative difference between the two projections. Lines rescale the nominal 95% prediction interval (PI) for the trend projection, treating the demographic scenario as fixed. They do not quantify uncertainty in both scenarios. c, ',
 c('Separate ARIMA models for five CKD causes. The primary prevalence trajectory in a is sensitive to the model order, as shown in Fig. 6e.',
 'Differences in baseline counts relative to GBD 2023. Variation between sources also reflects their different reference years and coverage.',
 'Independent forecasts of deaths from chronic kidney disease (CKD) and cardiovascular disease (CVD) attributed to kidney dysfunction.')[P]),'全球及中国、印度、美国的情景对照')
}
