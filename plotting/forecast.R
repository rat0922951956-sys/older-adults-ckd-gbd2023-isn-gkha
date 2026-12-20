t6=function(){
 trend=tb('TableS7');demo=tb('TableS8');val=tb('TableS2');cv=tb('TableS5')
 m=c(focal,'Deaths')
 if(P==2){
  trend$measure_std=ifelse(trend$measure_lbl=='Mortality','Deaths',trend$measure_lbl)
  demo$measure_std=ifelse(demo$measure=='Mortality','Deaths',demo$measure)
 }else{
  trend=trend[trend$cause_short==target,];demo=demo[demo$cause_short==target,]
 }
 trend=trend[trend$sex=='Both',]
 colpred=blue;colWPP=rust
 name=c('Prevalent CKD cases','New kidney cancer cases','Attributable DALYs')[P]
 unit0=if(P==2)1e3 else 1e6
 unitname=if(P==2)'thousands' else 'millions'
 jlab=if(P==1)'Prevalence' else if(P==2)'Incidence' else 'DALYs'
 sub=c('CKD deaths','Kidney cancer deaths','Attributable deaths')[P]
 expdata=lapply(1:2,function(k){
  f=trend[trend$location_std=='Global'&trend$measure_std==m[k],]
  g=demo[demo$location=='Global'&demo$sex=='Both'&demo$measure_std==m[k],]
  a=histdata[histdata$cause==target&histdata$measure==m[k],]
  stopifnot(nrow(a)==34,nrow(f)==27,nrow(g)==27,all(f$lower_95<=f$pred),all(f$pred<=f$upper_95))
  list(a=a[order(a$year),],f=f[order(f$year),],g=g[order(g$year),])
 })
 spec('Fig6',c(196,151,115),c(1,1,1,1,2,1,2,1,1,2,2,1,3,1,2),c(name,sub,'Five-model comparison, 2019-2023 hold-out','Regional change in projected deaths, 2023-2050','Sensitivity of global projections to modelling choices'),function(i,w,h){
 if(i<=2){
  z=expdata[[i]];a=z$a;f=z$f;g=z$g
  key(5,20,ink,'GBD history',4);key(70,20,colpred,paste0(mod,' and 95% PI'),4);key(159,20,colWPP,'Demographic',5)
  y=c(a$count,f$upper_95,g$projected_cases)/unit0
  ma=roundup(y,4);ticks=seq(0,ma,length.out=5)
  tx(1,34,paste0('Global count (',unitname,')'),6.2,dimc)
  sc=plotbox(26,45,207,98,c(1990,2050),c(0,ma),c(1990,2000,2010,2023,2035,2050),ticks)
  xx=sc$x;yy=sc$y
  poly(xx(c(f$year,rev(f$year))),yy(c(f$lower_95,rev(f$upper_95))/unit0),'#CEE4F4')
  ln(xx(2023),45,xx(2023),143,'#778493',.7,3)
  linep(xx(a$year),yy(a$count/unit0),ink,1.25)
  linep(xx(f$year),yy(f$pred/unit0),colpred,1.3)
  linep(xx(g$year),yy(g$projected_cases/unit0),colWPP,1.27,2)
  dt(xx(2023),yy(tail(a$count,1)/unit0),1.9,ink)
  dt(xx(2050),yy(tail(f$pred,1)/unit0),2.25,colpred)
  rh(xx(2050),yy(tail(g$projected_cases,1)/unit0),2.75,colWPP)
  ln(2,162,241,162)
  tx(2,171,paste('2050',mod),6.2,colpred,TRUE);rt(239,171,paste0(mark(tail(f$pred,1)),'  (',mark(tail(f$lower_95,1)),' to ',mark(tail(f$upper_95,1)),')'),6.05,ink,TRUE)
  tx(2,185,'2050 demographic',6.2,colWPP,TRUE);rt(239,185,mark(tail(g$projected_cases,1)),6.15,ink,TRUE)
 }else if(i==3){
  tx(1,20,'Model',6.05,dimc,TRUE);mid(116,20,'Composite score',6.05,dimc,TRUE);rt(241,20,'Mean MAPE',6.05,dimc,TRUE)
  stopifnot(val$model[1]==mod)
  for(j in 1:5){
   y=38+16*(j-1)
   if(j==1)boxx(0,y-7,243,14,sky)
   tx(2,y,if(val$model[j]=='Poisson')'Quasi-Poisson' else val$model[j],6.2,ink,j==1)
   ln(62,y,148,y,faint,.6);ln(62,y,62+86*val$composite_score[j]/.75,y,if(j==1)blue else '#89A8B6',3.3)
   rt(178,y,mark(val$composite_score[j],3),6.1,ink,j==1)
   rt(240,y,pct(val$mean_MAPE[j],2),6.2,ink,j==1)
  }
  tx(1,122,paste0('Rolling-origin MAPE for ',mod,', ',pct(min(cv$MAPE),2),' to ',pct(max(cv$MAPE),2),'.'),6.15)
  tx(1,137,'The lowest composite score determined model selection.',6.05,dimc)
 }else if(i==4){
  d=trend[trend$measure_std=='Deaths'&trend$year==2050,];d=d[match(whos,d$location_std),]
  b=ap[ap$measure_std=='Deaths'&ap$sex=='Both',];if(P!=2)b=b[b$cause_short==target,]
  b=b[match(whos,b$location_std),];stopifnot(all(b$total_cases_2023>0))
  rel=function(n)100*(n/b$total_cases_2023-1)
  r=rel(d$pred);lo=rel(d$lower_95);hi=rel(d$upper_95);stopifnot(all(is.finite(c(r,lo,hi))))
  ticks=pretty(range(c(0,lo,hi)),n=4);fx=axisX(72,29,128,91,range(ticks),ticks,label='Change relative to 2023 (%)')
  tx(1,19,paste0('WHO region, ',mod,' extrapolation with nominal 95% PI'),6.05,dimc)
  ln(fx(0),29,fx(0),120,dimc,.55,2)
  for(k in 1:6){
   y=36+15*(k-1);tx(1,y,wlab[k],6.05)
   ln(fx(lo[k]),y,fx(hi[k]),y,blue,1);dt(fx(r[k]),y,2.2,blue)
   rt(242,y,sprintf('%+.1f%%',r[k]),6.05,ink,TRUE)
  }
 }else{
  if(P==2){
   z=tb('TableS9');z=z[z$location=='Global',]
   tx(1,22,'Outcome',6.15,ink,TRUE);rt(144,22,'GBD 2023',6.15,ink,TRUE);rt(228,22,'GLOBOCAN 2024',6.15,ink,TRUE)
   rt(311,22,'GAM, full series',6.15,ink,TRUE);rt(432,22,'GAM, excluding 2019-2021',6.15,ink,TRUE);rt(501,22,'Difference',6.15,ink,TRUE)
   for(k in 1:2){
    y=40+(k-1)*20;boxx(0,y-9,504,18,if(k==1)wash else '#F9F2E9')
    f=tail(expdata[[k]]$f,1)
    tx(2,y,c('New cases','Deaths')[k],6.3,ink,TRUE)
    rt(144,y,mark(tail(expdata[[k]]$a$count,1)))
    rt(228,y,mark(c(z$globo2024_cases_inc,z$globo2024_cases_mor)[k]))
    rt(311,y,mark(f$pred));rt(432,y,mark(f$pred_nocovid));rt(501,y,sprintf('%+.2f%%',f$covid_diff_pct),6.35,blue,TRUE)
   }
   tx(1,87,'The demographic scenario holds GLOBOCAN 2024 rates fixed. GAM extrapolates GBD estimates through 2023.',6.25)
   tx(1,101,'The difference compares two 2050 GAM fits and cannot isolate a pandemic effect.',6.25,dimc)
  }else{
   b=tb('TableS10')
   for(k in 1:5)rt(c(172,247,319,401,501)[k],21,c('Primary ARIMA','ARIMA refit','ARIMA, d = 1','GAM','Omit 2019-2021')[k],6.15,ink,TRUE)
   tx(1,21,'Outcome in 2050',6.15,ink,TRUE)
   for(j in seq_len(nrow(b))){
    y=38+(j-1)*16
    row=b[j,];s=tb('TableS7')
    s=s[s$year==2050&s$location_std=='Global'&s$sex=='Both'&s$measure_std==if(P==1)row$series else 'Deaths',]
    s=s[s$cause_short==if(P==1)target else row$series,];stopifnot(nrow(s)==1)
    boxx(0,y-7,504,14,if(P==1&&row$series=='Prevalence')'#F9ECE2' else wash)
    tx(2,y,if(P==1)row$series else if(row$series=='All causes')'Total attributable deaths' else paste(row$series,'deaths'),6.15,ink,TRUE)
    vals=c(s$pred,row$unconstrained_2050_full,row$constrained_d1_2050_full,row$gam_2050_full,s$pred_nocovid)
    for(k in 1:5)rt(c(172,247,319,401,501)[k],y,mark(vals[k]),6.25,if(k==1)blue else ink,k==1)
   }
   tx(1,89,if(P==1)'The prevalence refit selected a different ARIMA order. The 2050 refit is 22.6% higher.' else 'Cause-specific forecasts and the total were fitted independently. The component forecasts need not sum to the total.',6.25,ink,TRUE)
   tx(1,103,'Omitting 2019-2021 tests sensitivity to the fitting period. This contrast cannot isolate a pandemic effect.',6.15,dimc)
  }
 }
 },c('Global CKD projections and model sensitivity','Two scenarios for kidney cancer through 2050','Kidney dysfunction burden projected to 2050')[P],
 paste0('a,b, Global estimates for adults aged 65 years and older. The vertical line marks the final GBD year. The UN World Population Prospects 2024 scenario applies fixed ',if(P==2)'GLOBOCAN 2024' else 'GBD 2023',' age-specific rates. The ',mod,' model extrapolates GBD 1990-2023 counts. Shading and intervals in d are nominal 95% prediction intervals (PI) using the supplied adjusted model standard errors. The demographic scenario has no model interval. c, Five models were evaluated on 2019-2023. MAPE, mean absolute percentage error. d, Regional changes use each GBD 2023 estimate as a fixed denominator. e, Fits excluding 2019-2021 are sensitivity analyses. ',c('The primary ARIMA prevalence projection and the separate sensitivity refit differ materially. The order selected was unstable.','GAM, generalised additive model. The baseline sources differ in year and population coverage.','DALYs, disability-adjusted life years. Mortality totals were modelled separately from their components.')[P]),'2050 年人口情景、趋势预测与敏感性')
}
