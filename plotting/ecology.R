# Figure 4. All observations are countries or territories, weighted equally.
# - CKD: separate the HDI association from matched resource correlations.
# - Cancer: contrast HDI-tier estimates with country-level rates and MIR.
# - Kidney dysfunction: contrast mortality gradients with cause composition.
# Uses the 183 mm grid and the typography, palette and exporters in core.R.
t4=function(){
  d=country
  g=d[is.finite(d$hdi) & !is.na(d$hdi_group),]
  if(P==3)g=g[is.finite(g$uhc_sci),]
  tier=c('Low','Medium','High','Very high')
  stopifnot(nrow(d)==c(204,186,204)[P],nrow(g)==c(191,176,191)[P],
            all(g$hdi_group %in% tier),!anyDuplicated(g$iso3))
  if(P==2)stopifnot(sum(!is.finite(g$MIR))==13,
                    all(is.finite(g$MIR)==(g$asir>0)))
  if(P==1){
    adj=tb('TableS9')
    funding=c('Full public','Partial public','Mixed','Private/OOP/Other')
    fund=d[is.finite(d$YLD_DALY_ratio)&!is.na(d$krt_funding_tier),]
    kw=kruskal.test(YLD_DALY_ratio~krt_funding_tier,data=fund)
    stopifnot(nrow(fund)==157,all(fund$krt_funding_tier %in% funding),nrow(adj)==5)
    for(k in 1:nrow(adj)){
      a=adj[k,]
      x=g[[a$predictor]]
      y=g[[a$outcome]]
      ok=is.finite(x)&is.finite(y)
      stopifnot(sum(ok)==a$n,abs(cor(x[ok],y[ok],method='spearman')-a$unadjusted_rs)<1e-6)
    }
  }
  sig=function(p)if(p<.001)'P < 0.001' else sprintf('P = %.3f',p)
  coefstr=function(r)sub('^-','−',sprintf('%+.3f',r))
  hdi='Human Development Index'
  scatter=function(w,h,field,ylab,top,steps,scale=1,uhc=FALSE,logratio=FALSE,lab=NULL){
    xx=if(uhc)g$uhc_sci else g$hdi
    yy=g[[field]]*scale
    ok=is.finite(xx)&is.finite(yy)
    x=xx[ok]; y=yy[ok]
    test=cor.test(x,y,method='spearman',exact=FALSE)
    rr=unname(test$estimate)
    tx(1,19,ylab,6.15,dimc)
    rt(w-1,19,paste0('n = ',length(x)),6.25,ink,TRUE)
    xlim=if(uhc)c(20,100) else c(.35,1)
    xt=if(uhc)seq(20,100,20) else (4:10)/10
    xtlab=if(uhc)xt else sprintf('%.1f',xt)
    if(is.null(lab))lab=mark(steps)
    if(logratio){
      stopifnot(all(y>0)); y=log2(y)
      ylim=log2(c(.2,top));steps=log2(steps)
    }else ylim=c(0,top)
    stopifnot(all(x>=xlim[1]&x<=xlim[2]),all(y>=ylim[1]&y<=ylim[2]))
    bx=plotbox(28,32,w-36,h-72,xlim,ylim,xt,steps,xtlab,lab)
    xs=seq(min(x),max(x),length.out=150)
    fit=loess(y~x,span=.75,degree=2)
    pred=predict(fit,newdata=data.frame(x=xs),se=TRUE)
    delta=qt(.975,pred$df)*pred$se.fit
    hi=pred$fit+delta
    lo=pred$fit-delta
    stopifnot(all(is.finite(c(hi,lo))),all(hi<=ylim[2]),all(pred$fit>ylim[1]))
    # Render only the displayed domain of the pointwise band.
    poly(bx$x(c(xs,rev(xs))),bx$y(c(hi,rev(pmax(ylim[1],lo)))),
         grDevices::adjustcolor(theme,.14))
    dt(bx$x(x),bx$y(y),1.64,grDevices::adjustcolor(theme,.53),white,.18)
    linep(bx$x(xs),bx$y(pred$fit),ink,1.27)
    mid((w+20)/2,h-21,if(uhc)'WHO UHC Service Coverage Index' else hdi,6.2)
    tx(2,h-6,paste0('Spearman ρ = ',coefstr(rr)),6.35,theme,TRUE)
    rt(w-2,h-6,sig(test$p.value),6.25,ink)
  }
  funding_panel=function(w,h){
    tx(1,19,'Years lived with disability as a share of DALYs (%)',6.12,dimc)
    rt(w-1,19,paste0('n = ',nrow(fund)),6.25,ink,TRUE)
    y=c(47,73,99,125)+(h-180)*c(0,.33,.67,1)
    bx=axisX(73,32,w-81,h-72,c(0,80),seq(0,80,20))
    tx(1,32,'Funding',5.85,ink,TRUE);rt(65,32,'n',5.9,ink,TRUE)
    for(k in 1:4){
      v=sort(100*fund$YLD_DALY_ratio[fund$krt_funding_tier==funding[k]])
      stopifnot(all(v>=0&v<=80))
      tx(1,y[k],c('Full public','Partial public','Mixed','Private / other')[k],6.05)
      rt(65,y[k],length(v),6.1,dimc)
      # Fixed vertical displacement separates coincident values with no horizontal jitter.
      offset=(((seq_along(v)*.61803398875)%%1)-.5)*15
      dt(bx(v),y[k]+offset,1.45,grDevices::adjustcolor(teal,.42))
      q=quantile(v,c(.25,.50,.75),names=FALSE)
      ln(bx(q[1]),y[k],bx(q[3]),y[k],ink,1.45)
      dt(bx(q[2]),y[k],2.6,white,ink,1.1)
    }
    mid((w+65)/2,h-21,'YLD / DALY (%)',6.2)
    tx(2,h-6,'Kruskal–Wallis test',6.35,theme,TRUE)
    rt(w-2,h-6,sig(kw$p.value),6.25)
  }
  matched_panel=function(w,h){
    a=adj[c(3,2,1,5,4),]
    tx(1,22,'Resource per million',6.15,ink,TRUE)
    tx(89,22,'Outcome',6.15,ink,TRUE)
    rt(143,22,'n',6.15,ink,TRUE)
    mid(245,22,'Spearman rank correlation',6.15,ink,TRUE)
    key(358,22,dimc,'Unadjusted',1,6.15)
    key(433,22,teal,'HDI-adjusted',3,6.15)
    rows=c(38,55,72,94,111)
    fx=function(z)156+178*(z+.36)/.64
    ticks=c(-.3,-.2,-.1,0,.1,.2)
    ln(fx(ticks),30,fx(ticks),120,faint,.45)
    ln(fx(0),30,fx(0),120,dimc,.65)
    ln(1,83,w-1,83,faint,.52)
    ln(156,120,334,120,dimc,.5)
    mid(fx(ticks),128,c('−0.3','−0.2','−0.1','0','0.1','0.2'),6.0)
    tx(1,rows[1],'Nephrologists',6.3,ink,TRUE)
    tx(1,rows[4],'Haemodialysis centres',6.3,ink,TRUE)
    v=c('asr_65plus_Prevalence'='Prevalence','asr_65plus_Deaths'='Mortality','MPR'='MPR')
    val=function(r,p)paste0(coefstr(r),'  (',sig(p),')')
    for(k in seq_len(nrow(a))){
      r=a[k,]; y=rows[k]
      tx(89,y,v[[r$outcome]],6.2);rt(143,y,r$n,6.15,dimc)
      p1=fx(r$unadjusted_rs);p2=fx(r$partial_rs_hdi_adj)
      ln(p1,y,p2,y,'#A7B9BF',1.3)
      dt(p1,y,2.6,dimc);rh(p2,y,3.25,teal)
      mid(378,y,val(r$unadjusted_rs,r$unadjusted_p),6.12)
      mid(459,y,val(r$partial_rs_hdi_adj,r$partial_p),6.12)
    }
    tx(1,h-6,'Each pair uses the same countries with complete outcome, resource and HDI data.',6.2,dimc)
  }
  tier_panel=function(w,h){
    y=seq(49,h-56,length.out=4)
    if(P==2){
      a=tb('Table1')
      a=a[match(paste(tier,'HDI'),a$location),]
      stopifnot(!anyNA(a$MIR_Both))
      key(6,19,blue,'Incidence',1,6.15);key(74,19,rust,'Mortality',3,6.15)
      rt(w-1,19,'GLOBOCAN 2024',6.15,dimc)
      tx(1,34,'HDI tier',6.1,ink,TRUE);rt(w-4,34,'MIR',6.1,ink,TRUE)
      fx=axisX(43,34,w-86,h-74,c(0,50),seq(0,50,10))
      for(k in 1:4){
        tx(1,y[k],tier[k],6.15)
        rt(w-4,y[k],mark(a$MIR_Both[k],3),6.25,ink,TRUE)
        # Parallel tracks keep the low-tier markers distinct.
        idx=fx(a$asir_Both[k]);mort=fx(a$asmr_Both[k])
        ln(fx(0),y[k]-3.2,idx,y[k]-3.2,blue,1.05)
        ln(fx(0),y[k]+3.2,mort,y[k]+3.2,rust,1.05)
        dt(idx,y[k]-3.2,2.45,blue);rh(mort,y[k]+3.2,3,rust)
      }
      mid(w/2,h-21,'Age-standardised rate per 100,000',6.2)
      tx(1,h-6,'MIR is the ratio of mortality to incidence rates.',6.15,dimc)
    }else{
      a=tb('TableS9')
      a=a[match(tier,a$hdi_group),]
      q=t(vapply(tier,function(k)quantile(g[['asr_65plus_All causes_Deaths']][g$hdi_group==k],c(.25,.5,.75),names=FALSE),numeric(3)))
      stopifnot(all(abs(a$median_65plus_All_ASMR-q[,2])<1e-5),
                all(abs(a$iqr_65plus_All_Q25-q[,1])<1e-5),
                all(abs(a$iqr_65plus_All_Q75-q[,3])<1e-5))
      tx(1,19,'Mortality rate per 100,000',6.15,dimc)
      rt(w-1,19,paste0('n = ',sum(a$n_countries)),6.25,ink,TRUE)
      tx(1,34,'HDI tier',6.1,ink,TRUE);rt(48,34,'n',6.1,ink,TRUE)
      rt(w-1,34,'Median (IQR)',6.1,ink,TRUE)
      fx=axisX(57,34,w-137,h-74,c(0,750),seq(0,750,250))
      for(k in 1:4){
        tx(1,y[k],tier[k],6.15);rt(48,y[k],a$n_countries[k],6.1,dimc)
        ln(fx(q[k,1]),y[k],fx(q[k,3]),y[k],theme,1.65)
        dt(fx(q[k,2]),y[k],2.9,theme,white,.45)
        rt(w-1,y[k],sprintf('%.1f (%.1f–%.1f)',q[k,2],q[k,1],q[k,3]),6.1,ink,k==4)
      }
      mid(w/2,h-21,'Age-standardised mortality per 100,000',6.2)
      tx(1,h-6,'Each country contributes equally to its HDI tier.',6.15,dimc)
    }
  }
  head=list(
    c('CKD prevalence and human development','CKD mortality and human development',
      'Mortality-to-prevalence ratio','Public funding of haemodialysis',
      'Kidney care resources and CKD burden before and after HDI adjustment'),
    c('Kidney cancer burden by development level','Incidence and human development',
      'Mortality and human development','Mortality-to-incidence ratio'),
    c('Attributable mortality by development level','Mortality and human development',
      'Mortality and health service coverage','Cardiovascular-to-kidney mortality ratio')
  )[[P]]
  desc=c(
    'a–c, Age-standardised CKD prevalence and mortality and the mortality-to-prevalence ratio (MPR) in 191 of 204 countries and territories with Human Development Index (HDI) data. d, Each dot represents one of 157 countries with a funding classification and disability data. Open circles show medians and lines show interquartile ranges. Private / other includes out-of-pocket financing. YLD, years lived with disability. DALY, disability-adjusted life year. e, Unadjusted and HDI-adjusted partial Spearman correlations use identical sets of countries within each row. Resource densities refer to the total population. Data come from GBD 2023 and ISN-GKHA 2023.',
    'a, GLOBOCAN 2024 estimates by Human Development Index (HDI) tier. The mortality-to-incidence ratio (MIR) divides the age-standardised mortality rate by the age-standardised incidence rate. b,c, Country estimates of incidence and mortality for the 176 of 186 countries and territories with HDI data. d, Thirteen of these countries had zero estimated incidence and an undefined MIR, leaving 163 for this analysis. A country-level MIR cannot estimate individual survival.',
    'a, Median age-standardised mortality attributable to kidney dysfunction and interquartile range (IQR) within each Human Development Index (HDI) tier. b,c, Associations with HDI and the WHO Universal Health Coverage (UHC) Service Coverage Index. d, Ratio of attributable cardiovascular to direct CKD mortality rates, displayed and smoothed on a logarithmic scale. A ratio of one indicates equal rates. All panels use the same 191 of 204 countries and territories with complete HDI and UHC records in 2023.'
  )[P]
  cells=c(1,1,1,1,2,1,2,1,1,2,2,1)
  if(P==1)cells=c(cells,3,1,2)
  spec('Fig4',if(P==1)c(180,180,150) else c(193,193),cells,head,function(i,w,h){
    if(P==1){
      if(i==1)scatter(w,h,'asr_65plus_Prevalence','Prevalence per 100,000',65000,seq(0,60000,15000))
      if(i==2)scatter(w,h,'asr_65plus_Deaths','Deaths per 100,000',1000,seq(0,1000,250))
      if(i==3)scatter(w,h,'MPR','Mortality-to-prevalence ratio (×1,000)',25,seq(0,25,5),1000)
      if(i==4)funding_panel(w,h)
      if(i==5)matched_panel(w,h)
    }else if(i==1)tier_panel(w,h)
    else if(P==2){
      if(i==2)scatter(w,h,'asir','New cases per 100,000',90,seq(0,90,15))
      if(i==3)scatter(w,h,'asmr','Deaths per 100,000',40,seq(0,40,10))
      if(i==4)scatter(w,h,'MIR','Mortality-to-incidence ratio',1.04,seq(0,1,.2),lab=sprintf('%.1f',seq(0,1,.2)))
    }else{
      if(i%in%2:3)scatter(w,h,'asr_65plus_All causes_Deaths','Attributable deaths per 100,000',1800,seq(0,1800,450),uhc=i==3)
      if(i==4)scatter(w,h,'CVD_to_CKD_ratio','CVD / CKD rate ratio (log scale)',64,c(.25,1,4,16,64),logratio=TRUE,lab=c('0.25','1','4','16','64'))
    }
  },c('Human development, kidney care resources and CKD burden','Human development and kidney cancer rates','Kidney dysfunction, development and health coverage')[P],
    paste(desc,'Rates refer to adults aged 65 years or older, standardised to the truncated Segi–Doll population. Each scatter point represents a country or territory. Curves show local quadratic regression (LOESS, span 0.75) with pointwise 95% confidence bands shown within the non-negative plotting domain. Spearman rank correlations use unweighted country estimates. P values are two-sided for correlations. These ecological associations cannot establish causation.'),
    c('人类发展水平、肾脏照护资源与老年慢性肾脏病负担','人类发展水平与老年肾癌发病、死亡及其比值','人类发展水平、卫生服务覆盖与肾功能受损归因死亡')[P])
}
