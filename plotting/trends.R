t5=function(){
 comp=if(P==3)c('Attributable CVD','Direct CKD') else c(target,target)
 mm=if(P==3)c('Deaths','Deaths') else c(focal,'Deaths')
 nm=list(c('CKD prevalence','CKD mortality'),c('Incidence','Mortality'),c('Attributable CVD','Direct CKD'))[[P]]
 pal=if(P==3)c(rust,teal) else c(blue,rust)
 ys=lapply(1:2,function(j)histdata[histdata$cause==comp[j]&histdata$measure==mm[j],])
 apc=lapply(1:2,function(j){
  a=ap[ap$measure_std==mm[j]&ap$sex=='Both',];if(P!=2)a=a[a$cause_short==comp[j],]
  a[match(c('Global',whos),a$location_std),]
 })
 spec('Fig5',c(175,139,161),c(1,1,1,1,2,1,2,1,2,3,1,2),c('Global age-standardised rates, 1990-2023','Annual change in standardised rates, 2000-2023','Decomposition of the change in deaths, 2000-2023',if(P==3)'Cause-specific contributions to mortality trends' else 'Mortality attributed to individual risks, 2023 and annual change since 2000'),function(i,w,h){
 if(i<=2)for(k in 1:2)key(c(7,126)[k],20,pal[k],nm[k],if(i==1)k+3 else c(1,3)[k],6.15)
 if(i==1){
  v=lapply(ys,function(z)100*z$rate/z$rate[z$year==1990])
  ll=pretty(range(unlist(v)),n=5)
  a=plotbox(30,38,203,103,c(1990,2023),range(ll),c(1990,2000,2010,2023),ll)
  for(j in 1:2){linep(a$x(ys[[j]]$year),a$y(v[[j]]),pal[j],1.35,j);dt(a$x(2023),a$y(tail(v[[j]],1)),2.2,pal[j])}
  tx(2,166,'Each series is indexed to its own 1990 rate (1990 = 100).',6.05,dimc)
 }else if(i==2){
  vv=unlist(lapply(apc,function(df)c(df$APC_lower,df$APC_upper)));stopifnot(all(is.finite(vv)))
  ticks=pretty(range(c(0,vv)),n=4)
  fx=axisX(74,32,135,113,range(ticks),ticks,label='Estimated annual percentage change (%)')
  ln(fx(0),32,fx(0),145,dimc,.65,2)
  for(j in 1:7){
   y=40+16*(j-1);tx(0,y,c('Global',wlab)[j],6.05,ink,j==1)
   for(k in 1:2){
    z=apc[[k]][j,];yy=y+c(-3.05,3.05)[k]
    ln(fx(z$APC_lower),yy,fx(z$APC_upper),yy,pal[k],1.1)
    if(k==1)dt(fx(z$APC),yy,1.8,pal[k]) else rh(fx(z$APC),yy,2.25,pal[k])
    rt(243,yy,sprintf('%+.2f',z$APC),5.5,pal[k])
   }
  }
 }else if(i==3){
  a=decomp[decomp$sex=='Both'&decomp$measure_std=='Deaths',]
  if(P!=2)a=a[a$cause_short==target,]
  a=a[match(c('Global',whos),a$location_std),]
  stopifnot(max(abs(with(a,delta_population+delta_aging+delta_epidemiology-total_change)))<2)
  tx(0,22,'Region',6.15,ink,TRUE)
  for(j in 1:3){
   x0=81+(j-1)*114;mid(x0+37,22,c('Population size','Age structure','Age-specific rates')[j],6.25,ink,TRUE)
   vals=a[[c('delta_population','delta_aging','delta_epidemiology')[j]]]
   v=vals/max(abs(vals))*35
   ln(x0+35,30,x0+35,121,dimc,.48)
   for(k in 1:7){
    y=37+13*(k-1);if(j==1)tx(0,y,c('Global',wlab)[k],6.05,ink,k==1)
    boxx(x0+35+min(v[k],0),y-3.1,abs(v[k]),6.2,if(v[k]>0)rust else blue)
    rt(x0+107,y,paste0(if(vals[k]>=0)'+' else '',mark(vals[k])),6,ink,k==1)
   }
  }
  rt(501,22,'Net change',6.25,ink,TRUE)
  for(k in 1:7){v=a$total_change[k];rt(501,37+13*(k-1),paste0(if(v>=0)'+' else '',mark(v)),6.2,ink,TRUE)}
  tx(1,133,'Additional deaths are positive. Each component has its own symmetric scale. Labels show counts, rounded independently.',6.15,dimc)
 }else if(i==4&&P!=3){
  a=tb('Risk');a=a[a$sex=='Both'&a$location_std=='Global'&a$measure_std=='Deaths',];a=a[order(-a$total_cases),]
  b=tb('RiskUI');b=b[b$sex=='Both'&b$measure_std=='Deaths',];b=b[match(a$risk,b$risk),]
  stopifnot(max(abs(b$total_cases-a$total_cases))<1)
  k=nrow(a);yl=seq(37,119,length.out=k)
  nm0=sub('Occupational exposure to trichloroethylene','Trichloroethylene',sub('High body-mass index','High BMI',a$risk))
  tx(0,21,'Risk exposure',6.2,ink,TRUE);tx(113,21,'Deaths and aggregate bounds',6.2,ink,TRUE)
  tx(318,21,'Annual change and 95% confidence interval',6.2,ink,TRUE)
  ticks=pretty(c(0,range(b$total_cases_upper))/1000,n=4)
  if(min(b$total_cases_lower)<0)ticks=c(-10,ticks)
  xf=axisX(111,29,134,100,c(min(ticks),max(ticks)),ticks,ifelse(ticks<0,'',ticks),'Deaths (thousands)')
  lim=pretty(range(c(0,a$APC_lower,a$APC_upper)),n=4);xg=axisX(319,29,143,100,range(lim),lim,label='Annual change (%)')
  ln(xg(0),29,xg(0),128,dimc,.62,2)
  for(j in seq_len(k)){
   y=yl[j];tx(1,y,nm0[j],6.25)
   ln(xf(b$total_cases_lower[j]/1000),y,xf(b$total_cases_upper[j]/1000),y,blue,1.04);dt(xf(b$total_cases[j]/1000),y,2.6,blue)
   rt(284,y,mark(b$total_cases[j]),6.05)
   c=if(a$APC[j]>0)rust else teal
   ln(xg(a$APC_lower[j]),y,xg(a$APC_upper[j]),y,c,1.1);dt(xg(a$APC[j]),y,2.6,c)
   rt(501,y,sprintf('%+.2f%%',a$APC[j]),6.1,c,TRUE)
  }
  if(P==2)tx(1,155,'Trichloroethylene refers to occupational exposure.',5.95,dimc)
 }else{
  a=ap[ap$measure_std=='Deaths'&ap$sex=='Both'&ap$location_std=='Global',]
  a=a[match(c('All causes','Direct CKD','Attributable CVD','IHD','Stroke','PAD'),a$cause_short),]
  tick=pretty(range(c(0,a$APC_lower,a$APC_upper)),n=4)
  pos=axisX(279,33,147,102,range(tick),tick,label='Annual change (%)')
  ln(pos(0),33,pos(0),135,dimc,.6,2)
  tx(1,21,'Outcome',6.25,ink,TRUE);rt(152,21,'Deaths in 2000',6.2,ink,TRUE);rt(218,21,'Deaths in 2023',6.2,ink,TRUE)
  mid(355,21,'Change in mortality rate',6.25,ink,TRUE);rt(501,21,'EAPC (95% CI)',6.2,ink,TRUE)
  for(j in 1:6){
   y=41+17*j-17;col=c(ink,teal,rust,rust,rust,rust)[j]
   tx(if(j<4)1 else 10,y,c('All attributable deaths','Direct CKD','Attributable CVD','Ischaemic heart disease','Stroke','Peripheral artery disease')[j],6.2,col,j<4)
   rt(152,y,mark(a$total_cases_2000[j]),6.3);rt(218,y,mark(a$total_cases_2023[j]),6.3)
   ln(pos(a$APC_lower[j]),y,pos(a$APC_upper[j]),y,col,1.15);dt(pos(a$APC[j]),y,2.4,col)
   rt(501,y,sprintf('%.2f (%.2f, %.2f)',a$APC[j],a$APC_lower[j],a$APC_upper[j]),6)
  }
 }
 },c('CKD mortality, demographic change and risks','Kidney cancer trends and attributable risks','Divergent trends in cardiovascular and CKD mortality')[P],
 paste0('a, Global age-standardised rates at ages 65 years and older, indexed separately to 1990. b, Estimated annual percentage changes (EAPC) and 95% confidence intervals for 2000-2023. c, Das Gupta decomposition of the change in deaths into population size, age structure and age-specific rates. ',if(P==3)'d, Global counts and mortality EAPCs. Indented causes contribute to the cardiovascular disease (CVD) total. Falling rates may coexist with increasing counts.' else 'd, Modelled deaths attributed to each risk, summed lower and upper bounds, and EAPCs of the standardised mortality rate with 95% confidence intervals. Bounds are aggregated from published estimates. Risk categories can overlap and should not be added. BMI, body-mass index.',' All panels use GBD 2023.'),'历史趋势与死亡变化分解')
}
