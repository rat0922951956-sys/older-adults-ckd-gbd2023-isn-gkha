source('details.R',encoding='UTF-8')
tumour=function(x,y,w,h)organ_kidney(x,y,w,h,TRUE)
t7=function(){
 labels=list(
 c('Older adults','Vascular stress','Glomerular injury','Chronic kidney disease','Age 65 years and older','High systolic blood pressure','Possible loss of filtration','Multiple causes'),
 c('Adipose tissue','Metabolic signalling','Renal tumour','Case ascertainment','High body-mass index','Insulin and adipokines','Possible tumour development','Imaging and registration'),
 c('Kidney dysfunction','Inflammatory signalling','Vascular injury','Cardiovascular disease','Reduced filtration or albuminuria','Circulating mediators','Atherosclerosis','Cardiac manifestations'))[[P]]
 draws=list(list(organ_seniors,artery,glomerulus,organ_kidney),list(adipose,signals,tumour,microscope),list(organ_kidney,signals,artery,organ_heart))[[P]]
 if(P<3){
  d=subset(tb('RiskUI'),sex=='Both'&measure_std=='DALYs')
  d=d[order(-d$total_cases),]
  labs=sub('Occupational exposure to trichloroethylene','Occupational trichloroethylene',d$risk)
 }else{
  d=subset(tb('Table1UI'),sex=='Both'&measure_std=='Deaths'&age_scope=='65+ (Truncated)')
  tot=d$total_cases[d$cause_short=='All causes'];cv=d$total_cases[d$cause_short=='Attributable CVD']
  d=d[match(c('Direct CKD','IHD','Stroke','PAD'),d$cause_short),]
  labs=c('Direct CKD','Ischaemic heart disease','Stroke','Peripheral artery disease')
  stopifnot(abs(sum(d$total_cases)-tot)<1,abs(sum(d$total_cases[-1])-cv)<1)
 }
 heading=c(c('Proposed pathway linking vascular stress to CKD','Possible links between adiposity, kidney cancer and diagnosis','Proposed cardiovascular pathway in kidney dysfunction')[P],
 c('CKD disability-adjusted life years attributed to individual risks','Kidney cancer disability-adjusted life years attributed to individual risks','Deaths attributed to kidney dysfunction by underlying cause')[P],
 c('Kidney care resources and mortality relative to prevalence','Incidence and the denominator of the mortality-to-incidence ratio','Cardiovascular share of deaths attributed to kidney dysfunction')[P])
 h2=c(184,136,154)[P]
 spec('S2',c(145,h2,105),c(1,1,2,2,1,2,3,1,2),heading,function(i,w,h){
 if(i==1){
  rt(w-2,5,'Hypothesis only',6.35,theme,TRUE)
  x=seq(58,w-58,length.out=4);for(k in 1:4){
   draws[[k]](x[k]-35,18,70,70)
   mid(x[k],99,labels[k],6.6,theme,TRUE)
   mid(x[k],111,labels[k+4],6.25,ink)
   if(k<4)arr(x[k]+41,53,x[k+1]-41,53,dimc,2)
  }
  ln(0,123,w,123);arr(4,135,24,135,dimc,2)
  tx(31,135,c('The pathway illustrates one potential mechanism. The GBD data do not track individual progression to CKD.',
   'Dashed arrows show possible biological and detection processes. The analysis does not estimate their separate effects.',
   'The arrows indicate a proposed pathway. The burden estimates do not measure inflammation or establish mediation.')[P],6.35,dimc)
 }else if(i==2){
  tx(1,21,if(P==3)'Underlying cause' else 'Risk exposure',6.35,ink,TRUE)
  tx(128,21,'GBD 2023, ages 65 years and older',6.25,dimc)
  rt(w-2,21,'Estimate and aggregate bounds',6.3,ink,TRUE)
  sc=c(1e6,1e3,1e6)[P]
  ticks=list(seq(0,12,by=3),seq(0,600,by=150),seq(0,2,by=.5))[[P]]
  fx=axisX(131,32,211,h-75,c(if(P==1)-.3 else 0,max(ticks)),ticks,label=c('DALYs (millions)','DALYs (thousands)','Attributable deaths (millions)')[P])
  if(P==1)ln(fx(0),32,fx(0),h-43,dimc,.6)
  yy=seq(41,h-52,length.out=nrow(d))
  for(k in seq_along(yy)){
   y=yy[k];co=if(P==3)if(k==1)teal else rust else theme
   tx(1,y,labs[k],6.3,ink,k==1)
   ln(fx(d$total_cases_lower[k]/sc),y,fx(d$total_cases_upper[k]/sc),y,co,1.18)
   dt(fx(d$total_cases[k]/sc),y,2.5,co)
   rt(w-2,y,paste0(mark(d$total_cases[k]),'  (',mark(d$total_cases_lower[k]),' to ',mark(d$total_cases_upper[k]),')'),6.25,ink,k==1)
  }
  tx(1,h-5,c('Risk estimates overlap. Summed lower bounds for heat and lead exposure extend below zero.',
   'The three estimates can overlap. They cannot be summed to obtain the combined attributable burden.',
   'The three cardiovascular causes form the cardiovascular component. Direct CKD deaths are counted separately.')[P],6.2,dimc)
 }else{
  if(P==1){
   q=na.omit(country[c('nephrologist_pmp','MPR','hdi')]);r=cor(q,method='spearman')
   a=r[1,2];b=(a-r[1,3]*r[2,3])/sqrt((1-r[1,3]^2)*(1-r[2,3]^2))
   st=c('Locations with complete data','Unadjusted correlation','HDI-adjusted correlation')
   vs=c(paste0('n = ',nrow(q)),sprintf('Spearman rank, %+.3f',a),sprintf('Partial rank, %+.3f',b))
   tag=c('Nephrologists per million people and the age-standardised CKD mortality-to-prevalence ratio, 2023.',
   'The change in direction after adjustment for the Human Development Index (HDI) cannot identify a causal effect of staffing.')
  }else if(P==2){
   q=country;ok=q$asir>0
   st=c('All locations','Defined ratio','Defined ratio and HDI')
   vs=paste0('n = ',c(nrow(q),sum(ok),sum(ok&is.finite(q$hdi))))
   tag=c('GLOBOCAN 2024, both sexes aged 65 years and older. The ratio divides age-standardised mortality by incidence.',
   paste(sum(!ok),'locations had zero estimated incidence. The ratio is undefined in these locations and cannot measure individual survival.'))
  }else{
   st=c('Direct CKD deaths','Cardiovascular deaths','Total attributable deaths')
   vs=c(paste0(mark(d$total_cases[1]),'  (',pct(100*d$total_cases[1]/tot),')'),paste0(mark(cv),'  (',pct(100*cv/tot),')'),mark(tot))
   tag=c('GBD 2023, both sexes aged 65 years and older. Counts are rounded independently.',
    'The cardiovascular share uses all deaths attributed to kidney dysfunction as its denominator. It is a population estimate.')
  }
  tx(0,21,tag[1],6.3,dimc)
  for(k in 1:3){x=(k-1)*(w+8)/3
   boxx(x,34,(w-16)/3,40,if(k==2)sky else wash)
   mid(x+(w-16)/6,45,st[k],6.35,ink)
   mid(x+(w-16)/6,62,vs[k],7,theme,TRUE)
  }
  tx(0,91,tag[2],6.3,ink)
 }
 },c('Vascular stress, CKD burden and kidney care','Adiposity, kidney cancer and case detection','Cardiorenal pathways and attributed deaths')[P],
 paste0('a, A conceptual illustration based on the Discussion. Dashed arrows represent hypotheses that these population data cannot test. b, Global estimates for both sexes aged 65 years and older in GBD 2023. Lines show sums of reported lower and upper endpoints and do not represent newly estimated joint uncertainty intervals. ',
 c('DALYs, disability-adjusted life years. Separate risk attributions may overlap. c, National nephrologist density and the mortality-to-prevalence ratio among older adults, before and after adjustment for development. These correlations use identical complete cases.',
 'DALYs, disability-adjusted life years. The exposure categories can overlap. c, GLOBOCAN 2024 supplies the separate incidence and mortality estimates. HDI, Human Development Index. These indicators cannot distinguish biological risk from differences in diagnosis or registration.',
 'Cardiovascular deaths include ischaemic heart disease, stroke and peripheral artery disease. c, The two components use a common denominator. CKD, chronic kidney disease. Cause-specific totals may differ by one death because of rounding.')[P]),
 c('血管应激假说、风险归因与肾脏照护','脂肪组织、肾癌与病例发现','心肾通路假说与死亡归因')[P])
}
