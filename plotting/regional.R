t2=function(){
 a=tb(if(P==2)'Table1' else 'Regional')
 if(P==1){all=a;a=a[a$cause_short==target,];a$primary=a$asr_65plus_Prevalence;a$secondary=a$asr_65plus_Deaths}
 if(P==2){a=a[a$region_type%in%c('Geographic region','WHO region'),];a$location_std=a$location;a$primary=a$asir_Both;a$secondary=a$asmr_Both}
 if(P==3){a$primary=a[['asr_65plus_All causes_DALYs']];a$secondary=a[['asr_65plus_All causes_Deaths']]}
 a=a[order(a$region_type!='WHO region',-a$secondary),]
 stopifnot(nrow(a)==27)
 mh=c('CKD prevalence','Incidence','DALYs')[P]
 metric=c('Composition of CKD deaths','Mortality-to-incidence ratio','Cardiovascular share of deaths')[P]
 spec('Fig2',c(153,328),c(1,1,2,2,1,2),c(paste0('WHO regions, ages 65 years and older   /   ',baseyr),paste0(if(P==2)'Geographic regions' else 'GBD regions',' ranked by age-standardised mortality')),function(i,w,h){
  z=a[(a$region_type=='WHO region')==(i==1),];m=nrow(z)
  nm=sub('^WHO ','',z$location_std)
  yy=39+(1:m-1)*11.9
  if(i==1)yy=39+0:5*12.8
  max1=max(a$primary);max2=max(a$secondary)
  tx(1,23,'Region',6.2,ink,TRUE);tx(96,23,mh,6.3,ink,TRUE);tx(221,23,'Mortality',6.3,ink,TRUE);tx(344,23,metric,6.3,ink,TRUE)
  ln(0,30,502,30)
  for(j in seq_len(m)){
   y=yy[j];if(j%%2==0)boxx(0,y-5.5,504,11,wash)
   tx(1,y,nm[j],6)
   boxx(96,y-2.9,81*z$primary[j]/max1,5.8,blue)
   rt(209,y,mark(z$primary[j],if(P==2)2 else 0),6.05)
   boxx(221,y-2.9,80*z$secondary[j]/max2,5.8,rust)
   rt(332,y,mark(z$secondary[j],if(P==2)2 else 1),6.05)
   if(P==1){
    d=all[all$location_std==z$location_std[j],];v=d$total_cases_Deaths[match(causes,d$cause_short)]
    stopifnot(is.finite(sum(v)));x=344
    for(k in seq_along(v)){b=156*v[k]/sum(v);boxx(x,y-3.5,b,7,cc[k]);x=x+b}
   }else{
    score=if(P==2)z$MIR_Both[j] else z$CVD_share_deaths_pct[j]/100
    ln(346,y,470,y,'#D4DFE4',1);ln(346,y,346+124*score,y,teal,1.4);dt(346+124*score,y,2.3,teal)
    rt(501,y,if(P==2)mark(score,3) else pct(score*100),6.15)
   }
  }
  low=max(yy)+12
  if(P==1){
   for(k in 1:5)key(c(6,91,185,291,379)[k],low+2,cc[k],cp[k],2,6.15)
  }else{
   ln(346,low,470,low,dimc,.5);mid(c(346,408,470),low+6,if(P==2)c('0','0.5','1') else c('0%','50%','100%'),5.85)
  }
  tx(1,h-6,paste0('Rates per 100,000 at ages 65+. Each rate column uses a common scale across panels.  ',if(P==2)'GLOBOCAN 2024' else 'GBD 2023'),6.05,dimc)
 },c('Regional CKD mortality and underlying causes','Regional kidney cancer incidence and mortality','Regional mortality attributable to kidney dysfunction')[P],
 paste0('a, Six WHO regions. b, ',if(P==2)'Twenty-one GLOBOCAN geographic regions.' else 'Twenty-one GBD regions.',' Regions are ordered by decreasing mortality within each classification. Age-standardised rates use a truncated standard for ages 65 years and older. Within each rate column bars extend from zero to the observed maximum across both panels. The classifications overlap and should not be summed. ',c('Stacked bars show the contributions of the five CKD causes to all CKD deaths in each region.','The mortality-to-incidence ratio divides the standardised mortality rate by the corresponding incidence rate. It is an ecological measure.','The cardiovascular fraction uses cause-specific death counts. DALYs, disability-adjusted life years.')[P]),'区域负担与构成对照')
}
