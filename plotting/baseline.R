agelab=c('65-69','70-74','75-79','80-84','85+')
t1=function(){
 a1=c('Prevalent CKD cases','Incident kidney cancers','Attributable deaths')[P]
 a2=c('Deaths from CKD','Kidney cancer deaths','Attributable DALYs')[P]
 mset=if(P==3)c('Deaths','DALYs') else c(focal,'Deaths')
 units0=if(P==1)c(1e6,1000) else if(P==2)c(1000,1000) else c(1000,1e6)
 d1=if(P==2)'Global incidence and deaths by sex' else if(P==1)'Age-specific composition of CKD deaths' else 'Age-specific composition of attributable deaths'
 d2=c('Global burden by cause','Kidney cancer estimates from two sources','Cardiovascular and kidney components')[P]
 spec('Fig1',c(209,165),c(1,1,1,1,2,1,2,1,1,2,2,1),c(a1,a2,d1,d2),function(i,w,h){
 if(i<=2){
  z=ages[ages$cause==target&ages$measure==mset[i],]
  ord=function(sex0){df=z[z$sex==sex0,];df[match(agelab,df$age),]}
  mm=ord('Male');ff=ord('Female');bb=ord('Both');unit=units0[i]
  stopifnot(nrow(z)==15,all(is.finite(bb$count)))
  key(7,20,blue,'Male',2);key(51,20,rust,'Female',2);key(106,20,ink,'Both sexes',4)
  rt(w-1,20,baseyr,6,dimc,TRUE)
  x=seq(48,220,length.out=5)
  for(j in 1:2){
   n=if(j==1)'count' else 'rate'
   v=if(j==1)unit else 1
   ma=roundup(c(mm[[n]],ff[[n]],bb[[n]])/v,3)
   y=if(j==1)43 else 126
   tx(2,y-10,if(j==1)paste0('Count (',if(unit==1000)'thousands' else 'millions',')') else 'Age-specific rate per 100,000',6.25,ink,TRUE)
   val=seq(0,ma,length.out=4);fy=function(t)y+58-58*t/ma
   ln(28,fy(val),240,fy(val),faint,.4);rt(24,fy(val),format(signif(val,3),trim=TRUE),5.8)
   for(k in 1:2){
    yy=fy(list(mm,ff)[[k]][[n]]/v)
    boxx(x+if(k==1)-10 else .6,yy,9.4,y+58-yy,c(blue,rust)[k])
   }
   yy=fy(bb[[n]]/v);linep(x,yy,ink,1.1);dt(x,yy,2.1,white,ink,.85)
   ln(28,y+58,240,y+58,dimc,.5)
  }
  mid(x,192,agelab,6.05);mid(134,203,'Age (years)',6.15)
 }else if(i==3&&P!=2){
  cats=if(P==1)causes else c('Direct CKD','IHD','Stroke','PAD');pal=if(P==1)cc else c(teal,rust,gold,plum)
  labs=if(P==1)cp else c('Direct CKD','Ischaemic heart disease','Stroke','Peripheral artery disease')
  d=ages[ages$measure=='Deaths'&ages$sex=='Both',]
  for(j in 1:5){
   s=d[d$age==agelab[j],];v=s$count[match(cats,s$cause)];ratio=v/sum(v)
   stopifnot(abs(1-sum(v)/s$count[s$cause==target])<.0001)
   y=24+17*(j-1);rt(29,y,agelab[j],6.15);x=35
   for(k in seq_along(v)){
    boxx(x,y-5.5,201*ratio[k],11,pal[k]);if(ratio[k]>.173)mid(x+100.5*ratio[k],y,pct(100*ratio[k]),5.9,if(k==length(v)||pal[k]==gold)ink else white,TRUE)
    x=x+201*ratio[k]
   }
  }
  if(P==1){key(5,111,cc[1],cp[1],2);key(80,111,cc[2],cp[2],2);key(161,111,cc[3],cp[3],2);key(5,124,cc[4],cp[4],2);key(80,124,cc[5],cp[5],2)}
  else for(k in 1:4)key(5+((k-1)%%2)*116,111+13*((k-1)%/%2),pal[k],labs[k],2)
  tx(1,150,'Denominator, all deaths in the indicated category and age band.',6,dimc)
 }else if(i==3){
  key(6,20,blue,'Male');key(63,20,rust,'Female',3)
  z=tb('Table1');z=z[z$region_type=='Global',]
  for(j in 1:2){
   v=unlist(z[1,paste0(c('cases_inc_','cases_mor_')[j],c('Male','Female'))])
   y=44+(j-1)*50
   tx(3,y,c('New cases','Deaths')[j],6.4,ink,TRUE);rt(235,y,paste('Total',mark(sum(v))),6.4)
   pos=3
   for(k in 1:2){ww=232*v[k]/sum(v);boxx(pos,y+10,ww,16,c(blue,rust)[k]);mid(pos+ww/2,y+18,paste0(mark(v[k]),'  (',pct(100*v[k]/sum(v)),')'),6.2,white,TRUE);pos=pos+ww}
  }
  tx(2,150,'GLOBOCAN 2024, ages 65 years and older.',6.2,dimc)
 }else if(i==4){
  if(P==1){
   d=tb('Table1UI');d=d[d$sex=='Both',]
   tx(0,23,'Cause',6.2,ink,TRUE);rt(160,23,'Prevalent cases',6.2,ink,TRUE);rt(236,23,'Deaths',6.2,ink,TRUE)
   for(k in 1:6){
    y=39+16*(k-1);if(k%%2==0)boxx(0,y-7,240,14,wash)
    if(k<6)dt(5,y,2.5,cc[k]);tx(12,y,c(cp,'Total CKD')[k],6.2,ink,k==6)
    zz=d[d$cause_short==c(causes,target)[k],];rt(160,y,mark(zz$total_cases[zz$measure_std=='Prevalence']),6.2,ink,k==6);rt(236,y,mark(zz$total_cases[zz$measure_std=='Deaths']),6.2,ink,k==6)
   }
   tx(0,150,'Global GBD estimates, ages 65 years and older.',6.1,dimc)
  }else if(P==2){
   z=tb('TableS9');z=z[z$location=='Global',]
   tx(2,24,'Source',6.3,ink,TRUE);rt(167,24,'New cases',6.3,ink,TRUE);rt(235,24,'Deaths',6.3,ink,TRUE)
   for(j in 1:3){
    y=45+(j-1)*25;boxx(0,y-10,240,20,c(wash,wash,sky)[j])
    tx(4,y,c('GLOBOCAN 2024','GBD 2023','Relative difference')[j],6.25,ink,j==3)
    rt(167,y,c(mark(z$globo2024_cases_inc),mark(z$total_cases_Incidence),sprintf('%+.2f%%',z$inc_diff_pct))[j],6.4,ink,j==3)
    rt(235,y,c(mark(z$globo2024_cases_mor),mark(z$total_cases_Deaths),sprintf('%+.2f%%',z$mor_diff_pct))[j],6.4,ink,j==3)
   }
   tx(2,125,'The difference uses GBD 2023 as its denominator.',6.25)
   tx(2,141,'The two sources refer to different calendar years.',6.25,dimc)
  }else{
   z=tb('Table1UI');z=z[z$sex=='Both'&z$measure_std=='Deaths',]
   key(7,22,teal,'Direct CKD',2);key(93,22,rust,'Attributable CVD',2)
   for(k in 1:2){
    d=z[z$age_scope==c('All ages','65+ (Truncated)')[k],]
    v=d$total_cases[match(c('Direct CKD','Attributable CVD'),d$cause_short)]
    y=45+(k-1)*48;tx(3,y,c('All ages','65 years and older')[k],6.45,ink,TRUE)
    rt(236,y,paste(mark(sum(v)),'deaths'),6.35);x=3
    for(j in 1:2){b=233*v[j]/sum(v);boxx(x,y+9,b,16,c(teal,rust)[j]);mid(x+b/2,y+17,pct(100*v[j]/sum(v)),6.45,white,TRUE);x=x+b}
   }
   tx(2,150,'CVD, cardiovascular disease. CKD, chronic kidney disease.',6.1,dimc)
  }
 }
 },c('CKD burden and aetiology in older adults','Kidney cancer in older adults by age and sex','Kidney dysfunction and cause-specific mortality')[P],
 c('a,b, Global GBD 2023 estimates for prevalent cases and deaths in five age groups. Bars show sex-specific estimates. The line denotes both sexes. Counts and age-specific rates use separate axes. c, Each bar represents all CKD deaths within one age band. d, Counts are rounded independently. The five classes are GBD cause categories, distinct from attributable risk factors.',
 'a,b, GLOBOCAN 2024 kidney cancer estimates (C64). Bars show sex-specific counts and age-specific rates. Lines represent both sexes. c, Male and female contributions to the global total at ages 65 years and older. d, Cross-source contrasts compare GLOBOCAN 2024 with GBD 2023, relative to GBD 2023. They do not measure change over one year.',
 'a,b, Deaths and disability-adjusted life years (DALYs) attributable to kidney dysfunction in GBD 2023. Bars show sex-specific values and lines show both sexes. c, Cause shares within each age group. d, All ages are shown only as a comparator. The older population is a subset of the all-age population.')[P],'年龄、性别与全球构成')
}
