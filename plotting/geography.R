# Geographic comparisons, figure 3. Source and call t3() after setup().
t3=function(){
 d=country
 stopifnot(!anyDuplicated(d$iso3), nrow(d)==c(204,186,204)[P])
 world=readRDS('data/world.rds')
 iso=vapply(world,function(z)z$iso3,character(1))
 area_id=match(iso,d$iso3)
 missing_shape=setdiff(d$iso3,iso)
 stopifnot(if(P==2) !length(missing_shape) else setequal(missing_shape,c('TKL','TUV')))
 # Equal Earth projection for the split polygons. Preserve the aspect ratio.
 lon=unlist(lapply(world,function(z)z$x),use.names=FALSE)*pi/180
 lat=unlist(lapply(world,function(z)z$y),use.names=FALSE)*pi/180
 lengths0=vapply(world,function(z)length(z$x),integer(1))
 a=asin(sqrt(3)/2*sin(lat))
 xx=2*sqrt(3)*lon*cos(a)/(3*(1.340264-3*.081106*a^2+7*.000893*a^6+9*.003796*a^8))
 yy=a*(1.340264-.081106*a^2+.000893*a^6+.003796*a^8)
 unavailable='#D4D9DD'
 ramp=c('#FDF1C3','#AEDFD1','#51ADA9','#207D94','#22517F','#1A2856')
 colour=grDevices::colorRampPalette(ramp,space='Lab')(256)
 if(P==1){
  headings=c('Age-standardized CKD prevalence','Age-standardized CKD mortality',
             'Leading cause of prevalent CKD','Leading cause of CKD deaths')
  values=list(d$asr_65plus_Prevalence,d$asr_65plus_Deaths,
              d$leading_prevalence_etiology,d$leading_death_etiology)
  ticks=list(seq(15000,65000,10000),c(0,100,225,400,625,900))
  sqrt_axis=c(FALSE,TRUE)
  units0=c('Cases per 100,000','Deaths per 100,000','Highest age-standardized prevalence','Highest age-standardized mortality')
  stopifnot(all(values[[3]]==causes[5]),all(values[[4]] %in% causes))
 }else if(P==2){
  headings=c('Age-standardized kidney cancer incidence','Age-standardized kidney cancer mortality',
             'Mortality-to-incidence ratio','Ten countries with the most new cases')
  values=list(d$asir,d$asmr,d$MIR,d$cases_inc)
  ticks=list(c(0,10,25,50,90),c(0,5,10,20,40),seq(0,1,.25))
  sqrt_axis=c(TRUE,TRUE,FALSE)
  units0=c('New cases per 100,000','Deaths per 100,000','Mortality rate / incidence rate','New cases')
  stopifnot(all(is.na(d$MIR)==(d$asir==0)),sum(is.na(d$MIR))==13L,
            all(abs(d$MIR-d$asmr/d$asir)<1e-7,na.rm=TRUE))
 }else{
  headings=c('Mortality attributable to kidney dysfunction','DALYs attributable to kidney dysfunction',
             'Cardiovascular share of attributable deaths','Ten countries with the most attributable deaths')
  values=list(d[['asr_65plus_All causes_Deaths']],d[['asr_65plus_All causes_DALYs']],
              d$CVD_share_deaths_pct,d[['total_cases_All causes_Deaths']])
  ticks=list(c(0,200,500,1000,1700),c(0,2000,8000,18000,32000),seq(20,100,20))
  sqrt_axis=c(TRUE,TRUE,FALSE)
  units0=c('Age-standardized deaths per 100,000','Age-standardized DALYs per 100,000','Share of attributable deaths (%)','Deaths')
  stopifnot(all(abs(values[[3]]-100*d[['total_cases_Attributable CVD_Deaths']]/values[[4]])<1e-7))
 }
 geo_draw=function(i,w,h){
  v=values[[i]]
  note=paste0(c('GBD','GLOBOCAN','GBD')[P],' ',baseyr,'  |  Ages 65+')
  tx(1,17,units0[i],6.2,dimc)
  rt(w-1,17,note,6.05,dimc)
  if(i==4 && P!=1){
   # The full country table, including unplottable territories, defines rank.
   stopifnot(all(is.finite(v)))
   o=head(order(-v,d$iso3),10)
   labels=d[[1]][o]
   labels[d$iso3[o]=='USA']='United States'
   labels[d$iso3[o]=='RUS']='Russia'
   labels[d$iso3[o]=='FRA']='Metropolitan France'
   xmax=if(P==2) 40000 else 600000
   breaks=if(P==2) seq(0,40000,10000) else seq(0,600000,150000)
   left=65
   right=w-34
   fx=function(t)left+(right-left)*t/xmax
   y=seq(32,h-32,length.out=10)
   ln(fx(breaks),25,fx(breaks),h-25,faint,.4)
   rt(left-4,y,labels,6.3)
   boxx(rep(left,10),y-3.65,fx(v[o])-left,7.3,theme)
   rt(w-1,y,mark(v[o]),6.25,ink)
   ln(left,h-25,right,h-25,dimc,.45)
   mid(fx(breaks),h-17,mark(breaks/1000),6)
   mid((left+right)/2,h-6,paste0(units0[i],' (thousands)'),6.15)
   return(invisible(NULL))
  }
  # A single polygon layer for all countries. Neutral land also covers
  # boundaries without study data and undefined ratios.
  continuous=i<=length(ticks)
  if(continuous){
   br=ticks[[i]]
   stopifnot(all(v>=min(br) & v<=max(br),na.rm=TRUE))
   fun=if(sqrt_axis[[i]])sqrt else identity
   z=function(t)(fun(t)-fun(min(br)))/diff(range(fun(br)))
   fills=colour[1L+round(255*z(v))]
  }else fills=cc[match(v,causes)]
  fills=fills[area_id]
  fills[is.na(fills)]=unavailable
  s=min((w-2)/diff(range(xx)),(h-58)/diff(range(yy)))
  xp=w/2+(xx-mean(range(xx)))*s
  yp=(h-8)/2-(yy-mean(range(yy)))*s
  grid.polygon(x=xp,y=yp,id.lengths=lengths0,default.units='native',
               gp=gpar(fill=fills,col=white,lwd=.29,linejoin='round'))
  if(continuous){
   x0=12; width0=167; yy0=h-24
   n=128L
   boxx(x0+(0:(n-1L))*width0/n,yy0,width0/n+.09,6.2,
        colour[round(seq(1,256,length.out=n))])
   tpos=x0+width0*z(br)
   ln(tpos,yy0+6.2,tpos,yy0+8.4,dimc,.43)
   labs=if(P==2 && i==3)mark(br,2) else mark(br)
   mid(tpos,yy0+14,labs,5.9)
   key(197,yy0+3.2,unavailable,'No estimate',2,6)
   if(P==2 && i==3) tx(194,yy0+14,'173/186 mapped',5.95,dimc)
   else tx(194,yy0+14,if(P==2)'186 mapped' else '202/204 mapped',5.95,dimc)
  }else if(i==3){
   key(5,h-21,cc[5],'Other / unspecified CKD in all 204 locations',2,6.15)
   key(197,h-21,unavailable,'No estimate',2,6)
   tx(2,h-8,'Boundaries unavailable for Tokelau and Tuvalu.',6,dimc)
  }else{
   lab=c('Hypertension','Type 2 diabetes','Glomerulonephritis','Type 1 diabetes','Other / unspecified')
   counts=tabulate(match(v,causes),nbins=length(causes))
   sel=c(1,2,5,3)
   stopifnot(sum(counts[sel])==length(v))
   for(j in seq_along(sel)){
    k=sel[j]
    key(c(5,94,5,94)[j],h-c(21,21,8,8)[j],cc[k],
        paste0(lab[k],' (',counts[k],')'),2,6.05)
   }
   key(197,h-21,unavailable,'No estimate',2,6)
  }
 }
 title0=c('Geographic variation in CKD prevalence, mortality and leading causes',
          'Kidney cancer rates and numbers of new cases across countries',
          'Geographic variation in the burden attributable to kidney dysfunction')[P]
 legend0=c(
  'GBD 2023 estimates for adults aged 65 years and older, both sexes combined. a,b, Age-standardized rates of CKD prevalence and mortality per 100,000. Mortality uses a square-root colour scale. c,d, The CKD cause with the highest age-standardized prevalence and mortality rate, respectively. Counts in parentheses include all 204 countries and territories. Other or unspecified CKD was the largest prevalence category throughout. Maps show 202 locations because the base map lacks Tokelau and Tuvalu.',
  'GLOBOCAN 2024 estimates for adults aged 65 years and older, both sexes combined. a,b, Age-standardized incidence and mortality rates per 100,000 use square-root colour scales. c, Age-standardized mortality divided by age-standardized incidence is defined for 173 of 186 locations. Thirteen with zero incidence appear in grey. This ratio does not estimate survival. d, Countries ranked by estimated new cases. The axis uses thousands and the labels give counts.',
  'GBD 2023 estimates for adults aged 65 years and older, both sexes combined. a,b, Age-standardized rates of deaths and disability-adjusted life years (DALYs) attributable to kidney dysfunction per 100,000 use square-root colour scales. c, The percentage of all deaths attributable to kidney dysfunction accounted for by cardiovascular disease. The base map covers 202 of 204 locations and lacks Tokelau and Tuvalu. d, Countries ranked by estimated attributable deaths across all 204 locations. The axis uses thousands and the labels give rounded counts.'
 )[P]
 legend0=paste(legend0,'Grey indicates unavailable estimates. Maps use the Equal Earth projection and Natural Earth boundaries at 1:50 million from the maps package (v3.4.0).')
 spec('Fig3',c(166,166),c(1,1,1,1,2,1,2,1,1,2,2,1),headings,geo_draw,title0,legend0,'国家和地区负担分布')
}

