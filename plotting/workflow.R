# S1. Study-specific data provenance, analytic paths and projection definitions.
# Source core.R, call setup(1), setup(2) or setup(3) and then render(t0()).
t0=function(){
  p=P
  n=nrow(country)
  nh=sum(is.finite(country$hdi))
  bench=tb('TableS2')
  winner=bench$model[which.min(bench$composite_score)]
  series=unique(bench$n_series)
  stopifnot(n==c(204,186,204)[p],nh==c(191,176,191)[p],
            length(unique(country$iso3))==n,identical(winner,mod),
            nrow(bench)==5,length(series)==1,series==c(6,6,9)[p],
            setequal(tb('TableS5')$origin,c(2014,2016,2018)),
            setequal(histdata$year,1990:2023))
  if(p==1){
    nw=sum(is.finite(country$nephrologist_pmp))
    na=sum(complete.cases(country[,c('nephrologist_pmp','hdi')]))
    adj=tb('TableS9')
    nc=unique(adj$n[adj$predictor=='hd_centers_pmp'])
    stopifnot(nw==148,na==145,nc==148,length(unique(tb('Risk')$risk))==7)
  }else if(p==2){
    stopifnot(nrow(tb('TableS9'))==10,length(unique(tb('Risk')$risk))==3)
  }else{
    nu=sum(is.finite(country$uhc_sci))
    nb=sum(complete.cases(country[,c('hdi','uhc_sci')]))
    stopifnot(nu==195,nb==191)
  }
  # Three aligned columns link each source to its own analysis and output.
  rows=switch(p,
   list(
    c('GBD 2023, chronic kidney disease',paste(n,'countries and territories'),'6 WHO regions and 21 GBD regions',
      'Separate five CKD causes','Type 1 and type 2 diabetes, hypertension,','glomerulonephritis and other causes',
      'Burden in 2023','Prevalence, deaths and DALYs by sex,','age group, location and cause'),
    c('ISN-GKHA 2023 and UNDP',sprintf('Nephrologist density in %d locations',nw),sprintf('Human Development Index (HDI) in %d',nh),
      'Link national indicators','Adjust rank correlations for HDI using','locations with complete data for each test',
      'Mortality and mortality-to-prevalence ratio',sprintf('Nephrologist density, n = %d',na),sprintf('Haemodialysis centre density, n = %d',nc)),
    c('GBD 2023 risk estimates','Seven metabolic, dietary and','environmental exposures',
      'Assess each exposure separately','Track deaths and DALYs globally, in six','WHO regions and in China, India and the USA',
      'Risk-specific rates and trends','Estimate annual changes only for series','with positive rates throughout the period'),
    c('GBD trends, 2000–2023','Prevalent cases and deaths among','adults aged 65 years and older',
      'Estimate rate and count changes','Fit log-linear trends to standardised rates','and apply Das Gupta decomposition to counts',
      'Annual rate trends and changes in counts','Separate population growth, changes in age','structure and changes in age-specific rates')),
   list(
    c('GLOBOCAN 2024, ICD-10 C64',paste(n,'countries and territories'),'6 WHO regions and 21 geographic regions',
      'Recover five age groups','Subtract successive cumulative counts','and check the sum against the 65+ total',
      'Burden in 2024','Incidence, mortality and mortality-to-incidence','ratio (MIR) by sex and location'),
    c('GLOBOCAN 2024 and UNDP',sprintf('Human Development Index (HDI) in %d',nh),sprintf('of %d countries and territories',n),
      'Compare national estimates','Calculate Spearman rank correlations','and fit smooth curves across HDI values',
      'Associations with development','Compare incidence, mortality and MIR','across four HDI groups'),
    c('GBD 2023 and GLOBOCAN 2024','GBD covers 204 countries and territories','and uses C64–C65 for mortality modelling',
      'Compare the two baselines','Global estimates, six WHO regions, China,','India and the USA',
      'Relative differences in counts','Use GBD 2023 as the denominator for','new cases and deaths in each comparison'),
    c('GBD trends, 2000–2023','New cases, deaths and burden attributable','to three risk factors',
      'Estimate rate and count changes','Fit log-linear trends to standardised rates','and decompose new cases and deaths',
      'Annual rate trends and changes in counts','Separate population growth, changes in age','structure and changes in age-specific rates')),
   list(
    c('GBD 2023, kidney dysfunction',paste(n,'countries and territories'),'6 WHO regions and 21 GBD regions',
      'Use the GBD all-cause total','Extract attributable deaths and DALYs for','all ages and for adults aged 65 years and older',
      'Burden in 2023','Report both age groups separately and','calculate the share at ages 65 and older'),
    c('GBD cause-specific attribution','Direct chronic kidney disease (CKD)','and attributable cardiovascular disease (CVD)',
      'Distinguish cardiovascular outcomes','Ischaemic heart disease, stroke and','lower extremity peripheral arterial disease',
      'Cardiovascular contribution','CVD share of attributable deaths and ratio','of CVD to CKD mortality rates'),
    c('UNDP and WHO, 2023',sprintf('Human Development Index (HDI) in %d',nh),sprintf('UHC service coverage index in %d',nu),
      'Link national indicators',sprintf('Retain %d locations with both indices',nb),'for Spearman rank correlations',
      'Associations with mortality','Assess each index separately and compare','median mortality rates across HDI groups'),
    c('GBD trends, 2000–2023','Total attributable deaths, direct CKD','deaths and attributable CVD deaths',
      'Estimate rate and count changes','Fit log-linear trends to standardised rates','and apply Das Gupta decomposition to counts',
      'Annual rate trends and changes in counts','Separate population growth, changes in age','structure and changes in age-specific rates')))
  endpt=c('Prevalent CKD cases and deaths','New kidney cancers and deaths','Total, direct CKD and attributable CVD deaths')[p]
  from=c('GBD 2023','GLOBOCAN 2024','GBD 2023')[p]
  forecasts=list(
    c('Historical trends from GBD',sprintf('Fit five models to %d global series',series),'using estimates from 1990–2018',
      'Validate against 2019–2023',sprintf('Check %s at three rolling origins and',winner),'refit to the full series from 1990–2023',
      paste(winner,'projection for 2050'),endpt,'with 95% prediction intervals'),
    c('Demographic change',paste(from,'rates by age and sex'),'held constant through 2050',
      'Apply UN population projections','Use the medium variant of World Population','Prospects 2024 by age and sex',
      'Fixed-rate projection for 2050',endpt,'under projected population change'))
  study=c('Chronic kidney disease (CKD)','Kidney cancer','Kidney dysfunction')[p]
  desc=c('Five causes of CKD','Incidence and mortality','Renal and cardiovascular deaths')[p]
  note=c('Sensitivity analyses repeat the forecasts without 2019–2021 and compare first-differenced ARIMA with a generalised additive model.',
         'The two projections start from different sources and years. The trend sensitivity analysis excludes 2019–2021.',
         'The total and individual causes are forecast independently. Adding the projected CKD and CVD counts may give a different total.')[p]
  highlight=c('#E4F3EF','#E7F0F8','#F0EBF6')[p]
  cap=c(
    'b, The Global Burden of Disease Study (GBD) supplies cause and risk estimates for chronic kidney disease (CKD). The International Society of Nephrology Global Kidney Health Atlas (ISN-GKHA) supplies workforce and centre densities. Counts of locations with complete data vary by indicator. The mortality-to-prevalence ratio divides the standardised mortality rate by the standardised prevalence rate. Risk estimates can overlap.',
    'b, GLOBOCAN 2024 covers kidney cancer coded C64. The Global Burden of Disease Study (GBD) uses C64–C65 in mortality modelling. Cross-source differences reflect both definition and baseline year. They cannot establish annual change. The mortality-to-incidence ratio divides the standardised mortality rate by the standardised incidence rate. The three GBD risk factors are high body mass index, smoking and occupational trichloroethylene exposure.',
    'b, All-cause totals come directly from the kidney dysfunction risk records in the Global Burden of Disease Study (GBD). Cardiovascular deaths are weighted by the attributable fraction for each outcome. The all-age population includes the older group. The World Health Organization reports a service coverage index for universal health coverage (UHC). Of 195 locations with this index, 191 also had HDI data.')[p]
  legend=paste('a, The five age groups share a truncated Segi–Doll standard with weights summing to 7,000. Estimates are stratified by sex. The oldest group pools three GBD age bands.',
     cap,
     'National associations are ecological. Das Gupta decomposition partitions changes in counts from 2000 to 2023.',
     c('DALYs are disability-adjusted life years.','','DALYs are disability-adjusted life years.')[p],
     'c, Each outcome contributes three global series for males, females and both sexes. After hold-out testing, the leading model underwent five-year checks starting in 2014, 2016 and 2018.',
     if(p==2)'GAM denotes a generalised additive model. The demographic scenario uses GLOBOCAN rates.' else 'ARIMA denotes an autoregressive integrated moving average model. Sensitivity analyses exclude 2019–2021 and compare constrained ARIMA with a generalised additive model.',
     'The demographic scenario applies fixed baseline rates to projected populations. UNDP provides national Human Development Index values.')
  spec('S1',c(81,176,113),c(1,1,2,2,1,2,3,1,2),
    c('Study population and age standardisation',
       c('CKD causes, kidney care resources and historical trends','Kidney cancer estimates from two sources','Deaths and disability attributable to kidney dysfunction')[p],
       'Parallel projections to 2050 for adults aged 65 years and older'),
    function(i,w,h){
      if(i==1){
        organ_seniors(1,19,52,52)
        if(p==3){
          organ_kidney(55,18,34,39)
          organ_heart(73,37,35,36)
        }else organ_kidney(56,19,52,52,tumour=(p==2))
        tx(116,24,study,6.95,theme,TRUE)
        tx(116,38,'Adults aged 65 years and older',6.6,ink,TRUE)
        tx(116,51,desc,6.35)
        tx(116,64,if(p==2)'GLOBOCAN 2024, GBD 1990–2023' else 'Global GBD series, 1990–2023',6.35,dimc)
        arr(234,44,248,44,theme)
        xx=seq(317,w-21,length.out=5)
        tx(262,21,'Segi–Doll world standard, 1966',6.8,theme,TRUE)
        boxx(259,29,w-259,15,highlight)
        tx(262,36,'Age (years)',6.3,ink,TRUE)
        mid(xx,36,c('65–69','70–74','75–79','80–84','85+'),6.45,ink,TRUE)
        tx(262,51,'Weight',6.3)
        mid(xx,51,c('3,000','2,000','1,000','500','500'),6.35)
        ln(259,59,w,59,faint)
        tx(262,69,'Report age-standardised rates per 100,000 adults aged 65 years and older.',6.25,dimc)
      }else{
        data0=if(i==2)rows else forecasts
        title0=if(i==2)c('Data source and scope','Analysis','Measures reported') else c('Scenario and inputs','Estimation','Projected counts')
        dx=(w-32)/3; x0=c(0,dx+16,2*dx+32)
        for(k in 1:3){
          xx=x0[k]
          boxx(xx,15,dx,14,highlight)
          tx(xx+5,22,title0[k],6.6,theme,TRUE)
          
        }
        for(j in seq_along(data0)){
          yy=39+(j-1)*36
          z=data0[[j]]
          for(k in 1:3){
            xx=x0[k]
            for(r in 1:3){
              lab=z[(k-1)*3+r]
              size=if(r==1)6.55 else 6.25
              g=textGrob(lab,gp=gpar(fontsize=size,fontfamily='Arial',fontface=if(r==1)'bold' else 'plain'))
              m=convertWidth(grobWidth(g),'inches',valueOnly=TRUE)*72
              if(m>dx-8)size=size*(dx-8)/m
              stopifnot(size>=5.7)
              tx(xx+5,yy+(r-1)*9.7,lab,size,if(r==1)ink else dimc,r==1)
            }
            if(k<3)arr(xx+dx+2,yy+9.7,xx+dx+14,yy+9.7,theme)
          }
          ln(0,yy+27,w,yy+27,faint,.45)
        }
        if(i==3)tx(5,108,note,6.2,dimc)
      }
    },c('Study design for chronic kidney disease in older adults','Study design for kidney cancer in older adults','Study design for cardiovascular and renal burden attributable to kidney dysfunction')[p],
    gsub('  +',' ',legend),'研究设计与双情景预测流程')
}

