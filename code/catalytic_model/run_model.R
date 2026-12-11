## Input data
#
## Serosurvey data
## One line per individual
## Analysis code assumes the following variables:
## yob - the year that the child was born
## birth_month - the month that the child was born (1-12)
## Wgt - survey weight = inverse probability of being selected based on census data
## result_final_no_indt = seropositivity (0/1)
## islandcode = numerical code representing island of residence 
## endres_XXXX where XXXX are years from the earliest birth year in the sample population to the year of the serosurvey
## Values for endres_XXXX are: -1 for years before the child was born; 0 for non-endemic; 1 for endemic outside as; 2 for as
## Note in residence history we do not track the island within as, as this was not provided for all individuals
## covariates: covariates of interest e.g. sex, race. Should be coded as 0/1 for binary, and as dummy variables for categorical (e.g. racewhite, raceblack, raceother)

## Case data and population data

## This case data is derived from a line list of case data with age and year
## The input to the model is a matrix with number of columns equal to the time space of the case data (in this case, 2010-2022) 
## and number of rows equal to the number of age groups considered (in this case, 10 age groups)
## Each entry of case_data is the number of cases in that year and age group

## The population data (pop_data) is a matrix of the same dimension, with the total population of as in each age group and year as each entry
## We assume population is constant over time
## Also require the fraction of the total population that is in each island (i.e. Thomas/John vs Croix)
## We have to assume the age distribution is the same in each island for lack of any data

rm(list=ls())

# setwd("code/catalytic_model/")

source("code/catalytic_model/load_libraries.R")
source("code/catalytic_model/load_case_data.R")
source("code/catalytic_model/load_census_data.R")
source("code/catalytic_model/set_parameters.R")
source("code/catalytic_model/load_serosurvey_data.R")

options(mc.cores = parallel::detectCores()) # checks number of cores without having later to specify the cores argument
rstan_options(auto_write = TRUE) # extended packages to use stan


#### lets try the added frailty model
model_FRAILTYcode = stanc(file="code/catalytic_model/AS_dengue_catalytic_schoolFOI_0930.stan")
compiled_FRAILTYmodel = stan_model(stanc_ret = model_FRAILTYcode)

#run the for each population model
vary_reprateratio = 1
fixed_reprateratio = 0

## First year of annual FOI to estimate - before this we assume constant FOI
firstyear_annualfoi = 2007

foi_sd = logitnorm::twCoefLogitnorm(foi_init(77, median(case_data_indiv$age,na.rm=T), incidence), yearly_foi_sd)[2]

for(pop in names(analysis_set)[c(1,3)]){

      this_dataset <- analysis_set[[pop]]
      
      as_denguemod = run_FRAILTYregression_model_case_ss(compiled_FRAILTYmodel,
                                                         serosurv_data=this_dataset, #serosurv_data,
                                                         case_data,
                                                         pop_data,
                                                         lr_bound,
                                                         ur_bound,
                                                         svyweights=1,
                                                         c(),
                                                         c(),
                                                         n_serotypes,
                                                         runmod=T,
                                                         glue::glue('_case2016to2022_{pop}_{Sys.Date()}_{vary_reprateratio}_{fixed_reprateratio}_{firstyear_annualfoi}_{foi_sd}'),
                                                         number_of_chains = 4,
                                                         foi_sd = foi_sd,
                                                         vary_reprateratio = vary_reprateratio,
                                                         fixed_reprateratio = fixed_reprateratio,
                                                         firstyear_annualfoi = firstyear_annualfoi
                                                         )

      
      lastyear_annualfoi=2023
      serosurv_year=2023
      firstyear_toreport=firstyear_annualfoi
      
      this_object <- list(
            population = pop,
            dataset= this_dataset,
            fit= as_denguemod,
            p1 = seroprev_fitgraph(this_dataset,as_denguemod),
            p2 = year_fitgraph(as_denguemod),
            p3 = agegroup_fitgraph(as_denguemod),
            foi_table = make_foi_table(as_denguemod,lastyear_annualfoi,firstyear_annualfoi,serosurv_year,firstyear_toreport)
            
      )
      
      this_object[["combined_plot"]] <- cowplot::plot_grid(this_object$p1,
                                                           cowplot::plot_grid(this_object$p2,this_object$p3),
                                                           ncol=1
                                                           )
      

      write_rds(this_object,file = 
                  glue::glue('output/model_fits/{format(Sys.time(), "%Y%m%d")}_{hour(Sys.time())}{minute(Sys.time())}_{pop}_{vary_reprateratio}_{fixed_reprateratio}_{firstyear_annualfoi}_{foi_sd}.rds'))
            

}

## Serosurvey only
model_FRAILTYcode = stanc(file="code/catalytic_model/AS_dengue_catalytic_schoolFOI_ssonly_0930.stan")
compiled_FRAILTYmodel = stan_model(stanc_ret = model_FRAILTYcode)

this_dataset <- analysis_set[["former"]]

as_denguemod = run_FRAILTYregression_model_ss(compiled_FRAILTYmodel,
                                              serosurv_data=this_dataset, #serosurv_data,
                                              svyweights=1,
                                              c(),
                                              c(),
                                              n_serotypes,
                                              runmod=T,
                                              glue::glue('_ssonly_{pop}_{Sys.Date()}_{foi_sd}'),
                                              number_of_chains = 4,
                                              foi_sd = foi_sd
)

lastyear_annualfoi=2023
serosurv_year=2023
firstyear_toreport=firstyear_annualfoi

this_object <- list(
  population = pop,
  dataset= this_dataset,
  fit= as_denguemod,
  p1 = seroprev_fitgraph_ssonly(this_dataset,as_denguemod),
  foi_table = make_foi_table_ssonly(as_denguemod,serosurv_year)
  
)

write_rds(this_object,file = 
            glue::glue('output/model_fits/ssonly_{format(Sys.time(), "%Y%m%d")}_{hour(Sys.time())}{minute(Sys.time())}_{pop}_{foi_sd}.rds'))





######### combine 2017 and 2018 into one year----
## assume that 2017 never happened
#however, we want to maintain 2023 as the year of the serosurvey
#so increase the year of birth of everyone by 1
#and increase the year of residency for everyone before 2018

#case data
combo_case_data <- case_data[,-2]
combo_case_data[,2] <- case_data[,2] + combo_case_data[,2]

colnames(combo_case_data) <- 2017:2023


#serosurvey data

combo_former_sero <- analysis_set$former %>%
      select(-endres_2017,-res_2017) %>%
      mutate(yob=yob+1)


colnames(combo_former_sero)[2:11] <- paste0("res_",2008:2017)
colnames(combo_former_sero)[33:42] <- paste0("endres_",2008:2017)

T_case <- 7
T_lambda <- 16
as_denguemod = run_FRAILTYregression_model_case_ss(compiled_FRAILTYmodel,
                                                   serosurv_data=combo_former_sero, #modified serosurv_data,
                                                   combo_case_data, #modified case data
                                                   pop_data[,-1], ## modified pop data
                                                   lr_bound,
                                                   ur_bound,
                                                   svyweights=1,
                                                   c(),
                                                   c(),
                                                   maternal_immunity,#T_lambda,
                                                   n_serotypes,T,glue::glue('_case2016to2022_former_combo1718_{Sys.Date()}'),
                                                   number_of_chains = 4,
                                                    combine_17_18=TRUE

)



write_rds(as_denguemod,file = glue::glue('output/model_fits/{format(Sys.time(), "%Y%m%d")}_{hour(Sys.time())}{minute(Sys.time())}_former_combo1718.rds'))

model_FRAILTYcode_old = stanc(file="code/catalytic_model/AS_dengue_catalytic_schoolFOI_0513.stan")
compiled_FRAILTYmodel_old = stan_model(stanc_ret = model_FRAILTYcode_old)


as_denguemod_old = run_FRAILTYregression_model_case_ss_old(compiled_FRAILTYmodel_old,
                                                   serosurv_data=this_dataset, #serosurv_data,
                                                   case_data,
                                                   pop_data,
                                                   lr_bound,
                                                   ur_bound,
                                                   svyweights=1,
                                                   c(),
                                                   c(),
                                                   n_serotypes,T,glue::glue('_case2016to2022_{pop}_{Sys.Date()}'),
                                                   number_of_chains = 4
)



