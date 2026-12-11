

survweights <- read_csv('data/raw_data/AS Data_Probability.csv')


wide_dataset <- read_csv("data/generated_data/wide_dataset.csv")%>% 
      rename(RecordID=`Record ID`,
               Age=`Calculated age based on DOB.`,
               Village=`Village of Residence`,
             #Date.of.birth=`Date of birth`
             ) %>%
      mutate(Seropositive = as.numeric(`Final Test Result`=="P"),
             sexf = as.numeric(Sex=="Female"),
             cluster=as.numeric(as.factor(School))
             ) %>%
      left_join(survweights,by='RecordID')
     

long_dataset <- read_csv("data/generated_data/long_dataset.csv")


analysis_set <- list()

### dataset 1: everyone lived in AS all the time

analysis_set[["everyone"]] <- long_dataset %>%
      select(RecordID=`Record ID`, Latter_location_group,year) %>%
      mutate(Latter_location_group="American Samoa") %>%
      arrange(RecordID,year)%>%
      mutate(year=paste0("res_",year))%>%
      spread(year,Latter_location_group) %>%
      right_join(wide_dataset)


### dataset 2: only use data from people who lived in AS all the time

analysis_set[["lifelong"]]<- long_dataset %>%
      select(RecordID=`Record ID`, Latter_location_group,year) %>%
      arrange(RecordID,year)%>%
      mutate(year=paste0("res_",year))%>%
      spread(year,Latter_location_group) %>%
      right_join(wide_dataset) #%>%
      #filter(`5. My child has been a resident of American Samoa`=="All his/her life")

analysis_set[["lifelong"]]$lifelong = 
  as.numeric(apply(analysis_set[["lifelong"]],1,function(x) sum(!is.na(x[paste0('res_',2007:2023)]) & x[paste0('res_',2007:2023)] != "American Samoa")==0))

### dataset 3: use the former location

analysis_set[["former"]] <-long_dataset %>% select(RecordID=`Record ID`, Former_location_group,year) %>%
      arrange(RecordID,year)%>%
      mutate(year=paste0("res_",year))%>%
      spread(year,Former_location_group) %>%
      right_join(wide_dataset)

### dataset 4: use the latter location

analysis_set[["latter"]]<-long_dataset %>% select(RecordID=`Record ID`, Latter_location_group,year) %>%
      arrange(RecordID,year)%>%
      mutate(year=paste0("res_",year))%>%
      spread(year,Latter_location_group) %>%
      right_join(wide_dataset)



#make the categories proper for each of the correct numbers
for(name in names(analysis_set)){
      

      analysis_set[[name]] <- analysis_set[[name]] %>% 
            mutate(across(res_2007:res_2023,.names="end{.col}",
                          .fns=~case_when(
                                is.na(.x) ~ -1,
                                .x=="Non-endemic" ~ 0,
                                .x=="Pacific Islands" ~ 1,
                                .x=="American Samoa" ~ 2
                                
                          ))) 
                         
      
      
}





