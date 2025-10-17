
# Sept04-2025
library(tidyverse)
library(disgenet2r)
setwd("/Users/zhijieliao/SNV_brain")

api_key <- "your api key"
Sys.setenv(DISGENET_API_KEY= api_key)

#
# https://disgenet2r-medbio-e8c7d57bc0ba433de7ffbbcf2ae597ac42301b1c66845.gitlab.io
######### retreive id of disease ### note: use short name to lower searching time
disease_namelist<- c("autism",
                     "ADHD",
                     "schizophrenia",
                     "bipolar",
                     "Major Depressive Disorder",
                     "alzheimer",
                     "parkinson",
                     "insomnia",
                     "intellectual"
                     )

# Search for diseases related to disease names
search.id<- tibble()
for (ds in disease_namelist) {
  ds_search <-  get_umls_from_vocabulary(disease  = ds,  vocabulary = "NAME" ,  limit =5)
  search.id<- rbind(search.id, ds_search @qresult )
}
search.id
ds_search <-  get_umls_from_vocabulary(disease  = "Insomnia",  vocabulary = "NAME" ,  limit =20)
ds_search @qresult

### manually select the disease ID from search ID results ######
### manually select the disease ID from search ID results ###
diseaseID_list<- c("C1510586",
                   "C1263846",
                   "C0036341",
                   "C0005586",
                   "C1269683",
                   "C0002395",
                   "C0030567",
                   "C3714756" #Intellectual Disability
                   )

####
raw.disease2gene<- tibble()
for (dsID in diseaseID_list) {
  print(dsID)
  res <- disease2gene(disease = paste("UMLS_", dsID , sep = ""),
                      database = "CURATED",
                      score = c(0.3, 1) )
  raw.disease2gene<- rbind(raw.disease2gene,  res@qresult)
}

####
clean.disease2gene<- raw.disease2gene%>% 
  dplyr::select(disease_name, diseaseUMLSCUI, gene_symbol, geneid, ensemblid,score)%>% distinct()

head(clean.disease2gene)
table(clean.disease2gene$disease_name)

## save
save(clean.disease2gene, 
     file = "data/DisGenet_brainDisease2gene_Aug29-2025.RData")

