library(tidyverse)
library(bhr)
setwd("~/Documents/postdoc_program/SNV_brain")
# https://github.com/ajaynadig/bhr/wiki/Running-BHR 

## significant gene as fixed effects: based on SKATO
all.sig_genes<-read.csv("output/SNV_totalSA_sig-Genes_pLof_Missense_June24-2025.csv")
pLof_sig_genes<- all.sig_genes%>% filter(snv_type=="pLof")%>%.$Gene; pLof_sig_genes
missense_sig_genes<- all.sig_genes%>% filter(snv_type=="missense")%>%.$Gene; missense_sig_genes

###### single SNV results: ###
load("data/single-SNV-pLof_totalSA_stats_55K_June-2025.RData")# pLof SNV sumstats
load("data/single-SNV-Missense_totalSA_stats_55K_June-2025.RData")# missense
load("data/single-SNV-synonymous_totalSA_stats_55K_June-2025.RData")# synonymous sumstats
N_sample=54773  ## sample size
head(pLof.SNV.totalsa.gene) 
#
#### make the summary stats into BHR input format:
## some SNVs were mapped to different genes,
# which will bias the heritability (probably via creating linkage between genes)
# thus, here only keep one SNV-gene, and remove the others
pLof.SNV.gene<-pLof.SNV.totalsa.gene %>% select(SNV, Gene)%>% distinct()
pLof.SNV.gene.nondup<- pLof.SNV.gene[!duplicated(pLof.SNV.gene$SNV),]
#
pLof.totalsa.sumstats<- pLof.SNV.totalsa.gene%>% select(-Gene)%>% distinct()%>%
  left_join(pLof.SNV.gene.nondup, by="SNV")%>%
  separate(col="SNV", into = c("chromosome", "gene_position", "alt","snv_type"), remove = F)%>%
  mutate(N= N_sample, 
         gene=Gene,
         AF= nCarrier/N_sample,
         beta= estimate, 
         phenotype_key= "totalSA")%>%
  select(gene, AF, beta, gene_position, chromosome, N, phenotype_key, SNV, snv_type)%>%
  filter(AF<=0.001)# only rare variant <= 0.1%, 55 SNV

## missense
missense.SNV.gene<-missense.SNV.totalsa.gene %>% select(SNV, Gene)%>% distinct()
missense.SNV.gene.nondup<- missense.SNV.gene[!duplicated(missense.SNV.gene$SNV),]
#
missense.totalsa.sumstats<- missense.SNV.totalsa.gene%>% select(-Gene)%>% distinct()%>%
  left_join(missense.SNV.gene.nondup, by="SNV")%>%
  separate(col="SNV", into = c("chromosome", "gene_position", "alt"), remove = F)%>%
  mutate(N= N_sample, 
         gene=Gene,
         AF= nCarrier/N_sample,
         beta= estimate, 
         phenotype_key= "totalSA")%>%
  select(gene, AF, beta, gene_position, chromosome, N, phenotype_key, SNV)%>%
  filter(AF<=0.001)# only rare variant <= 0.1%, 146 SNV

## synonymous 
synonymous.SNV.gene<-synonymous.SNV.totalsa.gene %>% select(SNV, Gene)%>% distinct()
synonymous.SNV.gene.nondup<- synonymous.SNV.gene[!duplicated(synonymous.SNV.gene$SNV),]
#
synonymous.totalsa.sumstats<- synonymous.SNV.totalsa.gene%>% select(-Gene)%>% distinct()%>%
  left_join(synonymous.SNV.gene.nondup, by="SNV")%>%
  separate(col="SNV", into = c("chromosome", "gene_position", "alt"), remove = F)%>%
  mutate(N= N_sample, 
         gene=Gene,
         AF= nCarrier/N_sample,
         beta= estimate, 
         phenotype_key= "totalSA")%>%
  select(gene, AF, beta, gene_position, chromosome, N, phenotype_key, SNV)%>%
  filter(AF<=0.001)# only rare variant <= 0.1%, no SNV

### calculate total heritability for pLof, missense and synonymous# 
#require baseline model which includes constraint annotations
load("data/BHR_baseline_loeuf_gnomad4_March06-2025.RData")
head(baseline_louef)
#As seen in example, we avoid colinearity by omitting a single baseline annotation from the regression.
baseline_model<- baseline_louef[1:(ncol(baseline_louef)-1)]
intersect(baseline_model$gene, pLof_sig_genes)

### synonymous: 
totalsa_synonymous_bhr<- BHR(trait1_sumstats = synonymous.totalsa.sumstats,
                             annotations = list(baseline_model), #baseline model including constraint annotations
                             mode = "univariate")
totalsa_synonymous_bhr$mixed_model$heritabilities# h2= -0.0009121059, se=0.0029287511

## missense 
totalsa_missense_bhr<- BHR(trait1_sumstats = missense.totalsa.sumstats,
                           annotations = list(baseline_model), #baseline model including constraint annotations
                           mode = "univariate",
                           fixed_genes = missense_sig_genes)
totalsa_missense_bhr$mixed_model$heritabilities# h2= 0.018628605, se=0.004123565

### pLof 3 type combined as input:
totalsa_pLof_bhr<- BHR(trait1_sumstats =pLof.totalsa.sumstats,# rbind(totalsa.sumstats.stop, totalsa.sumstats.frameshift),#totalsa.sumstats,
                       annotations = list(baseline_model), #baseline model including constraint annotations
                       mode = "univariate",
                       fixed_genes = pLof_sig_genes )
totalsa_pLof_bhr$mixed_model$heritabilities#0.019809750,  se= 0.004403946, z=4.498182

## plof combined +missense
totalsa_alof_bhr<-BHR(mode = "aggregate", 
                      ss_list = list(pLof.totalsa.sumstats, missense.totalsa.sumstats),
                      trait_list = list("totalSA"),
                      fixed_genes = unique(all.sig_genes$Gene),
                      annotations = list(baseline_model))
totalsa_alof_bhr$aggregated_mixed_model_h2 #0.03867171
totalsa_alof_bhr$aggregated_mixed_model_h2se # 0.006228662
(totalsa_alof_bhr$aggregated_mixed_model_h2)/totalsa_alof_agg_bhr$aggregated_mixed_model_h2se #4.688244


