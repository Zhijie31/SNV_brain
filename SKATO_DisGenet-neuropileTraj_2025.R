### disease genes without Falling/Rising neuropile genes
## 
library(tidyverse)
library(SKAT)
library(readxl)
setwd("/Users/zhijieliao/SNV_brain")
### consider subjects in synonymous SNV as complete subjectlist of individual with genetic data
load("data/UKBB_synonymous_individual_wMRI_data_June16-2025.RData")
subjlist<-data.frame(sub_id=as.character(unique(snv.synonymous.perGenePerSubj$Ind_id)))

## genetic PCs
load("data/demograph_UKBB_55K_MRI-SNV-individual_June-2025.RData")
genetic_PCs<-demo.ukbb%>%mutate(sub_id=as.character(sub_id), 
                                ethnic= as.character(ethnic),
                                g_sex= as.character(g_sex),
                                age2= age^2)
colnames(genetic_PCs)
##surface area
### PC1, PC2 surface area  ##surface area
load("data/UKBB_57k_surfarea_wPCs_Oct22-2024.RData")
#colnames(ukbb.surfarea)
colnames(ukbb.surfarea.PCs)
totalSA<-ukbb.surfarea.PCs%>%select(sub_id, WhiteSurfArea, SA_PC1, SA_PC2)%>%
  inner_join(subjlist, ., by="sub_id")%>%#individual with genetic & MRI data
  left_join(genetic_PCs, by="sub_id")
colnames(totalSA)
head(totalSA)
nrow(totalSA)

###### load pLof data
load("data/UKBB_pLof_individual-wMRI_data_June16-2025.RData")#pLof
head(snv.pLof.perGenePerSubj)
load("data/UKBB_missense_individual-wMRI_data_June16-2025.RData")#missense
head(snv.missense.perGenePerSubj)
############# gene sets for test ######### ############# gene sets for test #########
############# gene sets for test ######### ############# gene sets for test #########
##
load("data/DisGenet_brainDisease2gene_Aug29-2025.RData")
head(clean.disease2gene)
disease.geneset<- clean.disease2gene %>% mutate(setName= gsub(" ", "_", disease_name), 
                                                geneid= as.character(ensemblid))%>%
  select(setName, geneid)%>% distinct()
table(disease.geneset$setName)

########neuropile 
load("data/genelist/Neuropile_fromGO_Aug04-2025.RData")
head(neuropil)
## BrainVar
brainvar<- read_xlsx("data/genelist/BrainVar_mmc3.xlsx", sheet = 3)
head(brainvar)
traj<- brainvar%>% select(EnsemblID, GeneSymbol, Chr, Trajectory_group, Biotype)#%>%
#  filter(!Chr %in% c("chrM",  "chrX",  "chrY"))%>%
 # filter(Biotype %in% c("protein_coding", "lincRNA"))
head(traj)
table(traj$Trajectory_group)
#Falling Non-transitional           Rising 
#4049             8755             5762 
## neuropile X brainVar ###
neuropil.traj<- neuropil%>% filter(setName %in% c("Axon", "Dendrite", "Synapse") )%>%
  left_join(traj, by= c("Gene.ID"= "EnsemblID", "geneName"= "GeneSymbol"))%>%
  mutate(geneSet= paste(setName, Trajectory_group, sep = "_"))
head(neuropil.traj)

##
falling<- neuropil.traj%>% filter(Trajectory_group== "Falling")

##### make sure in the genesets.data, the ENSG colname= "geneid", gene group colname="setName"
disease.Falling<- disease.geneset%>% filter(geneid %in% falling$Gene.ID)%>% distinct()
table(disease.Falling$setName)
#Alzheimer's_Disease Attention_deficit_hyperactivity_disorder 
#                                      17                                        3 
#               Autism_Spectrum_Disorders                         Bipolar_Disorder 
#                                      34                                       36 
#                 Intellectual_Disability                Major_Depressive_Disorder 
#                                      46                                       11 
#                       Parkinson_Disease                            Schizophrenia 
#                                      11                                       71 
##### make sure in the genesets.data, the ENSG colname= "geneid", gene group colname="setName"

##########
get.geneSet.skat.sa<-function(phenotype.df, snv.perGenePerSubj, genesets.data, geneSetNames, subjlist.df ){
  ## make sure in the genesets.data, the ENSG colname= "geneid", gene group colname="setName"
  #pLof.sa.geneSet<-tibble()
  skat.pval<-NULL
  nGene<-NULL
  nCarr<-NULL
  for (gp in geneSetNames) {
    #1. combine the SNV df and geneSet info
    geneset.df<-genesets.data%>% filter(setName==gp) 
    pLof.geneSet<-snv.perGenePerSubj%>%left_join(geneset.df, by=c("Gene"= "geneid"))%>%
      mutate(sub_id=as.character(Ind_id))%>%select(sub_id, Gene, nSNV_perGene_perSubj, setName)
    #print(table(pLof.geneSet$setName, exclude = F))
    #2. prepare SKATO input gene matrix
    g.df<-pLof.geneSet%>%filter(setName==gp)%>%  distinct() # carriers
    #print(head(g.df));print(dim(g.df))
    nCarr<-c(nCarr, length(g.df$sub_id) )# number of carriers
    nGene<-c(nGene, length(unique(g.df$Gene)))# number of SNV-genes 
    g.df<-g.df %>%
      pivot_wider(id_cols = "sub_id", names_from = "Gene", values_from = "nSNV_perGene_perSubj")%>%
      left_join(subjlist.df, ., by="sub_id")%>%column_to_rownames("sub_id")%>%
      as.matrix() #print(dim(g.df))
    g.df[is.na(g.df)]<-0 ## non carrier
    print(paste("start SKATO ", gp))
    #To test for associations, SKAT_Null_Model function should be used in prior to run SKAT 
    #to estimate parameters under the null model of no associations.
    set.seed(224)
    null_obj<-SKAT_Null_Model(WhiteSurfArea ~ g_sex+ age+release_batch+ PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10, data=phenotype.df, out_type="C")
    out.c<-SKAT(g.df, null_obj, is_dosage = T, is_check_genotype = F, method = "optimal.adj")
    skat.pval<-c(skat.pval, out.c$p.value)
  }
  skat.stat<-data.frame(geneSet= geneSetNames, SKAT_pval= skat.pval, nGene=nGene, nCarrier= nCarr)
  skat.stat
}

## falling
pLof.diseaseFalling.skat<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                                snv.perGenePerSubj=snv.pLof.perGenePerSubj,
                                                genesets.data= disease.Falling, 
                                                geneSetNames=unique(disease.Falling$setName),
                                                subjlist.df= totalSA%>%select(sub_id) )

pLof.diseaseFalling.skat

missense.diseaseFalling.skat<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                                    snv.perGenePerSubj=snv.missense.perGenePerSubj,
                                                    genesets.data= disease.Falling, 
                                                    geneSetNames=unique(disease.Falling$setName),
                                                    subjlist.df= totalSA%>%select(sub_id) )
missense.diseaseFalling.skat


########### permutation ###################### permutation ###########
########### permutation ###################### permutation ###########
test_disease<- c("Intellectual_Disability", "Autism_Spectrum_Disorders",
                 "Schizophrenia", "Alzheimer's_Disease", "Parkinson_Disease")
missense.diseaseFalling.skat
all.missense.gene<- unique(snv.missense.perGenePerSubj$Gene)
head(disease.geneset)
#
head(falling)
#### create permtate gene set #####
nperm<- 1000
perm.disgene<- tibble()
for (dis in test_disease) {
  all_dis_gene<- disease.geneset %>% filter(setName== dis) 
  dis_gene_pool<- intersect(all_dis_gene$geneid, all.missense.gene)%>% #disease genes with missense
    setdiff(., unique(falling$Gene.ID))# sampling pool: exclude falling neuropile gene.
  ngene<- missense.diseaseFalling.skat %>% filter(geneSet== dis)%>% .$nGene
  print(dis); print(ngene)
  set.seed(31)
  for (pm in 1:nperm) {
    sample_ngene<- sample(dis_gene_pool, size = ngene, replace = F)
    input_geneset<- all_dis_gene %>% filter(geneid %in% sample_ngene)%>% mutate(perm= paste("perm", pm, sep = "" ))
    perm.disgene<- rbind(perm.disgene, input_geneset)
  }
}


###### run SKATO with permutated gene set ########
head(perm.disgene)
input.perm.disgene<- perm.disgene %>% 
  mutate(setName= paste(setName, perm, sep = "-"))%>%
  select(setName, geneid)
head(input.perm.disgene)
#
missense.randomDisease.perm<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                               snv.perGenePerSubj=snv.missense.perGenePerSubj,
                                               genesets.data= input.perm.disgene, 
                                               geneSetNames=unique(input.perm.disgene$setName),
                                               subjlist.df= totalSA%>%select(sub_id) )

head(missense.randomDisease.perm)

##### get pval ######### get pval ######### get pval ####
##### get pval ######### get pval ######### get pval ####
test_disease<- c("Intellectual_Disability", "Autism_Spectrum_Disorders",
                 "Schizophrenia", "Alzheimer's_Disease", "Parkinson_Disease")
missense.diseaseFalling.skat
## perm change pval: 
perm.obs<- missense.randomDisease.perm%>% 
  separate(col = "geneSet", into = c("disease", "perm"), sep = "-", remove = F)%>%
  left_join(missense.diseaseFalling.skat, by= c("disease"= "geneSet") )
colnames(perm.obs)<- gsub(".x", "_perm", colnames(perm.obs))
head(perm.obs)

perm.obs<- perm.obs %>% filter(perm%in% paste("perm", 1:1000, sep = ""))

## get pval: #perm-change-pval > change-pval 
perm_pvals<- NULL
for (dis_test in test_disease) {
  print(dis_test)
  dis_df<- perm.obs %>% filter(disease== dis_test )
  dis.perm.pval<-dis_df$SKAT_pval_perm # permutate value
  dis.obs.pval<- unique(dis_df$SKAT_pval.y)# obs value
  pval<-sum(dis.perm.pval < dis.obs.pval)/length(dis.perm.pval)
  perm_pvals<- c(perm_pvals, pval)
  print(pval)
}
dis.perm.pval<- data.frame(disease= test_disease, perm_P= perm_pvals)%>%
  left_join(disease.short, by= "disease")%>%
  mutate(disease_abbr= factor(disease_abbr, levels= rev(diseaseList_abbr) ) )
dis.perm.pval

