library(tidyverse)
library(SKAT)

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
table(clean.disease2gene$disease_name)
##
disease.geneset<- clean.disease2gene %>% mutate(setName= gsub(" ", "_", disease_name), 
                                                geneid= as.character(ensemblid))%>%
  select(setName, geneid)%>% distinct()
table(disease.geneset$setName)
#Alzheimer's_Disease Attention_deficit_hyperactivity_disorder 
#   205                                       35 
#Autism_Spectrum_Disorders                         Bipolar_Disorder 
#   534                                      480 
# Major_Depressive_Disorder                        Parkinson_Disease 
# 229                                      146 
#Schizophrenia 963 

## for MAGMA ##
disease.geneset.4magma<- clean.disease2gene %>% 
  mutate(setName= gsub(" ", "_", disease_name))%>%
  filter(!is.na(geneid)) %>% select(setName, geneid)
write.table(disease.geneset.4magma,
            "data/forMAGMA/DisGenet-geneSets_Aug30-2025.txt",
            row.names = F, col.names = F, quote = F)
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

pLof.diseaseSet.skat<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                        snv.perGenePerSubj=snv.pLof.perGenePerSubj,
                                        genesets.data= disease.geneset, 
                                        geneSetNames=unique(disease.geneset$setName),
                                        subjlist.df= totalSA%>%select(sub_id) )

pLof.diseaseSet.skat

missense.diseaseSet.skat<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                            snv.perGenePerSubj=snv.missense.perGenePerSubj,
                                            genesets.data= disease.geneset, 
                                            geneSetNames=unique(disease.geneset$setName),
                                            subjlist.df= totalSA%>%select(sub_id) )
missense.diseaseSet.skat

#
synonymous.diseaseSet.skat<-get.geneSet.skat.sa(phenotype.df=totalSA,
                                          snv.perGenePerSubj=snv.synonymous.perGenePerSubj,
                                          genesets.data= disease.geneset, 
                                          geneSetNames=unique(disease.geneset$setName),
                                          subjlist.df= totalSA%>%select(sub_id) )

synonymous.diseaseSet.skat


####### thickness ####
### thickness 
load("data/UKBB_57k_thickness_wPCs_Oct28-2024.RData")
colnames(ukbb.thick.PCs)
thickness<-ukbb.thick.PCs%>%select(sub_id, MeanThickness, thick_PC1, thick_PC2)%>%
  inner_join(subjlist, ., by="sub_id")%>%#individual with genetic & MRI data
  left_join(genetic_PCs, by="sub_id")
colnames(thickness)
head(thickness)
##########
get.geneSet.skat.ct<-function(phenotype.df, snv.perGenePerSubj, genesets.data, geneSetNames, subjlist.df ){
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
    null_obj<-SKAT_Null_Model(MeanThickness ~ g_sex+ age+release_batch+site + PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10, data=phenotype.df, out_type="C")
    out.c<-SKAT(g.df, null_obj, is_dosage = T, is_check_genotype = F, method = "optimal.adj")
    skat.pval<-c(skat.pval, out.c$p.value)
  }
  skat.stat<-data.frame(geneSet= geneSetNames, SKAT_pval= skat.pval, nGene=nGene, nCarrier= nCarr)
  skat.stat
}

pLof.diseaseSet.skat.thick<-get.geneSet.skat.ct(phenotype.df=thickness,
                                              snv.perGenePerSubj=snv.pLof.perGenePerSubj,
                                              genesets.data= disease.geneset, 
                                              geneSetNames=unique(disease.geneset$setName),
                                              subjlist.df= thickness%>%select(sub_id) )

pLof.diseaseSet.skat.thick
#
missense.diseaseSet.skat.thick<-get.geneSet.skat.ct(phenotype.df=thickness,
                                                snv.perGenePerSubj=snv.missense.perGenePerSubj,
                                                genesets.data= disease.geneset, 
                                                geneSetNames=unique(disease.geneset$setName),
                                                subjlist.df= thickness%>%select(sub_id) )

missense.diseaseSet.skat.thick

##
synonymous.diseaseSet.skat.thick<-get.geneSet.skat.ct(phenotype.df=thickness,
                                                snv.perGenePerSubj=snv.synonymous.perGenePerSubj,
                                                genesets.data= disease.geneset, 
                                                geneSetNames=unique(disease.geneset$setName),
                                                subjlist.df= thickness%>%select(sub_id) )

synonymous.diseaseSet.skat.thick


