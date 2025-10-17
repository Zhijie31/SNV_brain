## with 55K with MRI & SNV ######
library(tidyverse)
library(broom)
library(psych)
library(SKAT)
setwd("~/Documents/postdoc_program/SNV_brain")

load("data/UKBB_single-SNV_synonymous_wMRI_data_June16-2025.RData")
subjlist<-data.frame(sub_id=as.character(unique(synonymous.SNV$sub_id)))

#### stop-gain; splice ; frameshift
load("data/UKBB_single-SNV_pLof_wMRI_data_June16-2025.RData")
head(pLof.SNV)
length(unique(pLof.SNV$snv))# 148100
length(unique(pLof.SNV$Gene))#16039
length(unique(pLof.SNV$sub_id)) #54592

nSNV.per.ind<-pLof.SNV %>%group_by(sub_id)%>% summarise(nSNV = n())
hist(nSNV.per.ind$nSNV)
describe(nSNV.per.ind$nSNV)%>%as.data.frame()

#### missense only ######
load("data/58kMRI_55kSNV/UKBB_single-SNV_missense_wMRI_data_June16-2025.RData")
head(missense.SNV)

#### ## ## ## ## ##  genetic PCs ## ## ## ## ## ## 
load("data/58kMRI_55kSNV/demograph_UKBB_55K_MRI-SNV-individual_June-2025.RData")
genetic_PCs<-demo.ukbb%>%mutate(age2= age^2)
colnames(genetic_PCs)

##surface area
load("data/58kMRI_29kSNV/UKBB_57k_surfarea_wPCs_Oct22-2024.RData")
colnames(ukbb.surfarea.PCs)
totalSA<-ukbb.surfarea.PCs%>%select(sub_id, WhiteSurfArea, SA_PC1, SA_PC2)%>%
  inner_join(subjlist, ., by="sub_id")%>%#individual with genetic & MRI data
  left_join(genetic_PCs, by="sub_id") 
colnames(totalSA)
head(totalSA)

################function for calculation phenotype ~ SNV, gene-based analysis, SKAT
get.skat.totalsa<-function(phenotype.df, gene.df, genelist, subjlist.df){
  skat.pval<-NULL
  nSNV<-NULL
  nCarrier<-NULL
  for (g in genelist) {
    print(g)
    g.df<-gene.df%>%filter(Gene==g)%>%  distinct()
    nCar<-length(unique(g.df$sub_id))
    g.df<-g.df%>%
      pivot_wider(id_cols = "sub_id", names_from = "snv", values_from = "snv_value")%>%
      left_join(subjlist.df, ., by="sub_id")%>%column_to_rownames("sub_id")%>%
      as.matrix()
    g.df[is.na(g.df)]<-0
    nSNV<-c(nSNV,ncol(g.df))
    nCarrier<-c(nCarrier, nCar)
    #To test for associations, 
    #SKAT_Null_Model function should be used in prior to run SKAT 
    #to estimate parameters under the null model of no associations.
    null_obj<-SKAT_Null_Model(WhiteSurfArea~ + g_sex+ age + age2+ site +release_batch+ PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10, data=phenotype.df, out_type="C")
    out.c<-SKAT(g.df, null_obj, is_dosage = T, is_check_genotype = F, method = "optimal.adj")
    skat.pval<-c(skat.pval, out.c$p.value)
  }
  skat.stat<-data.frame(Gene= genelist, SKAT_pval= skat.pval, nSNV=nSNV, SNV_nCarrier= nCarrier)
  skat.stat
}

pLof.genelist<-unique(pLof.SNV$Gene)
length(pLof.genelist)#16039
pLof.SNV<-pLof.SNV%>%mutate(snv_value=1)
head(pLof.SNV)

pLof.totalSA.GeneSkat<-get.skat.totalsa(phenotype.df=totalSA, gene.df= pLof.SNV, 
                                        genelist=pLof.genelist, 
                                        subjlist.df=totalSA%>%select(sub_id))

head(pLof.totalSA.GeneSkat)

###  missenese only #########
missense.genelist<-unique(missense.SNV$Gene)
length(missense.genelist)#16379
missense.SNV<-missense.SNV%>%mutate(snv_value=1)
head(missense.SNV)

missense.totalSA.GeneSkat<-get.skat.totalsa(phenotype.df=totalSA, gene.df= missense.SNV, 
                                        genelist=missense.genelist, 
                                        subjlist.df=totalSA%>%select(sub_id))

### synonymous
synonymous.genelist<-unique(synonymous.SNV$Gene)
length(synonymous.genelist)#17916
synonymous.SNV<-synonymous.SNV%>%mutate(snv_value=1)
head(synonymous.SNV)

synonymous.totalSA.GeneSkat<-get.skat.totalsa(phenotype.df=totalSA, gene.df= synonymous.SNV, 
                                              genelist=synonymous.genelist, 
                                              subjlist.df=totalSA%>%select(sub_id))



