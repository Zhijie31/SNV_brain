library(tidyverse)
library(broom)
load("data/gene_LOUEF_gnomad-v4_Nov26-2024.RData")
head(gene.louef)
head(protein.gene.louef)

protein.gene.louef<-protein.gene.louef%>% mutate(inv_LOEUF= 1/lof.oe_ci.upper)%>%
  select(inv_LOEUF, geneID, gene, NCBI_id)%>%distinct()

lof_bin_thresholds<-quantile(protein.gene.louef$inv_LOEUF, probs = seq(0,1, 0.2))

protein.gene.louef.bins<-protein.gene.louef%>%
  filter(inv_LOEUF<= lof_bin_thresholds[2])%>%mutate(inv_louef_class= "invLoeuf1")%>%
  select(geneID,gene, inv_louef_class, NCBI_id)

for (i in 2: length(lof_bin_thresholds) ) {
  up<- lof_bin_thresholds[i+1]
  low<- lof_bin_thresholds[i]
  bin.df<-protein.gene.louef%>%filter(inv_LOEUF>low &  inv_LOEUF<=up)%>%
    mutate(inv_louef_class= paste("invLoeuf", i, sep = ""))%>%
    select(geneID, gene, inv_louef_class, NCBI_id)
  protein.gene.louef.bins<-rbind(protein.gene.louef.bins, bin.df)
}
table(protein.gene.louef.bins$inv_louef_class, exclude = F)
head(protein.gene.louef.bins)

######### BHR ######################## BHR ######################## BHR ###############
######### BHR ######################## BHR ######################## BHR ###############
library(bhr)
## significant gene as fixed effects: based on SKATO
all.sig_genes<-read.csv("output/SNV_totalSA_sig-Genes_pLof_Missense_June24-2025.csv")
pLof_sig_genes<- all.sig_genes%>% filter(snv_type=="pLof")%>%.$Gene; pLof_sig_genes
missense_sig_genes<- all.sig_genes%>% filter(snv_type=="missense")%>%.$Gene; missense_sig_genes

####### single SNV results: ###
load("data/single-SNV-pLof_totalSA_stats_55K_June-2025.RData")# pLof SNV sumstats
load("data/single-SNV-Missense_totalSA_stats_55K_June-2025.RData")# missense
N_sample=54773  ## sample size
head(pLof.SNV.totalsa.gene) 
#### make the summary stats into BHR input format:## some SNVs were mapped to different genes,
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

#### baseline model which includes constraint annotations
load("data/BHR_baseline_loeuf_gnomad4_March06-2025.RData")
#As seen in example, we avoid colinearity by omitting a single baseline annotation from the regression.
baseline_model<- baseline_louef[1:(ncol(baseline_louef)-1)]
#
### gene set annotation ##background genes: 
all.pLof.gene<- data.frame(gene= unique(pLof.totalsa.sumstats$gene))
all.missense.gene<- data.frame(gene= unique(missense.totalsa.sumstats$gene))
#constriant genesets
head(protein.gene.louef.bins)

######function to run BHR for each gene set
bhr.geneset.enrich.loop<- function(snv_sumstats_df, baseline_df, 
                                   annot_background_genes, geneset.df, #2 df to create annot_df
                                   fixed_genelist){
  #geneset.df include: "geneid"(ENSG) & "setName"
  ## prepare gene set annotation file 
  annot_df<- geneset.df%>%mutate(value=1)%>%mutate(gene=geneID)%>%
    pivot_wider(id_cols = "gene", names_from = "inv_louef_class", values_from = "value")%>%
    left_join(annot_background_genes, ., by="gene")
  annot_df[is.na(annot_df)]<-0
  #run BHR enrichment 
  annot_list<- colnames(annot_df)[-1]# geneset for test
  out.df<- tibble()
  for (i in annot_list) {
    print(i)
    annot_i<- annot_df[,c("gene", i)]
    bhr_i<- BHR(trait1_sumstats = snv_sumstats_df,
                annotations = list(baseline_df, annot_i), 
                mode = "univariate",
                fixed_genes = fixed_genelist)
    
    bhr_i_df<- rbind(bhr_i$mixed_model$fractions,
                     bhr_i$mixed_model$enrichments)%>%
      select(all_of(i))%>%t()%>%as.data.frame()
    out.df<-rbind(out.df, bhr_i_df)
  }
  out.df<-out.df%>%rownames_to_column("geneSets")%>%
    mutate(enrichment_z= enrichments/enrichment_se)%>%
    mutate(enrichment_p= 1 - pnorm(enrichment_z)  )
  out.df
}
#
## pLof
pLof.louef.bhr.enrich<- bhr.geneset.enrich.loop(snv_sumstats_df=pLof.totalsa.sumstats,
                                                 baseline_df=baseline_model,
                                                 annot_background_genes= all.pLof.gene, 
                                                 geneset.df= protein.gene.louef.bins%>%select(-gene),
                                                 fixed_genelist = pLof_sig_genes)


###### missense
missense.louef.bhr.enrich<- bhr.geneset.enrich.loop(snv_sumstats_df=missense.totalsa.sumstats,
                                                 baseline_df=baseline_model,
                                                 annot_background_genes= all.missense.gene, 
                                                 geneset.df= protein.gene.louef.bins%>%select(-gene),
                                                 fixed_genelist = missense_sig_genes)

pLof.louef.bhr.enrich
missense.louef.bhr.enrich

############ END ##############



