
library(tidyverse)
gmad<-read_table("/Users/Downloads/gnomad.v4.0.constraint_metrics.tsv")
colnames(gmad)

louef.gnomad4<- gmad %>%select(gene, transcript, lof.oe, lof.oe_ci.upper)
#select the smallest LOUEF within a gene as the LOUEF of the gene
min.louef.gnomad4<- louef.gnomad4%>%group_by(gene)%>%
  slice_min(order_by = lof.oe_ci.upper)%>%ungroup()%>%
  select(gene, lof.oe_ci.upper)%>%distinct()
head(min.louef.gnomad4)

## Add gene ID & type
gene.info<-read_csv("/Users/BioMart_export_gene_protein_Name_ID.csv")%>%
  select(all_of(c("Gene stable ID", "Gene name", "NCBI gene (formerly Entrezgene) ID", "Gene type")))%>%
  distinct()
head(gene.info)
colnames(gene.info)<-c("geneID", "Gene_name", "NCBI_id", "gene_type")
gene.louef<- left_join(min.louef.gnomad4, gene.info, by=c("gene"= "Gene_name"))

protein.gene.louef<-gene.louef %>%filter(gene_type =="protein_coding")

save(gene.louef, 
     protein.gene.louef,
     file = "data/gene_LOUEF_gnomad-v4_Nov26-2024.RData")

