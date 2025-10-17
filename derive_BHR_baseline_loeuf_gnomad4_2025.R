library(tidyverse)
load("data/gene_LOUEF_gnomad-v4_Nov26-2024.RData")
head(gene.louef)
head(protein.gene.louef)

protein.gene.louef<-protein.gene.louef%>% select(lof.oe_ci.upper, geneID)%>%distinct()

lof_bin_thresholds<-quantile(protein.gene.louef$lof.oe_ci.upper, probs = seq(0,1, 0.2))

protein.gene.louef.bins<-protein.gene.louef%>%
  filter(lof.oe_ci.upper<= lof_bin_thresholds[2])%>%mutate(louef_class= "loeuf1")%>%
  select(geneID, louef_class)

for (i in 2: length(lof_bin_thresholds) ) {
  up<- lof_bin_thresholds[i+1]
  low<- lof_bin_thresholds[i]
  bin.df<-protein.gene.louef%>%filter(lof.oe_ci.upper>low &  lof.oe_ci.upper<=up)%>%
    mutate(louef_class= paste("loeuf", i, sep = ""))%>%
    select(geneID, louef_class)
  protein.gene.louef.bins<-rbind(protein.gene.louef.bins, bin.df)
}
table(protein.gene.louef.bins$louef_class, exclude = F)
head(protein.gene.louef.bins)

baseline_louef<- protein.gene.louef.bins %>% mutate(value=1)%>%
  pivot_wider(id_cols = "geneID", names_from = "louef_class", values_from = "value")
colnames(baseline_louef)[colnames(baseline_louef)=="geneID"]<-"gene"
baseline_louef[is.na(baseline_louef)]<-0
head(baseline_louef)
save(baseline_louef, file = "data/BHR_baseline_loeuf_gnomad4_March06-2025.RData")


