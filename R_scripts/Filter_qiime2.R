library(qiime2R)
library(phyloseq)
library(speedyseq)




table_path <- "CR97_table_non-chimeric_NS.qza"
tree_path <- "CR97_repseqs_non-chimeric_NS_fasttree.qza"
tax_path <- "silva-138-99-tax.qza"
metadata <- "metadata_SC.tsv"



physeq_OTU.input <- qza_to_phyloseq(table_path,tree_path,tax_path,metadata)
physeq_OTU.input <- subset_taxa(physeq_OTU.input, Kingdom!="d__Eukaryota")
physeq_OTU.input <- subset_taxa(physeq_OTU.input, Family!="Chloroplast")
physeq_OTU.input <- subset_taxa(physeq_OTU.input, Family!="Mitochondria")
physeq_OTU.input <- subset_samples(physeq_OTU.input, Include=="Y")

physeq_OTU.input_subset <- subset_samples(physeq_OTU.input, sample_sums(physeq_OTU.input) > 2000)


saveRDS(physeq_OTU.input_subset, file = "phyloseq.RDS")
