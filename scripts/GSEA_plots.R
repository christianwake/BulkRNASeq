#library('sys')
library('readr')
library('WriteXLS')
#library('EnhancedVolcano')
library('data.table')
library('dplyr')
library('VennDiagram')
library('fgsea')
library('circlize')
library('ComplexHeatmap')

source('/home/cwake/snakemakes/Utility_functions.R')
#source('/home/cwake/snakemakes/sc_functions.R')
source('/home/cwake/snakemakes/DE_functions.R')

if(interactive()){
  project <- '2021612_finch'
  qc_name <- '2024-03-08'
  test <- 'Treatment'
  strats_str <- 'All;Euth_Age-D6;Euth_Age-D18;Euth_Age-D35;Euth_Age-D90'
  pthresh <- '0.05'
  
  pdf_out <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/', test, '/DE_gene_expression.pdf')
  gmt_file <- '/home/cwake/resources/gene_sets/c2.cp.v7.2.symbols.gmt'
  custom_sets <- ''
  count_in <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/counts/finalCounts.txt')
  covs_in <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/QC/Covariates_QC_metrics_filter.csv')
  gtf_file <- paste0('/home/cwake/projects/', project, '/data/gtf.RDS')
  de_files <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/', test, '/', strsplit(strats_str, ';')[[1]], '/DESeq2_results.txt')
  fgsea_files <-  paste0('/home/cwake/projects/', project, '/results/', qc_name, '/', test, '/', strsplit(strats_str, ';')[[1]], '/fgsea_results.txt')
}else{
  args = commandArgs(trailingOnly=TRUE)
  pdf_out <- args[1]
  dir_out <- args[2]
  test <- args[3]
  gmt_file <- args[4]
  custom_sets <- args[5]
  strats_str <- args[6]
  count_in <- args[7]
  covs_in <- args[8]
  gtf_file <- args[9]
  res_files <- args[10:length(args)]
  de_files <- res_files[1:(length(res_files)/2)]
  fgsea_files <- res_files[((length(res_files)/2)+1):length(res_files)]
}
pthresh <- 0.05
print(test)
names(test) <- test

if(!dir.exists(dir_out)){
  dir.create(dir_out, recursive = TRUE)
}

print(strats_str)

strats <- strsplit(strats_str, ';')[[1]]
strat_title <- strsplit(strats[which(strats != 'All')[1]], '-')[[1]][1]
strats <- gsub(paste0(strat_title, '-'), '', strats)
names(strat_title) <- strat_title

### Read DE results
de_list <- lapply(de_files, function(de_file) read.table(de_file, header = T, check.names = F, stringsAsFactors = F, na.strings = c("", "NA"), sep = '\t'))
names(de_list) <- strats
### Read FGSEA results
fgsea <- lapply(fgsea_files, function(fgsea_file) read.table(fgsea_file, header = T, check.names = F, stringsAsFactors = F, na.strings = c("", "NA"), sep = '\t'))
names(fgsea) <- strats

### Read covariates
covs <- read.csv(covs_in, stringsAsFactors = F, header = T,
                 check.names = F, 
                 colClasses = 'character',
                 sep = ',')
row.names(covs) <- covs$ID
### Filter samples from covs and counts, and the equivalent in dds
covs <- covs[which(covs$filter == '0'),]
test_desc <- gsub(', ', ' v. ', toString(unique(covs[, test])))

### Read counts
norm_counts <- read.csv(count_in, stringsAsFactors=F, header = T,
                        check.names = F,
                        colClasses = 'character',
                        sep = '\t')
norm_counts <- mutate_all(norm_counts, function(x) as.numeric(x))
norm_counts <- norm_counts[, row.names(covs)]

### Do direct matching from gtf
if(grepl('\\.gtf', gtf_file)){
  gtf <- read_gtf(gtf_file, feature_type = 'gene', atts_of_interest = c('gene_id', 'gene_name',  'gene_biotype'))
} else if(grepl('\\.RDS', gtf_file)){
  gtf <- readRDS(gtf_file)
}
row.names(gtf) <- gtf$gene_id
### Determine whether 'gene_name' or 'gene_id' better matches those in the seurat object
gtf_cols <- c('gene_name', 'gene_id')

if(!'gene_name_plot' %in% colnames(gtf)){
  gtf[, 'gene_name_plot'] <- ifelse(is.na(gtf$gene_name), gtf$gene_id, gtf$gene_name)
}
### Read set of genes
DB <- gmtPathways(gmt_file)

strats <- strats[strats != 'All']
fgsea <- fgsea[strats]
de_list <- de_list[strats]

### Checking presence of a particular gene in the sig GSEA results, and their leading edges
#gene_of_interest <- 'SLC26A11'
#gene_sets <- unlist(fgsea_sig)
#gene_sets <- gene_sets[sapply(gene_sets, function(gene_set) gene_of_interest %in% DB[[gene_set]])]
#for(gene_set in gene_sets){
#  sts <- names(fgsea)[sapply(fgsea, function(fdat) gene_sets[1] %in% fdat$pathway)]
#  for(st in sts){
#    LE <- strsplit(fgsea[[st]][which(fgsea[[1]]$pathway == gene_set), 'leadingEdgeStr'], ',')[[1]]
#    print(length(LE))
#    print(gene_of_interest %in% LE)
#  }
#}
#fgsea[[1]]['leadingEdgeStr']

### Get pathways that are signficant by pthresh in at least one fgsea result in list fgseas
### But adjust pthresh such that the final list of pathways is between 2 and 50
out <- adjust_pthresh(fgseas, 0.05)
pathways <- out['pathways'][[1]]
pthresh <- out['pthresh'][[1]]
### Venn
fgsea_sig <- lapply(1:length(fgsea), function(i) fgsea[[i]][which(fgsea[[i]]$padj < pthresh), 'pathway'])
names(fgsea_sig) <- strats
venn <- my_venn(strats, fgsea_sig, paste0(test_desc, ' GSEA N gene-sets (adjp < ', pthresh, ')\n compared across ', names(strat_title)))

de_ids <- unique(unlist(lapply(names(de_list), function(x) row.names(de_list[[x]]))))
### Remove genes that weren't in all DE analyses
dat <-as.data.frame(lapply(names(de_list), function(x) de_ids %in% row.names(de_list[[x]])))
row.names(dat) <- de_ids          
de_ids <- de_ids[sapply(row.names(dat), function(rn) rowSums(dat[rn, ]) == length(de_list))]

outplots <- vector(mode = "list", length = length(geneset_names))
names(outplots) <- geneset_names
for(geneset_name in geneset_names){
  # print(paste0(geneset_name, ' Heatmap'))
  # genes <- DB[[geneset_name]]
  # genes <- genes[which(genes %in% gtf$gene_name)]
  # column_title <- paste0(test_desc)
  # row_title <- paste0(geneset_name, '\n(', length(genes), ' of ', length(DB[[geneset_name]]), ' genes)')
  # ### Remove the "[1]" if better handled multiple genes per ID
  # names(genes) <- sapply(genes, function(x) row.names(gtf[which(gtf$gene_name_plot == x)[1],]))
  # ### Only keep those in the DE results (all)
  # genes <- genes[which(names(genes) %in% de_ids)]
  # print(length(genes) / length(DB[[geneset_name]]))
  # ### fgsea
  # if(geneset_name %in% fgsea[[1]]$pathway){
  #   ps <- sapply(names(de_list), function(i) signif(fgsea[[i]][which(fgsea[[i]]$pathway == geneset_name), 'padj'], digits = 2))
  #   column_labels <- paste0(names(de_list),' (adj p = ', ps, ')')  
  # } else{
  #   column_labels <- names(de_list)
  # }
  # row_fontsize <- heatmap_N_to_size(length(genes))
  # ### genes is an array of gene_names (for plotting) with names as IDs as appear in de_list
  # my_heatmap(de_list, genes, categories = NA, row_fontsize = row_fontsize, column_title, row_title, 
  #            pheatmap = F, col_clust = F, col_rotation = 7, column_labels = column_labels)
  pdf_file <- paste(dir_out, '/', geneset_name, '.pdf')
  outplots[[geneset_name]] <- my_heatmap_wrapper(geneset_name, fgsea, de_list, de_ids, DB, gtf, test_desc, pdf_file)
}

### Grouped pdf
pdf(pdf_out)
for(op in outplots){
  print(venn)
  draw(op[[1]], show_heatmap_legend = T, heatmap_legend_list = list(op[[2]]), merge_legend = TRUE)   
}  
dev.off()
