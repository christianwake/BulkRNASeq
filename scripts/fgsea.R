#library('sys')
library('DESeq2')
library('ggplot2')
library('stringr')
library('GenomicRanges')
library('dplyr')
library('readr')
library('effsize')
library('data.table')
#library('biomaRt')
library('fgsea')
library('GSEABase')
library('readxl')

source('/home/cwake/snakemakes/Utility_functions.R')
source('/home/cwake/snakemakes/DE_functions.R')
print(sessionInfo())

if(interactive()){
  project <- '2021612_finch'
  qc_name <- '2023-12-06'
  custom_sets <- '/home/cwake/projects/2021612_finch/Custom_sets_2022-09-13.xlsx'
  res_file <- paste0('/home/cwake/projects/', project, 
                     '/results/', qc_name, '/Treatment/All/DESeq2_results.txt')
  
  count_in <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/counts/finalCounts.txt')
  gtf_file <- paste0('/home/cwake/projects/', project, '/data/gtf.RDS')
  gmt_file <- '/home/cwake/resources/gene_sets/c2.cp.v7.2.symbols.gmt'
  species <- 'mmulatta'
  out_tsv <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/fgsea_Strain_allClusters.tsv')
  out_rds <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/fgsea_Strain_allClusters.RDS')
  out_pdf <- paste0('/home/cwake/projects/', project, '/results/', qc_name, '/Strain/Cell_type-pre_Tfh/fgsea_results.pdf')
  #custom_sets <- NA
} else{
  args = commandArgs(trailingOnly=TRUE)
  res_file <- args[1]
  count_in <- args[2]
  gtf_file <- args[3]
  gmt_file <- args[4]
  species <- args[5]
  de_test <- args[6]
  out_tsv <- args[7]
  out_rds <- args[8]
  out_pdf <- args[9]
  custom_sets <- args[10]
}

minSize <- 5

### Read counts
norm_counts <- read.csv(count_in, stringsAsFactors=F, header = T,
                        check.names = F,
                        colClasses = 'character',
                        sep = '\t')
### Convert to numeric
norm_counts <- mutate_all(norm_counts, function(x) as.numeric(x))
### Read DE results
res <- read.table(res_file, header = T, check.names = F, stringsAsFactors = F, na.strings = c("", "NA"), sep = '\t')

### Read gtf
if(grepl('\\.gtf', gtf_file)){
  gtf <- read_gtf(gtf_file, feature_type = 'gene', atts_of_interest = c('gene_id', 'gene_name',  'gene_biotype'))
} else if(grepl('\\.RDS', gtf_file)){
  gtf <- readRDS(gtf_file)
} else{
  warning('No gtf file')
}
row.names(gtf) <- gtf$gene_id

fgsea_wrapper(res, gmt_file, custom_sets, species, gtf, de_test, out_tsv, out_rds, out_pdf, norm_counts = norm_counts)
