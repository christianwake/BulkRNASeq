### requires modules snakemake, star, subread, trimmomatic, fastqc, samtools, py-rseqc
print(sys.version)
import pandas as pd
import subprocess
import os
from collections import defaultdict
from difflib import SequenceMatcher

configfile: 'project_config_file.yaml'
localrules: aggregate_fastqc, aggregate_bams, aggregate_rseqc

config = defaultdict(str, config)
read_length = config['read_length']
if read_length == '':
  read_length = 150
### For STAR this value is recommended max(read length) -1 
read_length = str(int(read_length) - 1)
starDB = config['starDB']
if starDB == '':
  starDB = 'resources/STAR/'

sample_sheet = os.path.join(os.getcwd(), config['sample_sheet'])
samples = pd.read_table(sample_sheet, sep = ',').set_index("Sample_Name", drop = False)

QC_name = config['QC_name']
results_dir = os.path.join('results', QC_name) + '/'
### Read QC summary file (input to batch_eval checkpoint) and creates dictionary to hold the file paths held within
QC_file = os.path.join(os.getcwd(), config['QC_file'])

### This was all taken from the SC pipeline but I didn't complete the upgrade. For now, just let it be.
qcdat = pd.read_csv(QC_file)
### Add missing steps to qcdat with '' file column, including step 0 (no QC done yet)
steps = list(set(list(range(2))) - set(qcdat.step))
d = {'step':steps, 'file':['' for s in steps]}
qcdat = pd.concat([qcdat, pd.DataFrame(d)])
### Reorder rows
qcdat['step_num'] = ['step' + str(q) for q in qcdat.step]
### Add and use columns with post-step file name and whether the step should be skipped
#qcdat['post_name'] = [results_dir + 'PostQC' + str(q) + '.RDS' for q in qcdat.step]
#qcdat = qcdat.set_index('step')
#qcdat = qcdat.sort_index(ascending = True)
### Add step_name
#qcdat['step_name'] = ['Base data', 'Sample filter']
### Add original RDS file
#qcdat.iloc[0, qcdat.columns.get_loc('post_name')] = 'data/All_data.RDS'
### Add skip information
#qcdat['skip'] = [f == '' for f in qcdat.file]
#qcdat.iloc[0, qcdat.columns.get_loc('skip')] = False
#qcdat.to_csv(results_dir + 'QC_steps.csv', sep = ',')
QC_specs = defaultdict(str, zip(qcdat.step_num, qcdat.file))
print(qcdat)

### For dynamic resources requests
size_step = [8000, 15000, 64000, 240000]
def get_mem_mb(wildcards, attempt):
  return size_step[attempt]

#def get_longest_match(samples, i):
#  match = SequenceMatcher(None, samples['R1_basename'][i], samples['R2_basename'][i]).find_longest_match()
#  return(samples['R1_basename'][i][match.b:match.b + match.size])

### Items cannot be numeric
def file_structure_formatting(template, samples, i):
  ### Dictionary of row i's values with column names as keys
  sample_dict = dict(zip(list(samples.columns), list(samples.iloc[i])))
  return template.format(**sample_dict)

##### Fastq file path management
raw_file_source = config['raw_file_source'].lower().replace('_', ' ')
### If input file structure is 'sample sheet'
if raw_file_source == 'sample sheet':
  ### If the raw data full paths are entered in the sample files
  if 'R1_data_fastq' in samples.columns and 'R2_data_fastq' in samples.columns:
    print('Sample sheet!')
    data_fastqs = list(samples['R1_data_fastq']) + list(samples['R2_data_fastq'])
elif raw_file_source == 'custom':
  ### Note- NIAIDs data would be '/home/cwake/data/{FC_name}/demultiplexed/{project}/{Sample_ID}/{Sample_Name}_{S_N}_L00{Lane}_R1_001.fastq.gz'
  template = config['raw_file_structure']
  samples['R1_data_fastq'] = list([file_structure_formatting(template, samples, i) for i in range(0,len(samples['Sample_Name']))])
  samples['R2_data_fastq'] = list([x.replace('_R1', '_R2') for x in samples['R1_data_fastq']])
  data_fastqs = list(samples['R1_data_fastq']) + list(samples['R2_data_fastq'])

### Get the basenames without extensions (remove gz first, then a generic extension probably fq or fastq)
samples['R1_basename'] = list([os.path.splitext(os.path.basename(samples['R1_data_fastq'][i]).removesuffix('.gz'))[0] for i in range(0, len(samples['Sample_Name']))])
samples['R2_basename'] = list([os.path.splitext(os.path.basename(samples['R2_data_fastq'][i]).removesuffix('.gz'))[0] for i in range(0, len(samples['Sample_Name']))])
fastq_basenames = list(samples['R1_basename']) + list(samples['R2_basename'])
### Get the sample name (excluding R1 or R2) from the file name. Assumes format '_R1_' just before file extension
samples['samp'] = list(samples['R1_basename'][i].split('_R1_')[0] for i in range(0, len(samples['Sample_Name'])))

#### Required info going forward
### 'samp' column in samples, containing sample file fastq names without path, without extension and without R number info. Used in rules aggregate_bams, aggregate_RSeQC and run_featurecounts.
### fastq_basenames list containing all fastq file names without path and without extension. Used in rules aggregate_fastq and aggregate_fastqc
### data_fastqs list containing all fastq files full original data directory. Used in rule cp_fastq_to_project_dir

def get_data_fq_from_proj_fq(wildcards):
  return proj_fq_to_data_fq[wildcards.fastq]
proj_fq_to_data_fq = dict(zip(fastq_basenames, data_fastqs))

### List of test variable names from the configuration file
tests = [x.strip() for x in config['test'].split(',')]
print('Tests:')
print(tests)
### Needs testing but I think this accomadates only one stratification category but with multiple factors for that category, e.g. Timepoint:Time1,Time2,Time3
strats = [x.strip() for x in config['stratifications'].split(':')]
strat_list = ['All']
if(len(strats) > 1):
  strat_list = strat_list + [strats[0] + '-' + v.strip() for v in strats[1].split(',')]
print('Stratifications: ')
print(strat_list)



reffa_dict = os.path.splitext(config['reffa'])[0] + '.dict'
refbed = config['refbed']
if config['refbed'] == '':
  gtfbase = os.path.splitext(os.path.basename(config['refgtf']))[0]
  refbed = 'resources/' + gtfbase + '.bed'

rule all:
  input:
    #"QC_summaries.txt",
    [results_dir + "{test}_GSEA.xls".format(test = test) for test in tests],
    [results_dir + "{test}_DESeq2.xls".format(test = test) for test in tests],
    [results_dir + "{test}_GSEA.pdf".format(test = test) for test in tests],
    [results_dir + "{test}_DE.pdf".format(test = test) for test in tests]

rule cp_fastq_to_project_dir:
  input:
    ### Requires wildcard "fastq" and returns the full path of the fastq, data path
    ### fastq wildcard includes R1 or R2 for that file
    get_data_fq_from_proj_fq
  output: ### wildcard values are in fastq_basenames
    "data/fastq/raw/{fastq}.fastq.gz"
  resources: ### Example sample maxRSS ~ 10G
    mem_mb=20000
  shell:
    "cp {input} {output}"

rule run_fastqc_once:
  input:
    "data/fastq/{sdir}/{fastq}.fastq.gz"
  output:
    "data/fastq/{sdir}/fastqc/{fastq}_fastqc.zip"
  conda:
    'envs/fastqc.yaml'
  resources: 
    mem_mb=10000 ### Example job had maxRMM 7.4G
  shell:
    "fastqc --extract --outdir data/fastq/{wildcards.sdir}/fastqc/ {input}"

### wildcard sdir cannot go in the expand function with the non-wildcard fastq
rule aggregate_fastqc:
  input:
    ["data/fastq/{sdir}/fastqc/" + second for second in expand("{fastq}_fastqc.zip", fastq = fastq_basenames)]
  output:
    "data/fastq/{sdir}/multiqc_input_files.txt"
  shell:
    "ls {input} > {output}"

rule aggregate_fastq:
  input:
    ["data/fastq/{sdir}/" + second for second in expand("{fastq}.fastq.gz", fastq = fastq_basenames)]
  output:
    "data/fastq/{sdir}/file_list.txt"
  shell:
    "ls {input} > {output}"

rule aggregate_bams:
  input:
    expand('data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam', sample = samples['samp'])
  output:
    'data/bam/bam_files.txt'
  shell:
    'ls {input} > {output}'

rule aggregate_rseqc:
  input:
    expand('data/bam/{sample}/RSeQC/multiqc_input_files.txt', sample = samples['samp'])
  output:
    'data/bam/multiqc_input_files.txt'
  shell:
    "cat {input} > {output}"

rule multiqc:
  input:
    "data/{sdir}/multiqc_input_files.txt"
  output:
    "data/{sdir}/multiqc.html"
  conda:
    'envs/multiqc.yaml'
  shell:
    "multiqc --file-list {input} -f --filename {output}"

rule list_multiqcs:
  input:
    "data/fastq/raw/multiqc.html",
    "data/fastq/clipped/paired/multiqc.html",
    "data/bam/multiqc.html"
  output:
    "QC_summaries.txt"
  shell:
    "ls {input} > {output}"

### Only necessary because of some trimmomatic unzipping error. May remove once that is solved or circumvented. 
### Delete if trimmomatic hasn't caused any problems in a while
#rule gunzip_once:
#  input: 
#    R1 = "data/fastq/raw/{sample}_R1_001.fastq.gz",
#    R2 = "data/fastq/raw/{sample}_R2_001.fastq.gz"
#  output: 
#    R1 = temp("data/fastq/raw/{sample}_R1_001.fastq"),
#    R2 = temp("data/fastq/raw/{sample}_R2_001.fastq")
#  shell:
#    """
#    gunzip -c {input.R1} > {output.R1}
#    gunzip -c {input.R2} > {output.R2}
#    """

rule run_trimmomatic_once:
  input:
    #R1 = "data/fastq/raw/{sample}_R1_001.fastq",
    #R2 = "data/fastq/raw/{sample}_R2_001.fastq"
    R1 = "data/fastq/raw/{sample}_R1_001.fastq.gz",
    R2 = "data/fastq/raw/{sample}_R2_001.fastq.gz"
  output:
    R1_paired = "data/fastq/clipped/paired/{sample}_R1_001.fastq.gz",
    R1_unpaired = "data/fastq/clipped/unpaired/{sample}_R1_001.fastq.gz",
    R2_paired = "data/fastq/clipped/paired/{sample}_R2_001.fastq.gz",
    R2_unpaired = "data/fastq/clipped/unpaired/{sample}_R2_001.fastq.gz"
  conda:
    'envs/trimmomatic.yaml'
  resources: ### Largest sample run did ~4 hours, maxRSS 42G
    mem_mb=50000,
    runtime='6h'
  shell:
    "java -Xmx7G -jar $CONDA_PREFIX/share/trimmomatic/trimmomatic.jar PE -phred33 -threads 1 {input.R1} {input.R2} {output.R1_paired} {output.R1_unpaired} {output.R2_paired} {output.R2_unpaired} ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:4:true LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:50"

#rule index_fasta:
#  input:
#    config['reffa']
#  output:
#    config['reffa'] + '.fai'
#  conda:
#    'envs/samtools.yaml'
#  resources: ### Largest sample used max RSS 3.2G and 30 seconds 
#    mem_mb=8000,
#    runtime='5m'
#  shell:
#    "samtools faidx {input} -o {output}"

### Example run - 8 hours, 67G max RSS 
rule create_STAR_index:
  input:
    reffa = config['reffa'],
    refgtf = config['refgtf'],
    read_length = read_length
  output:
    directory('resources/STAR/'),
    'resources/STAR/geneInfo.tab' 
  conda:
    'envs/star.yaml'
  resources:
    mem_mb=80000,
    runtime='16h'
  shell:
    """
    STAR --runMode genomeGenerate --runThreadN 1 --genomeDir resources/STAR/ --genomeFastaFiles {input.reffa} --sjdbGTFfile {input.refgtf} sjdbOverhang {input.read_length}
    """

rule run_star:
  input:
    R1 = "data/fastq/clipped/paired/{sample}_R1_001.fastq.gz",
    R2 = "data/fastq/clipped/paired/{sample}_R2_001.fastq.gz",
    starDB = starDB
  params:
    #starDB = config['starDB'],
    prefix = "data/bam/{sample}/{sample}_"
  output:
    "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
    "data/bam/{sample}/{sample}_Log.final.out"
  conda:
    'envs/star.yaml'
  resources: ### Largest sample used max RSS 62G and 3 hours 
    mem_mb=70000,
    runtime='12h'
  shell:
    """
    mkdir -p "data/bam/{wildcards.sample}/"
    STAR --genomeDir {input.starDB} --readFilesIn {input.R1} {input.R2} --outFileNamePrefix {params.prefix} --readFilesCommand gzip -dc --outReadsUnmapped Fastx --outSAMtype BAM SortedByCoordinate --outFilterMultimapNmax 20 --outFilterMismatchNoverReadLmax 0.04 --limitSjdbInsertNsj 1200000
   """

rule run_index:
  input:
    "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam"
  output:
    "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 13G, 2 minutes 
    mem_mb=20000,
    runtime='10m'
  shell:
    "samtools index {input}"

#####
### The next 5 rules are for marking and removing duplicates are are not tied into the main pipeline
#####
rule sort_by_name:
  input:
    bam = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
    bai = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai"
  output:
    "data/bam/{sample}/{sample}_sortn.bam"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 43G, 1 hour 
    mem_mb=50000,
    runtime='2h'
  shell:
    "samtools sort -n -O bam {input.bam} -o {output}"

rule run_fixmate:
  input:
    "data/bam/{sample}/{sample}_sortn.bam",
  output:
    "data/bam/{sample}/{sample}_fixmate.bam"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 36G, 30 min 
    mem_mb=450000,
    runtime='2h'
  shell:
    "samtools fixmate -m -O bam {input} {output}"
 
rule sort_by_coord:
  input:
    "data/bam/{sample}/{sample}_fixmate.bam",
  output:
    "data/bam/{sample}/{sample}_sortc.bam"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 48G, 1 hour 
    mem_mb=55000,
    runtime='2h'
  shell:
    "samtools sort -O bam {input} -o {output}"

rule run_markdup:
  input:
    "data/bam/{sample}/{sample}_sortc.bam"
  output:
    "data/bam/{sample}/{sample}_dedup.bam"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 34G, 32 minutes 
    mem_mb=40000,
    runtime='2h'
  shell:
    "samtools markdup -r {input} {output}"

rule bam_to_fastq:
  input:
    "data/bam/{sample}/{sample}_dedup.bam"
  output:
    f1 = "data/fastq/deduplicated/{sample}_R1_001.fastq.gz",
    f2 = "data/fastq/deduplicated/{sample}_R2_001.fastq.gz"
  conda:
    'envs/samtools.yaml'
  resources: ### Largest sample used max RSS 15.5G, 6 minutes
    mem_mb=20000,
    runtime='30m'
  shell:
    "samtools fastq -1 {output.f1} -2 {output.f2} {input}"

#######
#######

###  These two RSeQC functions take so long that they will run separately
rule run_RSeQC_tin:
  input:
    bam = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
    bai = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai"
  params:
    inter1 = '{sample}_Aligned.sortedByCoord.out.summary.txt',
    inter2 = '{sample}_Aligned.sortedByCoord.out.tin.xls'
  output: 
    tin = 'data/bam/{sample}/RSeQC/{sample}.out.summary.txt',
    xls = 'data/bam/{sample}/RSeQC/{sample}.out.tin.xls'
  conda:
    'envs/RSeQC.yaml'
  resources: ### Largest sample used max RSS 2G, 4 minutes 
    mem_mb=8000,
    runtime='30m'
  shell:
    """
    tin.py -i {input.bam} -r {params.anno} > {output.tin}
    mv {params.inter1} {output.tin}
    mv {params.inter2} {output.xls}
    """

### In example, only completed 48000 transcripts in 12 hours...
rule run_RSeQC_gbc:
  input: 
    bam = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
    bai = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai"
  params:
    anno = refbed,
    out_pref = 'data/bam/{sample}/RSeQC/{sample}'
  output:
    geneBody_cov = 'data/bam/{sample}/RSeQC/{sample}.geneBodyCoverage.txt'
  conda:
    'envs/RSeQC.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "geneBody_coverage.py -i {input.bam} -o {params.out_pref} -r {params.anno}"

rule run_RSeQC_once:
  input:
    bam = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam",
    bai = "data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai"
  params:
    anno = refbed,
    out_pref = 'data/bam/{sample}/RSeQC/{sample}'
  output:
    bam_stat = 'data/bam/{sample}/RSeQC/{sample}.bam_stat.txt',
    read_dist = 'data/bam/{sample}/RSeQC/{sample}.read_distribution.txt',
    infer_exp = 'data/bam/{sample}/RSeQC/{sample}.infer_experiment.txt',
    inner_dist = 'data/bam/{sample}/RSeQC/{sample}.inner_distance_freq.txt',
    junction_anno = 'data/bam/{sample}/RSeQC/{sample}_junction_annotation.txt',
    junction_sat = 'data/bam/{sample}/RSeQC/{sample}.junctionSaturation_plot.r',
    read_GC = 'data/bam/{sample}/RSeQC/{sample}.GC.xls',
    dup_rate = 'data/bam/{sample}/RSeQC/{sample}.pos.DupRate.xls',
    RNA_frag_size = 'data/bam/{sample}/RSeQC/{sample}.RNA_fragment_size.txt'
  conda:
    'envs/RSeQC.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    """
    mkdir -p data/bam/{wildcards.sample}/RSeQC/
    bam_stat.py -i {input.bam} > {output.bam_stat}
    read_distribution.py -i {input.bam} -r {params.anno} > {output.read_dist}
    infer_experiment.py -i {input.bam} -r {params.anno} > {output.infer_exp}
    inner_distance.py -i {input.bam} -o {params.out_pref} -r {params.anno}
    junction_annotation.py -i {input.bam} -o {params.out_pref} -r {params.anno} 2>{output.junction_anno}
    junction_saturation.py -i {input.bam} -o {params.out_pref} -r {params.anno}
    read_GC.py -i {input.bam} -o {params.out_pref}
    read_duplication.py -i {input.bam} -o {params.out_pref}
    #read_NVC.py -i {input} -o {params.out_pref}
    #stread_quality.py -i {input} -o {params.out_pref}
    RNA_fragment_size.py -i {input} -r {params.anno} > {output.RNA_frag_size}
    #RPKM_saturation.py -i {input} -o {params.out_pref} -r {params.anno}
    #mismatch_profile.py -i {input} -o {params.out_pref}
    """

rule RSeQC_aggregate_sample:
  input:
    bam_stat = 'data/bam/{sample}/RSeQC/{sample}.bam_stat.txt',
    read_dist = 'data/bam/{sample}/RSeQC/{sample}.read_distribution.txt',
    infer_exp = 'data/bam/{sample}/RSeQC/{sample}.infer_experiment.txt',
    inner_dist = 'data/bam/{sample}/RSeQC/{sample}.inner_distance_freq.txt',
    junction_anno = 'data/bam/{sample}/RSeQC/{sample}_junction_annotation.txt',
    junction_sat = 'data/bam/{sample}/RSeQC/{sample}.junctionSaturation_plot.r',
    read_GC = 'data/bam/{sample}/RSeQC/{sample}.GC.xls',
    dup_rate = 'data/bam/{sample}/RSeQC/{sample}.pos.DupRate.xls',
    RNA_frag_size = 'data/bam/{sample}/RSeQC/{sample}.RNA_fragment_size.txt',
#    geneBody_cov = 'data/bam/{sample}/RSeQC/{sample}.geneBodyCoverage.txt',
    tin = 'data/bam/{sample}/RSeQC/{sample}.out.summary.txt',
    starlog = 'data/bam/{sample}/{sample}_Log.final.out'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  output:
    'data/bam/{sample}/RSeQC/multiqc_input_files.txt'
  shell:
    'ls {input} > {output}'

rule make_gtf_R_object:
  input:
    config['refgtf']
  params:
    scripts = config['scripts_dir']
  output:
    'resources/gtf.RDS'
  conda:
    'envs/make_gtf_R_object.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    'Rscript {params.scripts}/gtf.R {input} {output}'

### Only needed for gatk which I couldn't get to work. Consider deletion.
rule fasta_dict:
  input:
    config['reffa']
  output:
    reffa_dict
  conda:
    'envs/gatk.yaml'
  resources: ### Largest sample used max RSS 2.6G, 30 seconds 
    mem_mb=6000,
    runtime='5m'
  shell:
    "java -jar $CONDA_PREFIX/share/gatk4-4.6.2.0-1/gatk-package-4.6.2.0-local.jar CreateSequenceDictionary -R {input}" 

#Error: no valid ID found for GFF record
rule mod_gtf:
  input:
    refgtf = config['refgtf']
  output:
    'resources/ref.gtf'
  conda:
    'envs/gffread.yaml'
  shell:
    "gffread {input} -T -o {output}"

#rule make_bed_file_gatk:
#  input:
#    #refgtf = config['refgtf'],
#    refgtf = 'resources/ref.gtf',
#    reffa = config['reffa'],
#    reffai = config['reffa'] + '.fai'
#  output:
#    refbed
#  conda:
#    'envs/gatk.yaml'
#  resources: ### Largest sample used max RSS  
#    mem_mb=70000,
#    runtime='12h'
#  shell:
#    """
#    #gtf2bed < {input} > {output}
#    java -jar $CONDA_PREFIX/share/gatk4-4.6.2.0-1/gatk-package-4.6.2.0-local.jar GtfToBed -gtf-path {input.refgtf} -reference {input.reffa} -output {output} 
#    """

rule make_bed_file_agat:
  input:
    refgtf = config['refgtf'],
  output:
    refbed
  conda:
    'envs/agat.yaml'
  resources: ### Largest sample used max RSS 20G, 30 min 
    mem_mb=30000,
    runtime='2h'
  shell:
    """
    $CONDA_PREFIX/bin/agat_convert_sp_gff2bed.pl --gff {input.refgtf} -o {output}
    """

rule run_featureCounts:
  input:
    bams = expand('data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam', sample = samples['samp']),
    bais = expand('data/bam/{sample}/{sample}_Aligned.sortedByCoord.out.bam.bai', sample = samples['samp'])
  output:
    'data/counts/featureCounts.txt'
  conda:
    'envs/subread.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  params:
    ref = config['refgtf']
  shell:
    """
    mkdir -p data/counts/
    featureCounts -p --primary --largestOverlap -a {params.ref} -o {output} {input.bams}
    """

rule compile_QC_metrics:
  input:
    counts = 'data/counts/featureCounts.txt'
  params:
    scripts = config['scripts_dir'],
    covs = sample_sheet,
    bam_dir = 'data/bam/'
  output:
    'data/Covariates_QC_metrics.csv'
  conda:
    'envs/Compile_QC_metrics.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    'Rscript {params.scripts}/Compile_QC_metrics.R {params.covs} {params.bam_dir} {input} {output}'

rule filter_samples_raw:
  input:
    'data/counts/featureCounts.txt',
    'data/Covariates_QC_metrics.csv',
    'data/gtf.RDS',
    QC_specs['step1'],
  params:
    scripts = config['scripts_dir'],
    test = config['test'],
    strat = config['stratifications'],
    adjust = config['adjust'],
    batch = config['batch_candidates'],
    results_dir = results_dir,
    qc_file = config['QC_file']
  output:
    results_dir + 'QC/Covariates_QC_metrics_intermediate.csv',
    results_dir + 'counts/filteredCounts.txt',
    results_dir + 'QC/sample_filters.pdf',
    results_dir + 'QC/sample_filters.txt',
    results_dir + 'QC/feature_filters.txt',
    results_dir + 'QC/chr_dist.pdf'
  conda:
    'envs/Filters.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    """
    mkdir -p {params.results_dir}/QC/
    mkdir -p {params.results_dir}/counts/
    cp {params.qc_file} {params.results_dir}
    Rscript {params.scripts}/Filters.R {input} {output} '{params.test}' '{params.strat}' '{params.adjust}' '{params.batch}'
    """

rule Normalization:
  input:
    results_dir + 'counts/filteredCounts.txt',
    results_dir + 'QC/Covariates_QC_metrics_intermediate.csv'
  output:
    results_dir + 'counts/normalizedCounts.txt',
    results_dir + 'counts/normalizedCounts.RDS',
    results_dir + 'QC/normalization.pdf'
  params:
    scripts = config['scripts_dir'],
    test = config['test'],
    adjust = config['adjust'],
    batch = config['batch_candidates']
  conda:
    'envs/Normalization.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    """
    Rscript {params.scripts}/DESeq2_normalization.R {input} '{params.test}' '{params.adjust}' '{params.batch}' {output}
    """

rule filter_samples_norm:
  input:
    results_dir + 'counts/normalizedCounts.txt',
    results_dir + 'QC/Covariates_QC_metrics_intermediate.csv',
    QC_specs['step1']
  params:
    scripts = config['scripts_dir']
  output:
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
    results_dir + 'QC/PCA_filter.pdf',
    results_dir + 'QC/PCA_filter.csv'
  conda:
    'envs/PCA_filter.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/PCA_filter.R {input} {output}"

rule Evaluate_batch:
  input:
    results_dir + 'counts/normalizedCounts.txt',
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
  params:
    scripts = config['scripts_dir'],
    candidates = config['batch_candidates'],
    method = config['batch_method']
  output:
    results_dir + 'QC/batch_evaluation.txt',
    results_dir + 'QC/batch_evaluation.pdf'
  conda:
    'envs/Normalization.yaml' ### Uses the same libraries
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    """
    Rscript {params.scripts}/Batch_evaluation.R {input} '{params.candidates}' '{params.method}' {output}
    """

rule ComBat:
### 'samp' colum in samples, containing fastq file names without path, without extension and without R number info. Used in :
  input:
    results_dir + 'counts/normalizedCounts.txt',
    results_dir + 'counts/normalizedCounts.RDS',
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
    results_dir + 'QC/batch_evaluation.txt'
  params:
    scripts = config['scripts_dir'],
  output:
    results_dir + 'counts/finalCounts.txt',
    results_dir + 'counts/finalCounts.RDS'
  conda:
    'envs/ComBat.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    'Rscript {params.scripts}/ComBat.R {input} {output}'

#rule AppData:
#  input:
#    'data/counts/finalCounts.txt',
#    'data/Covariates_QC_metrics_filter.csv'
#  params:
#    scripts = config['scripts_dir'],
#  output:
#    'results/App.RData'
#  shell:
#    'Rscript {params.scripts}/Compile_AppData.R'

rule DESeq:
  input:
    results_dir + 'counts/finalCounts.txt',
    results_dir + 'counts/finalCounts.RDS',
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
    results_dir + 'QC/batch_evaluation.txt',
    'data/gtf.RDS'
  params:
    scripts = config['scripts_dir'],
    adjust = config['adjust']
  output:
    results_dir + '{test}/{strat}/DESeq2_results.txt',
    results_dir + '{test}/{strat}/DESeq2_results.pdf'
  conda:
    'envs/DESeq2.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  log: 
    results_dir + '{test}/{strat}/DESeq2_results.log'
  shell:
    """
    #mkdir -p 'results/{wildcards.test}/{wildcards.strat}/'
    Rscript {params.scripts}/DESeq2.R {input} '{wildcards.test}' '{params.adjust}' '{wildcards.strat}' {output} > {log}
    #Rscript {params.scripts}/DESeq2.R {input} '{wildcards.test}' '{params.adjust}' '{wildcards.strat}' {output}
    """

strats_str = ';'.join(strat_list),
rule DE_plots:
  input:
    results_dir + 'counts/finalCounts.txt',
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
    'data/gtf.RDS',
    [results_dir + "{test}/{strat}/DESeq2_results.txt".format(test = test, strat = strat) for test in tests for strat in strat_list] 
  params:
    scripts = config['scripts_dir'],
    strats = strats_str
  output:
    results_dir + '{test}_DE.pdf'
  conda:
    'envs/DESeq2_plots.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/DESeq2_plots.R {output} '{wildcards.test}' '{params.strats}' {input}"

rule make_DE_excel:
  input:
    [results_dir + "{test}/{strat}/DESeq2_results.txt".format(test = test, strat = strat) for test in tests for strat in strat_list]
  params:
    scripts = config['scripts_dir']
  output:
    results_dir + "{test}_DESeq2_p{pval}.xls",
    results_dir + "{test}_DESeq2_sig_p{pval}.xls"
  conda:
    'envs/Create_excel_output.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/Create_excel_output.R {output} {wildcards.pval} {input}"

rule GSEA:
  input:
    results_dir + '{test}/{strat}/DESeq2_results.txt',
    results_dir + 'counts/finalCounts.txt',
    "data/gtf.RDS"
  params:
    scripts = config['scripts_dir'],
    gmt = config['pathways'],
    species = config['species'],
    custom_sets = config['custom_sets']
  output:
    results_dir + '{test}/{strat}/fgsea_results.txt',
    results_dir + '{test}/{strat}/fgsea_results.RDS',
    results_dir + '{test}/{strat}/fgsea_results.pdf'
  conda:
    'envs/fgsea.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/fgsea.R {input} '{params.gmt}' '{params.species}' {output} {params.custom_sets}"

rule GSEA_plots:
  input:
    results_dir + 'counts/finalCounts.txt',
    results_dir + 'QC/Covariates_QC_metrics_filter.csv',
    'data/gtf.RDS',
    [results_dir + "{test}/{strat}/DESeq2_results.txt".format(test = test, strat = strat) for test in tests for strat in strat_list],
    [results_dir + "{test}/{strat}/fgsea_results.txt".format(test = test, strat = strat) for test in tests for strat in strat_list] 
  params:
    scripts = config['scripts_dir'],
    adjust = config['adjust'],
    gmt = config['pathways'],
    custom_sets = config['custom_sets'],
    strats = strats_str
  output:
    results_dir + '{test}_GSEA.pdf',
    directory(results_dir + '{test}_GSEA') 
  conda:
    'envs/GSEA_plots.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/GSEA_plots.R {output} {wildcards.test} '{params.gmt}' '{params.custom_sets}' '{params.strats}' {input}"

rule make_GSEA_excel:
  input:
    [results_dir + "{test}/{strat}/fgsea_results.txt".format(test = test, strat = strat) for test in tests for strat in strat_list]
  params:
    scripts = config['scripts_dir']
  output:
    results_dir + "{test}_GSEA.xls",
    results_dir + "{test}_GSEA_sig.xls"
  conda:
    'envs/Create_excel_output.yaml'
  resources: ### Largest sample used max RSS  
    mem_mb=70000,
    runtime='12h'
  shell:
    "Rscript {params.scripts}/Create_excel_output.R {output} 0.05 {input}"

