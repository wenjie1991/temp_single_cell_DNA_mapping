##############################################################################
#  Snakefile – KO52 RNA‑seq QC pipeline (STAR → split → dedup → BED → QC)   #
##############################################################################

import os, re, csv, pathlib, textwrap
configfile: "config.yaml"

# --------------------------------------------------------------------------- #
#  Helpers                                                                    #
# --------------------------------------------------------------------------- #
OUT  = config["output_prefix"]
RUN  = config["run_name"]
FASTQC_DIR        = f"{OUT}/fastqc_{RUN}"
RG_BAM_DIR        = f"{OUT}/split_bam_{RUN}"
DEDUP_BAM_DIR     = f"{OUT}/markdup_bam_{RUN}"
BED_DIR           = f"{OUT}/bed_{RUN}"
QUALIMAP_DIR      = f"{OUT}/qualimap_{RUN}"
FASTQC_MQC   = f"{OUT}/multiqc_fastqc_{RUN}.html"
QUALIMAP_MQC = f"{OUT}/multiqc_qualimap_{RUN}.html"

# Collect sample IDs *once* so Snakemake knows every rule’s concrete targets.
def read_sample_ids(manifest):
    """third column assumed to contain sample IDs"""
    with open(manifest) as fh:
        rdr = csv.reader(fh, delimiter='\t')
        sample_ids = [row[2] for row in rdr if row]
        sample_ids = [re.sub(r"^ID:", "", s) for s in sample_ids]
        return sample_ids

def read_fastq1(fastq1):
    """returns a list of fastq1 files"""
    with open(fastq1) as fh:
        rdr = csv.reader(fh, delimiter='\t')
        fastq1_files = [row[0] for row in rdr if row]
        return fastq1_files

def read_fastq2(fastq2):
    """returns a list of fastq2 files"""
    with open(fastq2) as fh:
        rdr = csv.reader(fh, delimiter='\t')
        fastq2_files = [row[0] for row in rdr if row]
        return fastq2_files

SAMPLES = read_sample_ids(config["sample_table"])
FASTQ1  = read_fastq1(config["sample_table"])
FASTQ2  = read_fastq2(config["sample_table"])

from pathlib import Path

def bam_for_sample(wc):
    ckpt = checkpoints.split_bam.get()       # the directory now exists
    pat  = f"{RUN}Aligned.sortedByCoord.out_{wc.sample}.bam"
    bam  = Path(ckpt.output[0]) / pat
    if not bam.exists():
        raise ValueError(f"{bam} not found after split_bam checkpoint")
    return bam


##############################################################################
rule all:
    input:
        # Final QC HTML reports for every deduplicated BAM
        expand(f"{QUALIMAP_DIR}/{{s}}_rmdup/qualimapReport.html", s=SAMPLES),
        # BED files (post‑dup‑removal, unique reads only)
        expand(f"{BED_DIR}/{{s}}_rmdup.bam.bed",               s=SAMPLES)

##############################################################################
# 0│ FastQC quality check  ------------------------------------------------- #
##############################################################################
rule fastqc:
    threads: 1
    conda: "envs/fastqc.yaml"
    input:
        fastq1=FASTQ1,
        fastq2=FASTQ2
    output:
        fastqc_dir=directory(FASTQC_DIR)
    shell:
        """
        mkdir -p {output.fastqc_dir}
        fastqc --threads {threads} \
            --outdir {output.fastqc_dir} \
            --format fastq \
            --extract \
            {input.fastq1} {input.fastq2}
        """
##############################################################################
# 1│ STAR alignment  --> one merged, coordinate‑sorted BAM
##############################################################################
rule star_align:
    threads: config["threads"]["star"]
    conda:   "envs/star.yaml"
    input:
        genome_dir   = config["genome_dir"],
        manifest     = config["sample_table"]
    output:
        bam = temp(f"{OUT}/STAR_out/{RUN}Aligned.sortedByCoord.out.bam")
    params:
        prefix       = f"{OUT}/STAR_out/{RUN}",
        mmapNmax     = 1
    shell: textwrap.dedent("""
        STAR --genomeDir {input.genome_dir} \
             --readFilesManifest {input.manifest} \
             --runThreadN {threads} \
             --runMode alignReads \
             --outFileNamePrefix {params.prefix} \
             --readFilesCommand zcat \
             --runDirPerm All_RWX \
             --outSAMtype BAM SortedByCoordinate \
             --outFilterMultimapNmax {params.mmapNmax} \
             --outSAMattributes RG
    """)

##############################################################################
# 2│ Split by read‑group (creates many RG‑BAMs)   ▸ checkpoint = dynamic!
##############################################################################
checkpoint split_bam:
    threads: config["threads"]["samtools"]
    conda:   "envs/samtools.yaml"
    input:   rules.star_align.output.bam
    output:  directory(RG_BAM_DIR)
    shell: textwrap.dedent("""
        mkdir -p {output}
        samtools split -d RG {input} -@{threads} \
            --verbosity 2 \
            -f "{output}/%*_%!.%." \
            --write-index
    """)

##############################################################################
# Helper: collect actual files emitted by the checkpoint
##############################################################################
def split_bams(wildcards):
    ckpt = checkpoints.split_bam.get(**wildcards)
    return list(pathlib.Path(ckpt.output[0]).glob("*.bam"))

##############################################################################
# 3│ Sort, set RG, remove duplicates  (per sample)
##############################################################################
rule markdup_sort:
    threads: config["threads"]["samtools"]
    conda:   "envs/samtools.yaml"
    input:
        bam = bam_for_sample
    output:
        bam = f"{DEDUP_BAM_DIR}/{{sample}}_rmdup.bam",
        bai = f"{DEDUP_BAM_DIR}/{{sample}}_rmdup.bam.bai"
    resources:
        mem_mb = int(config["threads"]["samtools"])*5000
    shell: textwrap.dedent(r"""
        sample_id="{wildcards.sample}"
        tmp="{DEDUP_BAM_DIR}/$sample_id.tmp.bam"
        mkdir -p {DEDUP_BAM_DIR}

        samtools sort -n {input.bam} -O SAM -@ {threads} \
        | samtools fixmate  -O SAM -m -@ {threads} - - \
        | samtools sort     -O SAM -@ {threads} - \
        | samtools addreplacerg -@ {threads} -w \
            -r "ID:$sample_id	SM:$sample_id	PL:ILLUMINA" -O SAM -o - - \
        | samtools markdup  -@ {threads} - {output.bam}

        samtools index -@ {threads} {output.bam}
    """)

##############################################################################
# 4│ BAM → BED (filter duplicates flag)  ------------------------------------ #
##############################################################################
rule bam_to_bed:
    threads: 1
    conda:   "envs/bedtools.yaml"
    input:
        bam = rules.markdup_sort.output.bam
    output:
        bed = f"{BED_DIR}/{{sample}}_rmdup.bam.bed"
    shell: textwrap.dedent("""
        mkdir -p {BED_DIR}
        samtools view -bF 0x400 {input.bam} \
        | bedtools bamtobed -i - > {output.bed}
    """)

##############################################################################
# 5│ Qualimap QC  ----------------------------------------------------------- #
##############################################################################
rule qualimap_bamqc:
    threads: config["threads"]["samtools"]
    conda:   "envs/qualimap.yaml"
    input:
        bam = rules.markdup_sort.output.bam
    output:
        html = f"{QUALIMAP_DIR}/{{sample}}_rmdup/qualimapReport.html"
    params:
        outdir = lambda wc: f"{QUALIMAP_DIR}/{wc.sample}_rmdup",
        mem    = config["memory"]["per_thread"]
    shell: textwrap.dedent("""
        mkdir -p {params.outdir}
        JAVA_TOOL_OPTIONS=-Djava.awt.headless=true \
        qualimap bamqc -nt {threads} -bam {input.bam} \
            -outdir {params.outdir} \
            --java-mem-size={params.mem}
    """)

##############################################################################
# 6│ multiqc  --------------------------------------------------------------  #
##############################################################################
rule multiqc_fastqc:
    conda: "envs/multiqc.yaml"
    input:
        FASTQC_DIR          # <‑‑ the whole directory is enough
    output:
        FASTQC_MQC
    shell:
        """
        multiqc {input} -o {OUT} --filename $(basename {FASTQC_MQC})
        """

rule multiqc_qualimap:
    conda: "envs/multiqc.yaml"
    input:
        QUALIMAP_DIR
    output:
        QUALIMAP_MQC
    shell:
        """
        multiqc {input} -o {OUT} --filename $(basename {QUALIMAP_MQC}) 
        """


