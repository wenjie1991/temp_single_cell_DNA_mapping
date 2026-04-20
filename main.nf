nextflow.enable.dsl = 2

def normalizeSampleId(String rawSampleId) {
    rawSampleId.replaceFirst(/^ID:/, '')
}

def resolveInputFile(File baseDir, String rawPath) {
    def candidate = new File(rawPath)
    def resolved = candidate.isAbsolute() ? candidate : new File(baseDir, rawPath)
    resolved.canonicalFile
}

def loadManifestRows(Object sampleTableParam) {
    def sampleTable = file(sampleTableParam, checkIfExists: true).toFile().canonicalFile
    def manifestDir = sampleTable.parentFile ?: new File('.').canonicalFile
    def rows = []

    sampleTable.eachLine { line, lineNumber ->
        def trimmed = line.trim()
        if (!trimmed || trimmed.startsWith('#')) {
            return
        }

        def cols = trimmed.split(/\t/)
        if (cols.size() < 3) {
            error "Invalid sample table row ${lineNumber} in ${sampleTable}: expected 3 tab-separated columns, found ${cols.size()}"
        }

        def sample = normalizeSampleId(cols[2].trim())
        if (!sample) {
            error "Invalid sample identifier on row ${lineNumber} in ${sampleTable}"
        }

        def read1 = resolveInputFile(manifestDir, cols[0].trim())
        def read2 = resolveInputFile(manifestDir, cols[1].trim())

        if (!read1.exists()) {
            error "FASTQ R1 not found for sample ${sample}: ${read1}"
        }
        if (!read2.exists()) {
            error "FASTQ R2 not found for sample ${sample}: ${read2}"
        }

        rows << [
            sample: sample,
            read1 : file(read1.path, checkIfExists: true),
            read2 : file(read2.path, checkIfExists: true),
        ]
    }

    if (!rows) {
        error "No samples were found in ${sampleTable}"
    }

    rows
}

def extractSampleFromSplitBam(bamPath) {
    def bamName = bamPath.getFileName().toString()
    def prefix = "${params.run_name}Aligned.sortedByCoord.out_"
    if (!bamName.startsWith(prefix) || !bamName.endsWith('.bam')) {
        error "Could not derive sample name from split BAM: ${bamName}"
    }

    bamName.substring(prefix.length(), bamName.length() - '.bam'.length())
}

process FASTQC {
    tag "${sample}:${read.simpleName}"
    publishDir "${params.output_prefix}/fastqc_${params.run_name}", mode: 'copy'
    conda 'envs/fastqc.yaml'

    input:
    tuple val(sample), path(read)

    output:
    path('*_fastqc.html'), emit: fastqc_html
    path('*_fastqc.zip'), emit: fastqc_zip

    script:
    """
    fastqc \\
        --threads ${task.cpus} \\
        --outdir . \\
        --format fastq \\
        ${read}
    """
}

process STAR_ALIGN {
    tag "${params.run_name}"
    publishDir "${params.output_prefix}/STAR_out", mode: 'copy'
    conda 'envs/star.yaml'

    input:
    val manifestLines
    val genomeDir

    output:
    path("${params.run_name}Aligned.sortedByCoord.out.bam"), emit: bam

    script:
    def manifestText = manifestLines.join('\n') + '\n'
    """
    cat > star_manifest.tsv <<'EOF'
    ${manifestText}
    EOF

    STAR --genomeDir ${genomeDir} \\
         --readFilesManifest star_manifest.tsv \\
         --runThreadN ${task.cpus} \\
         --runMode alignReads \\
         --outFileNamePrefix ${params.run_name} \\
         --readFilesCommand zcat \\
         --runDirPerm All_RWX \\
         --outSAMtype BAM SortedByCoordinate \\
         --outFilterMultimapNmax 1 \\
         --outSAMattributes RG
    """.stripIndent()
}

process SPLIT_BAM {
    tag "${params.run_name}"
    publishDir "${params.output_prefix}/split_bam_${params.run_name}", mode: 'copy'
    conda 'envs/samtools.yaml'

    input:
    path bam

    output:
    path("${params.run_name}Aligned.sortedByCoord.out_*.bam"), emit: bam
    path("${params.run_name}Aligned.sortedByCoord.out_*.bam.*"), optional: true, emit: bam_index

    script:
    """
    samtools split -d RG ${bam} -@ ${task.cpus} \\
        --verbosity 2 \\
        -f '${params.run_name}Aligned.sortedByCoord.out_%!.bam' \\
        --write-index
    """
}

process MARKDUP_SORT {
    tag "${sample}"
    publishDir "${params.output_prefix}/markdup_bam_${params.run_name}", mode: 'copy'
    conda 'envs/samtools.yaml'

    input:
    tuple val(sample), path(bam)

    output:
    tuple val(sample), path("${sample}_rmdup.bam"), path("${sample}_rmdup.bam.bai"), emit: bam_bundle

    script:
    """
    samtools sort -n ${bam} -O SAM -m ${params.memory.per_thread} -@ ${task.cpus} \\
        | samtools fixmate -O SAM -m -@ ${task.cpus} - - \\
        | samtools sort -O SAM -m ${params.memory.per_thread} -@ ${task.cpus} - \\
        | samtools addreplacerg -@ ${task.cpus} -w \\
            -r "ID:${sample}\\tSM:${sample}\\tPL:ILLUMINA" -O SAM -o - - \\
        | samtools markdup -@ ${task.cpus} - ${sample}_rmdup.bam

    samtools index -@ ${task.cpus} ${sample}_rmdup.bam
    """
}

process BAM_TO_BED {
    tag "${sample}"
    publishDir "${params.output_prefix}/bed_${params.run_name}", mode: 'copy'
    conda 'envs/bedtools.yaml'

    input:
    tuple val(sample), path(bam)

    output:
    path("${sample}_rmdup.bam.bed"), emit: bed

    script:
    """
    samtools view -bF 0x400 ${bam} \\
        | bedtools bamtobed -i - > ${sample}_rmdup.bam.bed
    """
}

process QUALIMAP_BAMQC {
    tag "${sample}"
    publishDir "${params.output_prefix}/qualimap_${params.run_name}", mode: 'copy'
    conda 'envs/qualimap.yaml'

    input:
    tuple val(sample), path(bam)

    output:
    path("${sample}_rmdup"), emit: report_dir

    script:
    """
    mkdir -p ${sample}_rmdup
    JAVA_TOOL_OPTIONS=-Djava.awt.headless=true \\
    qualimap bamqc -nt ${task.cpus} -bam ${bam} \\
        -outdir ${sample}_rmdup \\
        --java-mem-size=${params.memory.per_thread}
    """
}

process MULTIQC_FASTQC {
    tag "${params.run_name}"
    publishDir "${params.output_prefix}", mode: 'copy'
    conda 'envs/multiqc.yaml'

    input:
    path fastqcArtifacts

    output:
    path("multiqc_fastqc_${params.run_name}.html"), emit: report

    script:
    """
    multiqc . --force -o . --filename multiqc_fastqc_${params.run_name}.html
    """
}

process MULTIQC_QUALIMAP {
    tag "${params.run_name}"
    publishDir "${params.output_prefix}", mode: 'copy'
    conda 'envs/multiqc.yaml'

    input:
    path qualimapReports

    output:
    path("multiqc_qualimap_${params.run_name}.html"), emit: report

    script:
    """
    multiqc . --force -o . --filename multiqc_qualimap_${params.run_name}.html
    """
}

workflow {
    if (!params.sample_table) {
        error "Missing required parameter: sample_table"
    }
    if (!params.genome_dir) {
        error "Missing required parameter: genome_dir"
    }

    def manifestRows = loadManifestRows(params.sample_table)
    def genomeDir = file(params.genome_dir, checkIfExists: true).toFile().canonicalPath
    def starManifestLines = manifestRows.collect { row ->
        "${row.read1}\t${row.read2}\tID:${row.sample}"
    }

    Channel
        .fromList(manifestRows)
        .map { row -> tuple(row.sample, row.read1, row.read2) }
        .set { sampleFastqs }

    fastqcReads = sampleFastqs.flatMap { sample, read1, read2 ->
        [tuple(sample, read1), tuple(sample, read2)]
    }

    fastqcResults = FASTQC(fastqcReads)
    starResults = STAR_ALIGN(Channel.value(starManifestLines), Channel.value(genomeDir))
    splitResults = SPLIT_BAM(starResults.bam)

    splitBams = splitResults.bam.map { bam ->
        tuple(extractSampleFromSplitBam(bam), bam)
    }

    dedupResults = MARKDUP_SORT(splitBams)
    dedupBams = dedupResults.bam_bundle.map { sample, bam, bai ->
        tuple(sample, bam)
    }

    BAM_TO_BED(dedupBams)
    qualimapResults = QUALIMAP_BAMQC(dedupBams)
    MULTIQC_FASTQC(fastqcResults.fastqc_zip.collect())
    MULTIQC_QUALIMAP(qualimapResults.report_dir.collect())
}
