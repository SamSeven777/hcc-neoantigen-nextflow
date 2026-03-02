// Enable modern Nextflow syntax
nextflow.enable.dsl = 2

// --- Processes ---

process FASTP {
    tag "${meta.id}_${meta.assay}"
    label 'process_low'
    publishDir "${params.outdir}/qc/fastp/${meta.assay}", mode: 'copy'

    input:
    tuple val(meta), path(reads)   // reads is expected to be a single-end FASTQ(.gz)

    output:
    tuple val(meta), path("${meta.id}.${meta.assay}.trimmed.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.${meta.assay}.fastp.html"), emit: html
    tuple val(meta), path("${meta.id}.${meta.assay}.fastp.json"), emit: json

    script:
    // guardrail for mixed-omics pipelines: this process is only for single-end reads
    def inFastq = (reads instanceof List) ? reads[0] : reads

    """
    fastp \\
      --in1 ${inFastq} \\
      --out1 ${meta.id}.${meta.assay}.trimmed.fastq.gz \\
      --thread ${task.cpus} \\
      --length_required ${params.fastp_min_length ?: 20} \\
      --qualified_quality_phred ${params.fastp_min_qual ?: 20} \\
      --html ${meta.id}.${meta.assay}.fastp.html \\
      --json ${meta.id}.${meta.assay}.fastp.json
    """
}

process ALIGN_RNA_STAR {
    // Labels
    tag "${meta.id}"
    label 'process_high'

    publishDir "${params.outdir}/aligned/rna", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path star_index

    output:
    tuple val(meta), path("*_Aligned.sortedByCoord.out.bam"), path("*.bai"), emit: bam
    path "*Log.final.out", emit: log

    script:
    def input_reads = meta.single_end ? reads[0] : "${reads[0]} ${reads[1]}"
    """
    STAR \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${star_index} \\
        --readFilesIn ${input_reads} \\
        --readFilesCommand zcat \\
        --outFileNamePrefix ${meta.id}_RNA_ \\
        --outSAMtype BAM SortedByCoordinate \\
        --outSAMattrRGline ID:${meta.id} SM:${meta.id} PL:ILLUMINA \\
        --twopassMode Basic \\
        --limitBAMsortRAM ${task.memory.toBytes()}

    # Index the resulting BAM file
    samtools index ${meta.id}_RNA_Aligned.sortedByCoord.out.bam
    """
}

process DEPLETE_RRNA_MITO_BOWTIE2 {
    tag "${meta.id}_${meta.assay ?: 'na'}"
    label 'process_medium'

    publishDir "${params.outdir}/depleted_fastq/${meta.assay}", mode: 'copy'

    input:
    tuple val(meta), path(reads)
    path index_dir  // Staging the directory containing .bt2 files

    output:
    tuple val(meta), path("${meta.id}.${meta.assay}.rrna_mito_depleted.fastq.gz"), emit: depleted_fastq
    path "*.bowtie2.log.txt", emit: log

    script:
    // Ensure the prefix matches the actual filenames inside your index directory
    def index_prefix = "${index_dir}/human_rrna_mt"
    """
    # Align to rRNA+mito index. 
    # --un-gz captures reads that DO NOT align (the ones we want to keep).
    bowtie2 \\
        -p ${task.cpus} \\
        -x ${index_prefix} \\
        -U ${reads} \\
        --un-gz ${meta.id}.${meta.assay}.rrna_mito_depleted.fastq.gz \\
        2> ${meta.id}.${meta.assay}.bowtie2.log.txt > /dev/null
    """
}

process ALIGN_RIBO_STAR {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/aligned/ribo", mode: 'copy'

    input:
    tuple val(meta), path(depleted_reads)
    path star_index

    output:
    tuple val(meta), path("*_Aligned.sortedByCoord.out.bam"), path("*.bai"), emit: bam
    path "*Log.final.out", emit: log

    script:
    // Strict short-read mapping for Ribo-seq.
    """
    STAR \\
        --runThreadN ${task.cpus} \\
        --genomeDir ${star_index} \\
        --readFilesIn ${depleted_reads} \\
        --readFilesCommand zcat \\
        --outFileNamePrefix ${meta.id}_Ribo_ \\
        --outSAMtype BAM SortedByCoordinate \\
        --alignEndsType EndToEnd \\
        --outFilterMismatchNmax 1 \\
        --outFilterMultimapNmax 1 \\
        --limitBAMsortRAM ${task.memory.toBytes()}

    samtools index ${meta.id}_Ribo_Aligned.sortedByCoord.out.bam
    """
}

process MARK_DUPLICATES_GATK {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*_md.bam"), path("*_md.bai"), emit: bam
    path "*_metrics.txt", emit: metrics

    script:
    """
    gatk MarkDuplicates \\
        -I ${bam} \\
        -O ${meta.id}_md.bam \\
        -M ${meta.id}_metrics.txt \\
        --CREATE_INDEX true
    """
}

process SPLIT_NCIGAR_READS_GATK {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/aligned/rna_cleaned", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*_split.bam"), path("*_split.bai"), emit: bam

    script:
    """
    gatk SplitNCigarReads \\
        -R ${fasta} \\
        -I ${bam} \\
        -O ${meta.id}_split.bam
    """
}

process MUTECT2_GATK {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/variants/mutect2", mode: 'copy'

    input:
    tuple val(meta), path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai), val(normal_sample_name)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*_somatic.vcf.gz"), path("*_somatic.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk Mutect2 \\
        -R ${fasta} \\
        -I ${tumor_bam} \\
        -I ${normal_bam} \\
        -normal ${normal_sample_name} \\
        -O ${meta.id}_somatic_mutations.vcf.gz
    """
}

process HLA_TYPING_OPTITYPE {
    tag "${meta.patient}"
    label 'process_medium'
    publishDir "${params.outdir}/hla_typing", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*_result.tsv"), emit: hla

    script:
    def optitype_input = meta.single_end ? "-i ${reads[0]}" : "-i ${reads[0]} ${reads[1]}"
    """
    OptiTypePipeline.py \\
        ${optitype_input} \\
        --rna \\
        --outdir . \\
        --prefix ${meta.patient}_OptiType
    """
}

process CALL_ACTIVE_ORFS_RIBOTRICER {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/translated_orfs", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path ribotricer_index

    output:
    tuple val(meta), path("*_translating_ORFs.tsv"), emit: orfs
    path "*_metaplots.pdf", emit: plots

    script:
    """
    ribotricer detect-orfs \\
        --bam ${bam} \\
        --ribotricer_index ${ribotricer_index} \\
        --prefix ${meta.id} \\
        --read_lengths 28,29,30,31,32 \\
        --phase_score_cutoff 0.44
    """
}

process PARSE_HLA_OPTITYPE {
    tag "${meta.patient}"
    label 'process_low'

    input:
    tuple val(meta), path(hla_tsv)

    output:
    tuple val(meta), path("*_alleles.txt"), emit: alleles

    script:
    """
    # Extract six class-I alleles from the first data row.
    awk 'NR==2 {print \$2","\$3","\$4","\$5","\$6","\$7}' ${hla_tsv} | sed 's/\\*/\\*/g' > ${meta.patient}_alleles.txt
    """
}

process FILTER_VCF_BY_RIBO {
    tag "${meta.patient}"
    label 'process_low'

    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple val(meta_ribo), path(translating_orfs)

    output:
    tuple val(meta), path("*_translated.vcf"), emit: translated_vcf

    script:
    """
    # Convert RiboTricer TSV to BED.
    awk 'NR>1 {print \$1"\\t"\$4"\\t"\$5"\\t"\$2}' ${translating_orfs} > active_orfs.bed

    # Intersect somatic VCF with active ORFs.
    bedtools intersect -a ${vcf} -b active_orfs.bed -u -header > ${meta.id}_translated.vcf
    """
}

process PREDICT_NEOANTIGENS_PVACSEQ {
    tag "${meta.patient}"
    label 'process_medium'
    publishDir "${params.outdir}/neoantigens", mode: 'copy'

    input:
    tuple val(meta), path(filtered_vcf)
    path hla_txt
    val normal_sample_name

    output:
    tuple val(meta), path("${meta.patient}_pVACseq_results/*"), emit: neoantigens

    script:
    """
    # Read parsed HLA alleles.
    ALLELES=\$(cat ${hla_txt})

    # Run pVACseq with NetMHCpan.
    pvacseq run \\
        ${filtered_vcf} \\
        ${meta.id} \\
        \${ALLELES} \\
        NetMHCpan \\
        ${meta.patient}_pVACseq_results \\
        -e ${params.epitope_lengths.join(',')} \\
        -b ${params.binding_threshold} \\
        --normal-sample-name ${normal_sample_name} \\
        --threads ${task.cpus}
    """
}

// --- Workflow ---

workflow {
    // 1) Initialize reference channels.
    star_index_rna_ch = Channel.fromPath(params.star_index_rna)
    star_index_ribo_ch = Channel.fromPath(params.star_index_ribo)
    rrna_mito_index_ch = Channel.fromPath(params.rrna_mito_index ?: params.rrna_index)
    ribotricer_index_ch = Channel.fromPath(params.ribotricer_index)
    fasta_ch = Channel.fromPath(params.fasta)
    fai_ch = Channel.fromPath(params.fasta_fai)
    dict_ch = Channel.fromPath(params.fasta_dict)

    // 2) Build input channels from the samplesheet.
    Channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row ->
            def meta = [id: "${row.patient_id}_${row.status}", patient: row.patient_id, tissue: row.status]
            def rna_r1 = file("${params.fastq_dir}/${row.rna_fastq_1}")
            def ribo_reads = file("${params.fastq_dir}/${row.ribo_fastq}")

            def rna_reads
            if (row.rna_fastq_2) {
                meta.single_end = false
                def rna_r2 = file("${params.fastq_dir}/${row.rna_fastq_2}")
                rna_reads = [ rna_r1, rna_r2 ]
            } else {
                meta.single_end = true
                rna_reads = [ rna_r1 ]
            }

            return tuple(meta, rna_reads, ribo_reads)
        }
        .multiMap { meta, rna, ribo ->
            rna_ch: tuple(meta, rna)
            ribo_ch: tuple(meta, ribo)
        }
        .set { inputs }

    // --------------------------------------------------------
    // TRACK 0: FASTP Preprocessing (single-end RNA/Ribo)
    // --------------------------------------------------------
    inputs.rna_ch
        .map { meta, reads ->
            def in_fastq = (reads instanceof List) ? reads[0] : reads
            tuple(meta + [assay: 'rna'], in_fastq)
        }
        .set { fastp_rna_in_ch }

    inputs.ribo_ch
        .map { meta, read ->
            tuple(meta + [assay: 'ribo'], read)
        }
        .set { fastp_ribo_in_ch }

    FASTP(fastp_rna_in_ch.mix(fastp_ribo_in_ch))

    FASTP.out.reads
        .filter { meta, fastq -> meta.assay == 'rna' }
        .map { meta, fastq ->
            def clean_meta = [:] + meta
            tuple(clean_meta, fastq)
        }
        .set { rna_trimmed_ch }

    FASTP.out.reads
        .filter { meta, fastq -> meta.assay == 'ribo' }
        .map { meta, fastq ->
            def clean_meta = [:] + meta
            tuple(clean_meta, fastq)
        }
        .set { ribo_trimmed_ch }
    
    // --------------------------------------------------------
    // TRACK 0.5: rRNA+mito Depletion (before STAR for RNA and Ribo)
    // --------------------------------------------------------

    DEPLETE_RRNA_MITO_BOWTIE2(rna_trimmed_ch.mix(ribo_trimmed_ch), rrna_mito_index_ch.first())

    DEPLETE_RRNA_MITO_BOWTIE2.out.depleted_fastq
        .filter { meta, fastq -> meta.assay == 'rna' }
        .map { meta, fastq ->
            def clean_meta = [:] + meta
            clean_meta.remove('assay')
            tuple(clean_meta, fastq)
        }
        .set { rna_depleted_ch }

    DEPLETE_RRNA_MITO_BOWTIE2.out.depleted_fastq
        .filter { meta, fastq -> meta.assay == 'ribo' }
        .map { meta, fastq ->
            def clean_meta = [:] + meta
            clean_meta.remove('assay')
            tuple(clean_meta, fastq)
        }
        .set { ribo_depleted_ch }

    // --------------------------------------------------------
    // TRACK 1: RNA-Seq Processing
    // --------------------------------------------------------
    ALIGN_RNA_STAR(rna_depleted_ch, star_index_rna_ch.first())
    MARK_DUPLICATES_GATK(ALIGN_RNA_STAR.out.bam)
    SPLIT_NCIGAR_READS_GATK(
        MARK_DUPLICATES_GATK.out.bam,
        fasta_ch.first(),
        fai_ch.first(),
        dict_ch.first()
    )

    // --------------------------------------------------------
    // TRACK 2: Ribo-Seq Processing
    // --------------------------------------------------------
    ALIGN_RIBO_STAR(ribo_depleted_ch, star_index_ribo_ch.first())

    
    // Call actively translating ORFs.
    CALL_ACTIVE_ORFS_RIBOTRICER(ALIGN_RIBO_STAR.out.bam, ribotricer_index_ch.first())

    // --------------------------------------------------------
    // TRACK 3: Pair Tumor/Normal & Call Somatic Variants
    // --------------------------------------------------------

    SPLIT_NCIGAR_READS_GATK.out.bam
        .map { meta, bam, bai -> tuple(meta.patient, meta, bam, bai) }
        .groupTuple(by: 0)
        .map { patient_id, metas, bams, bais ->
            def tumor_idx = metas.findIndexOf { it.tissue == 'tumor' }
            def normal_idx = metas.findIndexOf { it.tissue == 'normal' }

            def tumor_bam = bams[tumor_idx]
            def tumor_bai = bais[tumor_idx]
            def normal_bam = bams[normal_idx]
            def normal_bai = bais[normal_idx]

            def normal_name = metas[normal_idx].id
            def pair_meta = [id: patient_id, patient: patient_id]

            return tuple(pair_meta, tumor_bam, tumor_bai, normal_bam, normal_bai, normal_name)
        }
        .set { mutect2_input_ch }

    MUTECT2_GATK(mutect2_input_ch, fasta_ch.first(), fai_ch.first(), dict_ch.first())

    // --------------------------------------------------------
    // TRACK 4: Immune Profiling (HLA Typing)
    // --------------------------------------------------------

    inputs.rna_ch
        .filter { meta, reads -> meta.tissue == 'normal' }
        .set { normal_rna_ch }

    HLA_TYPING_OPTITYPE(normal_rna_ch)

    // --------------------------------------------------------
    // TRACK 5: The Grand Convergence (Neoantigen Prediction)
    // --------------------------------------------------------

    PARSE_HLA_OPTITYPE(HLA_TYPING_OPTITYPE.out.hla)

    CALL_ACTIVE_ORFS_RIBOTRICER.out.orfs
        .filter { meta, orfs -> meta.tissue == 'tumor' }
        .map { meta, orfs -> tuple(meta.patient, meta, orfs) }
        .set { tumor_ribo_ch }

    MUTECT2_GATK.out.vcf
        .map { meta, vcf, tbi -> tuple(meta.patient, meta, vcf, tbi) }
        .join(tumor_ribo_ch, by: 0)
        .map { patient, meta_vcf, vcf, tbi, meta_ribo, orfs ->
            tuple(meta_vcf, vcf, tbi, meta_ribo, orfs)
        }
        .set { vcf_ribo_intersect_ch }

    FILTER_VCF_BY_RIBO(
        vcf_ribo_intersect_ch.map { it -> tuple(it[0], it[1], it[2]) },
        vcf_ribo_intersect_ch.map { it -> tuple(it[3], it[4]) }
    )

    FILTER_VCF_BY_RIBO.out.translated_vcf
        .map { meta, vcf -> tuple(meta.patient, meta, vcf) }
        .join(PARSE_HLA_OPTITYPE.out.alleles.map { meta, alleles -> tuple(meta.patient, alleles) }, by: 0)
        .set { pvacseq_input_ch }

    PREDICT_NEOANTIGENS_PVACSEQ(
        pvacseq_input_ch.map { patient, meta, vcf, alleles -> tuple(meta, vcf) },
        pvacseq_input_ch.map { patient, meta, vcf, alleles -> alleles },
        "normal"
    )
}