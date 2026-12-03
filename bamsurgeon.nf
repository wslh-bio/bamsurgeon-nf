/*
 * Define the `BAMSURGEON` process that runs bamsurgeon and emits mutated bam
 */
process BAMSURGEON {
    label 'process_single'

    container "quay.io/wslh-bioinformatics/bamsurgeon:1.4.1"

    input:
    tuple val(sample_id), path(bam)
    path vcf
    path reference
    val max_depth
    val vaf
    val seed

    output:
    tuple val(sample_id), path('*mutated*'), emit: mutated_bams

    script:
    """
    samtools index ${bam[0]}

    bwa index $reference

    bamsurgeon -p $task.cpus \\
      -v $vcf \\
      -f ${bam[0]} \\
      -r $reference \\
      -o ${sample_id}_mutated.bam \\
      --vaf $vaf \\
      --seed $seed
    #touch mutated.txt
    """
}

workflow {

  channel
    .fromFilePairs( "${params.bam_path}/*.bam", size: 1, checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find any BAM files in: ${params.bam_path}. Path must not end with /" }
    .set { bams_ch }

  channel
    .fromPath( "${params.vcf}", checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find VCF file in: ${params.vcf}." }
    .set { vcf_ch }

  channel
    .fromPath( "${params.reference}", checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find reference genome file in: ${params.reference}." }
    .set { reference_ch }

  mutated_bams_ch = BAMSURGEON(bams_ch,
    vcf_ch,
    reference_ch,
    params.vaf,
    params.seed)
}
