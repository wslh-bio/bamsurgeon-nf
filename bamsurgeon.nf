process VARIANTBAM {
    label 'process_single'

    container "quay.io/wslh-bioinformatics/variantbam"

    input:
    tuple val(sample_id), path(bam)
    val coverage

    output:
    tuple val(sample_id), path('*.sam'), emit: subsampled_sams

    script:
    """
    variant ${bam} -m ${coverage} -o ${sample_id}_${coverage}X.sam -v
    """
}

process VARIANTSAM_TO_BAM {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(subsampled_sam)
    val coverage

    output:
    tuple val(sample_id), path('*.sorted.bam'), emit: subsampled_bams

    script:
    """
    samtools view -b -o ${sample_id}_${coverage}X.bam ${subsampled_sam}
    samtools sort -o ${sample_id}_${coverage}X.sorted.bam ${sample_id}_${coverage}X.bam
    """
}

process EXTRACT_REGION {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(subsampled_bam), val(variant)

    output:
    tuple val(sample_id), path('*_extracted.sorted.bam'), val(variant), emit: extracted_regions

    script:
    def genome = variant.genome ?: "${variant.genome}"
    def start = variant.start ?: "${variant.start}"
    def stop = variant.stop ?: "${variant.stop}"
    def info = variant.info ?: "${variant.info}"
    def pos = variant.pos ?: "${variant.pos}"
    """
    samtools index ${subsampled_bam}
    samtools view -b ${subsampled_bam} ${genome}:${start}-${stop} -o ${info}-${pos}_extracted.sorted.bam
    """
}

process EXCLUDE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(bam), val(variant)

    output:
    tuple val(sample_id), path('*_excluded.bam'), val(variant), emit: EXCLUDE_REGIONS
    path('*.bed'), emit: bed_files

    script:
    def genome = variant.genome ?: "${variant.genome}"
    def start = variant.start ?: "${variant.start}"
    def stop = variant.stop ?: "${variant.stop}"
    def info = variant.info ?: "${variant.info}"
    def pos = variant.pos ?: "${variant.pos}"
    """
    ref=\$(samtools view ${bam} | cut -f3 | head -1)
    echo -e "\$ref\\t${start}\\t${stop}" > ${info}.bed
    samtools view -b -L ${info}.bed -U ${sample_id}_${info}_excluded.bam ${bam} > /dev/null
    """
}

process MERGE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(exclude), path(include), val(variant)

    output:
    tuple val(sample_id), path('*.sorted.bam'), emit: subsampled_bams

    script:
    def genome = variant.genome ?: "${variant.genome}"
    def start = variant.start ?: "${variant.start}"
    def stop = variant.stop ?: "${variant.stop}"
    def info = variant.info ?: "${variant.info}"
    def pos = variant.pos ?: "${variant.pos}"
    """

    """
}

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
    """
}

workflow {

  channel
    .fromFilePairs( "${params.bam_path}/*.sorted.bam", size: 1, checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find any sorted BAM files in: ${params.bam_path}. Path must not end with /" }
    .set { input_bams_ch }

  channel
    .fromPath( "${params.vcf}/*.vcf", checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find VCF file in: ${params.vcf}." }
    .set { vcf_ch }

  channel
    .fromPath( "${params.variant_csv}", checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find variant CSV file in: ${params.variant_csv}." }
    .set { variant_csv_ch }

  channel
    .fromPath( "${params.reference}", checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find reference genome file in: ${params.reference}." }
    .set { reference_ch }

  csv_info_ch = variant_csv_ch
              .splitCsv(header: true)
              .map { row ->
                // Scripting for data transformation
                def variant_info = [
                    genome: row.CHROM,
                    start: row.SUBSAMPLE_START,
                    stop: row.SUBSAMPLE_STOP,
                    pos: row.POS,
                    info: row.INFO
                ]
              def index = [row.INFO]
              return [variant_info, index]
          }

  bams_combined_ch = input_bams_ch.combine(csv_info_ch)
  bams_combined_ch.view()

  //VARIANTBAM(input_bams_ch,params.coverage)
  //subsampled_sams_ch = VARIANTBAM.out.subsampled_sams

  //VARIANTSAM_TO_BAM(subsampled_sams_ch)
  //subsampled_bams_ch = VARIANTSAM_TO_BAM.out.subsampled_bams

  //subsampled_combined_ch = subsampled_bams_ch.combine(csv_info_ch)


  //EXCLUDE_REGIONS(bams_combined_ch)
  //EXCLUDE_REGIONS_ch = EXCLUDE_REGIONS.out.EXCLUDE_REGIONS
 // EXCLUDE_REGIONS_ch.view()

  //EXTRACT_REGION(subsampled_combined_ch)
  //extracted_regions_ch = EXTRACT_REGION.out.extracted_regions

 // extracted_regions_ch.view()
  //EXCLUDE_REGIONS_ch.join(extracted_regions_ch, by: [3])
  //.map {
  //  sample_1, excluded, variant_info_1, sample_2, kept, variant_info_2 ->
  //  tuple(sample_1, excluded, kept, variant_info_1)
 // }
 // .set{regions_ch}
 // BAMSURGEON(merged_bams_ch,
 //   vcf_ch,
 //   reference_ch,
 //   params.vaf,
 //   params.seed)
}