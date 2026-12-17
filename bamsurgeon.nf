/*
 * Define the `VARIANTBAM` process that subsamples input bam to specified coverage
 */
process VARIANTBAM {
    label 'process_single'

    container "quay.io/wslh-bioinformatics/variantbam:1.4.4a"

    input:
    tuple val(sample_id), path(bam)
    val coverage

    output:
    tuple val(sample_id), path('*.sam'), val(coverage), emit: subsampled_sams

    script:
    """
    variant ${bam} -m ${coverage} -o ${sample_id}_${coverage}X.sam -v
    """
}

/*
 * Define the `VARIANTSAM_TO_BAM` process that converts subsampled SAM to BAM and sorts
 */
process VARIANTSAM_TO_BAM {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(subsampled_sam), val(coverage)

    output:
    tuple val(sample_id), path('*.sorted.bam'), val(coverage), emit: subsampled_bams

    script:
    """
    samtools view -b -o ${sample_id}_${coverage}X.bam ${subsampled_sam}
    samtools sort -o ${sample_id}_${coverage}X.sorted.bam ${sample_id}_${coverage}X.bam
    """
}

/*
 * Define the `EXTRACT_REGIONS` process that extracts variant region from subsampled BAM
 */
process EXTRACT_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), 
      path(subsampled_bam), 
      val(coverage), 
      val(variant_info), 
      val(variant_index)

    output:
    tuple val(sample_id), 
      path('*_extracted.sorted.bam'), 
      val(coverage), 
      val(variant_info), 
      val(variant_index), emit: extracted_regions

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def start = variant_info.start ?: "${variant_info.start}"
    def stop = variant_info.stop ?: "${variant_info.stop}"
    def info = variant_info.info ?: "${variant_info.info}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    samtools index ${subsampled_bam}
    samtools view -b ${subsampled_bam} ${genome}:${start}-${stop} -o ${sample_id}_${coverage}X_${variant_index}_region_extracted.sorted.bam
    """
}

/*
 * Define the `EXCLUDE_REGIONS` process that removes variant region from input BAM
 */
process EXCLUDE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(sample_id), path(bam), val(variant_info), val(variant_index)

    output:
    tuple val(sample_id), 
      path('*_excluded.bam'), 
      val(variant_info), 
      val(variant_index), emit: kept_regions

    path('*.bed'), emit: bed_files

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def start = variant_info.start ?: "${variant_info.start}"
    def stop = variant_info.stop ?: "${variant_info.stop}"
    def info = variant_info.info ?: "${variant_info.info}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    echo -e "${genome}\\t${start}\\t${stop}" > ${variant_index}.bed
    samtools view -b -L ${variant_index}.bed -U ${sample_id}_${variant_index}_region_excluded.bam ${bam} > /dev/null
    """
}

/*
 * Define the `MERGE_REGIONS` process that merges BAMs
 */
process MERGE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    input:
    tuple val(variant_index), 
      val(sample_id), 
      path(kept), 
      path(extracted), 
      val(coverage)

    output:
    tuple val(variant_index), 
      val(sample_id), 
      path('*_merged.sorted.bam'), 
      val(coverage), emit: merged_bams

    script:
    """
    samtools merge -o ${sample_id}_${coverage}X_${variant_index}_merged.sorted.bam ${kept} ${extracted}
    """
}

/*
 * Define the `BAMSURGEON` process that runs bamsurgeon and emits mutated bam
 */
process BAMSURGEON {
    label 'process_single'

    container "quay.io/wslh-bioinformatics/bamsurgeon:1.4.1"

    tag "Bamsurgeon on $variant_index"

    input:
    tuple val(variant_index), val(sample_id), path(bam), val(coverage), path(vcf)
    path reference
    val vaf
    val seed

    output:
    tuple val(variant_index), 
      val(sample_id), 
      path('*_mutated.bam'), 
      val(coverage), 
      val(vaf), emit: mutated_bams

    script:
    """
    samtools index ${bam[0]}

    bwa index $reference

    bamsurgeon -p $task.cpus \\
      -v ${vcf[0]} \\
      -f ${bam} \\
      -r $reference \\
      -o ${sample_id}_${variant_index}_${coverage}X_${vaf}_mutated.bam \\
      --mindepth 1 \\
      --ignorepileup \\
      --minmutreads 0 \\
      --vaf $vaf \\
      --coverdiff .2 \\
      --seed $seed
    """
}

/*
 * Define the `EXTRACT_FASTQS` process that converts mutated BAMs to FASTQs
 */
process EXTRACT_FASTQS {
    label 'process_single'

    container "staphb/bbtools"

    input:
    tuple val(variant_index), val(sample_id), path(bam), val(coverage), val(vaf)

    output:
    path('*mutated*'), emit: mutated_fastqs

    script:
    """
    var=${variant_index}
    var_fixed=\$(echo "\${var//_/-}")
    vaf=${vaf}
    vaf_fixed=\$(echo "\${vaf//./}")
    reformat.sh in=${bam} \\
      out1=${sample_id}-${coverage}X-\$vaf_fixed-\$var_fixed-mutated_R1.fastq.gz \\
      out2=${sample_id}-${coverage}X-\$vaf_fixed-\$var_fixed-mutated_R2.fastq.gz 
    """
}


workflow {

  channel
    .fromFilePairs( "${params.bam_path}", size: 1, checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find any sorted BAM files in: ${params.bam_path}. Path must not end with /" }
    .set { input_bams_ch }

  channel
    .fromFilePairs( "${params.vcf}/*.vcf", size: 1, checkIfExists: true)
    .ifEmpty { exit 1, "Cannot find VCF files in: ${params.vcf}. Path must not end with /" }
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
                def index = row.SITE
              return [variant_info, index]
          }

  bams_combined_ch = input_bams_ch.combine(csv_info_ch)
  //bams_combined_ch.view()

  VARIANTBAM(input_bams_ch,params.coverage)
  subsampled_sams_ch = VARIANTBAM.out.subsampled_sams
  //subsampled_sams_ch.view()

  VARIANTSAM_TO_BAM(subsampled_sams_ch)
  subsampled_bams_ch = VARIANTSAM_TO_BAM.out.subsampled_bams
  //subsampled_bams_ch.view()

  subsampled_combined_ch = subsampled_bams_ch.combine(csv_info_ch)
  //subsampled_combined_ch.view()

  EXTRACT_REGIONS(subsampled_combined_ch)
  extracted_regions_ch = EXTRACT_REGIONS.out.extracted_regions
 // extracted_regions_ch.view()

  extracted_regions_ch
  .map {
    sample, bam, cov, variant_info, variant_index ->
    tuple(sample, bam, cov, variant_index, variant_info)
  }
  .set{extracted_regions_map_ch}

 // extracted_regions_map_ch.view()

  EXCLUDE_REGIONS(bams_combined_ch)
  kept_regions_ch = EXCLUDE_REGIONS.out.kept_regions
//  kept_regions_ch.view()

  kept_regions_ch.join(extracted_regions_map_ch, by:[3])
  .map {
    variant_index, 
      sample_1, 
      kept, 
      variant_info_1, 
      sample_2, 
      extracted, 
      cov, 
      variant_info_2 ->
    tuple(variant_index, sample_1, kept, extracted, cov)
  }
  .set{regions_ch}
  //regions_ch.view()

  MERGE_REGIONS(regions_ch)
  merged_bams_ch = MERGE_REGIONS.out.merged_bams
  //merged_bams_ch.view()

  bam_vcf_ch = merged_bams_ch.join(vcf_ch, by: 0)
  //bam_vcf_ch.view()

  BAMSURGEON(bam_vcf_ch,
  reference_ch.first(),
  params.vaf,
  params.seed)

  mutated_bams_ch = BAMSURGEON.out.mutated_bams
  //mutated_bams_ch.view()

  EXTRACT_FASTQS(mutated_bams_ch)
  mutated_fastqs_ch = EXTRACT_FASTQS.out.mutated_fastqs
  //mutated_fastqs_ch.view()
}