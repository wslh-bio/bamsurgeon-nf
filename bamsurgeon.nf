/*
 * Define the `EXTRACT_AND_SUBSAMPLE` process that subsamples and extracts variant region from input BAM
 */
process EXTRACT_AND_SUBSAMPLE {
    label 'process_single'

    container "staphb/samtools"

    tag "Subsampling $sample_id at $variant_index using Samtools"

    input:
    tuple val(sample_id), path(bam), val(variant_info), val(variant_index)
    val coverage
    val seed

    output:
    tuple val(sample_id), 
      path('*_extracted.sorted.bam'), 
      val(coverage), 
      val(variant_index), 
      val(variant_info), emit: extracted_regions
    path('*.tsv'), emit: cov_tsvs

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    GENOME=${genome}
    REGION=${pos}
    SEED=${seed}

    samtools index ${bam}
    STARTING_DEPTH_FLOAT=\$(samtools depth -r ${genome}:${pos}-${pos} ${bam} | awk '{sum+=\$3} END {printf "%.1f", sum}')
    STARTING_DEPTH_INT=\${STARTING_DEPTH_FLOAT%.*}

    FRAC=\$(samtools depth -r ${genome}:${pos}-${pos} ${bam} | awk -v t=${coverage} '{sum+=\$3} END {printf "%.2f", t/sum}' | sed 's/^0//')
    samtools view -b -s ${seed}\${FRAC} ${bam} ${genome}:${pos}-${pos} > ${sample_id}_${variant_index}.sorted.bam

    samtools index ${sample_id}_${variant_index}.sorted.bam
    ACTUAL_DEPTH_FLOAT=\$(samtools depth -r ${genome}:${pos}-${pos} ${sample_id}_${variant_index}.sorted.bam | awk '{sum+=\$3} END {printf "%.1f", sum}')
    ACTUAL_DEPTH_INT=\${ACTUAL_DEPTH_FLOAT%.*}

    mv ${sample_id}_${variant_index}.sorted.bam ${sample_id}_${variant_index}_extracted.sorted.bam

    echo -e "${sample_id}\\t${variant_index}\\t\$STARTING_DEPTH_INT\\t${coverage}\\t\$ACTUAL_DEPTH_INT" > ${sample_id}_${variant_index}_samtools_results.tsv
    """
}

process COVERAGE_RESULTS {
    label 'process_single'

    container "staphb/samtools"

    tag "Writing results to tsv"

    input:
    path(tsv)
    val(coverage)

    output:
    path('*coverage_results.tsv'), emit: final_tsv

    script:
    """
    cat *.tsv > variant_tsvs.tsv
    echo -e "Sample\\tVariant\\tStarting Coverage\\tTarget Coverage\\tActual Coverage" > header.tsv
    cat header.tsv variant_tsvs.tsv > ${coverage}X_coverage_results.tsv
    """
}



/*
 * Define the `EXCLUDE_REGIONS` process that removes variant region from input BAM
 */
process EXCLUDE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    tag "Removing $variant_index in sample $sample_id using Samtools"

    input:
    tuple val(sample_id), path(bam), val(variant_info), val(variant_index)

    output:
    tuple val(sample_id), 
      path('*_excluded.bam'), 
      val(variant_info), 
      val(variant_index), emit: kept_regions

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def info = variant_info.info ?: "${variant_info.info}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    echo -e "${genome}\\t${pos}\\t${pos}" > ${variant_index}.bed
    samtools view -b -L ${variant_index}.bed -U ${sample_id}_${variant_index}_region_excluded.bam ${bam} > /dev/null
    """
}

/*
 * Define the `MERGE_REGIONS` process that merges BAMs
 */
process MERGE_REGIONS {
    label 'process_single'

    container "staphb/samtools"

    tag "Merging BAMs using Samtools"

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

    tag "Running Bamsurgeon on $variant_index"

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

    tag "Extracting FASTQs from subsampled BAM"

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
                    pos: row.POS,
                    info: row.INFO
                ]
                def index = row.SITE
              return [variant_info, index]
          }

  bams_combined_ch = input_bams_ch.combine(csv_info_ch)
  //bams_combined_ch.view()

  EXTRACT_AND_SUBSAMPLE(bams_combined_ch,
  params.coverage,
  params.seed)

  extracted_regions_ch = EXTRACT_AND_SUBSAMPLE.out.extracted_regions
  //extracted_regions_ch.view()
  coverage_tsv_ch = EXTRACT_AND_SUBSAMPLE.out.cov_tsvs.collect()

  COVERAGE_RESULTS(coverage_tsv_ch,params.coverage)

  EXCLUDE_REGIONS(bams_combined_ch)
  kept_regions_ch = EXCLUDE_REGIONS.out.kept_regions
  //kept_regions_ch.view()

  kept_regions_ch.join(extracted_regions_ch, by:[3])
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