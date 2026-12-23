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
    SEED=${seed}
    TARGET=${coverage}
    OUT=${sample_id}_${variant_index}

    samtools index ${bam}
    STARTING_DEPTH_INT=\$(samtools depth -G 0xF04 -r ${genome}:${pos}-${pos} ${bam} | awk '{sum+=\$3} END {printf "%d", sum}')

    if [ "\$STARTING_DEPTH_INT" -le "\$TARGET" ]; then
      echo "WARNING: starting depth (\$STARTING_DEPTH_INT) <= target (\$TARGET) at ${genome}:${pos}; keeping all reads" >&2
      samtools view -b -F 0xF04 ${bam} ${genome}:${pos}-${pos} > \${OUT}.sorted.bam
    else
      # Reads overlapping the site, ignoring unmapped, secondary, supplementary, QC-fail and duplicate records
      # (bamsurgeon drops non-primary reads); count is the number of mates overlapping the site (1 or 2) so pair weights are respected
      samtools view -F 0xF04 ${bam} ${genome}:${pos}-${pos} | cut -f1 | sort | uniq -c | awk '{print \$2, \$1}' > read_counts.txt

      # Shuffle deterministically, then take reads until the target depth is reached exactly
      awk -v s=\$SEED 'BEGIN{srand(s)} {print rand(), \$1, \$2}' read_counts.txt \\
        | sort -k1,1g \\
        | awk -v t=\$TARGET '{if (tot + \$3 <= t) {print \$2; tot += \$3}}' > selected_names.txt

      samtools view -b -F 0xF04 -N selected_names.txt ${bam} ${genome}:${pos}-${pos} > \${OUT}.sorted.bam
    fi

    samtools index \${OUT}.sorted.bam
    ACTUAL_DEPTH_INT=\$(samtools depth -G 0xF04 -r ${genome}:${pos}-${pos} \${OUT}.sorted.bam | awk '{sum+=\$3} END {printf "%d", sum}')

    mv \${OUT}.sorted.bam \${OUT}_extracted.sorted.bam

    echo -e "${sample_id}\\t${variant_index}\\t\$STARTING_DEPTH_INT\\t${coverage}\\t\$ACTUAL_DEPTH_INT" > \${OUT}_samtools_results.tsv
    """
}

process COVERAGE_RESULTS {
    label 'process_single'

    container "staphb/samtools"

    tag "Writing results to tsv"

    input:
    path(tsv)
    path(merged_tsv)
    val(coverage)

    output:
    path('*coverage_results.tsv'), emit: final_tsv

    script:
    """
    cat *_samtools_results.tsv | sort -k1,1 -k2,2 > variant_tsvs.tsv
    cat *_merged_depth.tsv > merged_depths.tsv
    awk -F'\\t' -v OFS='\\t' 'NR==FNR{m[\$1 FS \$2]=\$3; next} {print \$0, m[\$1 FS \$2]}' merged_depths.tsv variant_tsvs.tsv > joined.tsv
    echo -e "Sample\\tVariant\\tStarting Coverage\\tTarget Coverage\\tSubsampled Coverage\\tMerged Coverage" > header.tsv
    cat header.tsv joined.tsv > ${coverage}X_coverage_results.tsv
    """
}


process MUTATED_COVERAGE_RESULTS {
    label 'process_single'

    container "staphb/samtools"

    tag "Writing mutated BAM coverage to tsv"

    input:
    path(tsv)
    val(coverage)

    output:
    path('*mutated_coverage_results.tsv'), emit: final_tsv

    script:
    """
    echo -e "Sample\\tVariant\\tMutated Coverage\\tAlt Reads\\tExpected Alt Reads" > header.tsv
    cat *_mutated_depth.tsv | sort -k1,1 -k2,2 > mutated_depths.tsv
    cat header.tsv mutated_depths.tsv > ${coverage}X_mutated_coverage_results.tsv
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
    # BED is 0-based half-open, so the 1-based position is [pos-1, pos)
    echo -e "${genome}\\t\$(( ${pos} - 1 ))\\t${pos}" > ${variant_index}.bed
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
      val(coverage),
      val(variant_info)

    output:
    tuple val(variant_index), 
      val(sample_id), 
      path('*_merged.sorted.bam'), 
      val(coverage),
      val(variant_info), emit: merged_bams
    path('*_merged_depth.tsv'), emit: merged_tsvs

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    MERGED=${sample_id}_${coverage}X_${variant_index}_merged.sorted.bam
    samtools merge -o \$MERGED ${kept} ${extracted}
    samtools index \$MERGED
    MERGED_DEPTH=\$(samtools depth -G 0xF04 -r ${genome}:${pos}-${pos} \$MERGED | awk '{sum+=\$3} END {printf "%d", sum}')
    echo -e "${sample_id}\\t${variant_index}\\t\$MERGED_DEPTH" > ${sample_id}_${variant_index}_merged_depth.tsv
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
    tuple val(variant_index), val(sample_id), path(bam), val(coverage), val(variant_info), path(vcf)
    path reference
    val vaf
    val seed

    output:
    tuple val(variant_index), 
      val(sample_id), 
      path('*_mutated.bam'), 
      val(coverage), 
      val(vaf), emit: mutated_bams
    path('*_mutated_depth.tsv'), emit: mutated_tsvs

    script:
    def genome = variant_info.genome ?: "${variant_info.genome}"
    def pos = variant_info.pos ?: "${variant_info.pos}"
    """
    samtools index ${bam[0]}

    bwa index $reference

    MUTATED=${sample_id}_${variant_index}_${coverage}X_${vaf}_mutated.bam

    # bamsurgeon picks reads in whole pairs, so it can overshoot the requested VAF by one read (e.g. 31 instead of 30).
    # Retry with the next seed until the number of altered reads is exactly int(depth * VAF).
    EXACT=false
    for ATTEMPT in \$(seq 0 \$(( ${params.max_vaf_attempts} - 1 ))); do
      rm -rf bamsurgeon.tmp.* bamsurgeon_logs_* \$MUTATED

      bamsurgeon -p $task.cpus \\
        -v ${vcf[0]} \\
        -f ${bam} \\
        -r $reference \\
        -o \$MUTATED \\
        --mindepth 1 \\
        --ignorepileup \\
        --minmutreads 0 \\
        --vaf $vaf \\
        --coverdiff .2 \\
        --aligner mem \\
        --seed \$(( ${seed} + ATTEMPT )) 2> bamsurgeon_attempt.log || { cat bamsurgeon_attempt.log >&2; exit 1; }

      if awk -v v=$vaf 'index(\$0, "len(readlist):") {e = int(\$NF * v)} index(\$0, "picked:") {if (\$NF != e) bad = 1} END {exit bad}' bamsurgeon_attempt.log; then
        EXACT=true
        break
      fi
      echo "Attempt \$(( ATTEMPT + 1 )): altered read count is not int(depth * $vaf), retrying with another seed" >&2
    done
    cat bamsurgeon_attempt.log >&2
    if [ "\$EXACT" = false ]; then
      echo "WARNING: could not get an exact VAF after ${params.max_vaf_attempts} attempts for ${variant_index}" >&2
    fi

    ALT_READS=\$(awk 'index(\$0, "picked:") {print \$NF; exit}' bamsurgeon_attempt.log)
    EXPECTED_ALT_READS=\$(awk -v v=$vaf 'index(\$0, "len(readlist):") {print int(\$NF * v); exit}' bamsurgeon_attempt.log)

    # Depth of the mutated BAM at the site (sorted copy, since the output is not guaranteed to be coordinate sorted)
    samtools sort -o check.sorted.bam \$MUTATED
    samtools index check.sorted.bam
    MUTATED_DEPTH=\$(samtools depth -G 0xF04 -r ${genome}:${pos}-${pos} check.sorted.bam | awk '{sum+=\$3} END {printf "%d", sum}')
    echo -e "${sample_id}\\t${variant_index}\\t\$MUTATED_DEPTH\\t\$ALT_READS\\t\$EXPECTED_ALT_READS" > ${sample_id}_${variant_index}_mutated_depth.tsv
    rm check.sorted.bam check.sorted.bam.bai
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
    tuple(variant_index, sample_1, kept, extracted, cov, variant_info_1)
  }
  .set{regions_ch}
  //regions_ch.view()

  MERGE_REGIONS(regions_ch)
  COVERAGE_RESULTS(coverage_tsv_ch, MERGE_REGIONS.out.merged_tsvs.collect(), params.coverage)
  merged_bams_ch = MERGE_REGIONS.out.merged_bams
  //merged_bams_ch.view()

  bam_vcf_ch = merged_bams_ch.join(vcf_ch, by: 0)
  //bam_vcf_ch.view()

  BAMSURGEON(bam_vcf_ch,
  reference_ch.first(),
  params.vaf,
  params.seed)

  MUTATED_COVERAGE_RESULTS(BAMSURGEON.out.mutated_tsvs.collect(), params.coverage)

  mutated_bams_ch = BAMSURGEON.out.mutated_bams
  //mutated_bams_ch.view() 

  EXTRACT_FASTQS(mutated_bams_ch)
  mutated_fastqs_ch = EXTRACT_FASTQS.out.mutated_fastqs
  //mutated_fastqs_ch.view()

}