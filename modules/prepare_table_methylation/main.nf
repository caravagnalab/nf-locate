#!/usr/bin/env nextflow

process PREPARE_TABLE_METHYLATION {
    tag "${meta.sampleID}-${meta.chr}"
    label "process_low"
    label "error_retry"
    container { params.locate_image }

    input:
      tuple val(meta), path(h1_tumor), path(h1_tumor_tbi), path(h2_tumor), path(h2_tumor_tbi), path(h1_normal), path(h1_normal_tbi), path(h2_normal), path(h2_normal_tbi), path(tumor_phased_vcf), path(normal_phased_vcf), path(cn_map)

    output:
      tuple val(meta), path('*_methylation_table.csv'), emit: 'table'

    script:
    def reorient = tumor_phased_vcf.name != 'NO_FILE' && normal_phased_vcf.name != 'NO_FILE'
    def vcf_args = reorient ? "--tumor-vcf ${tumor_phased_vcf} --normal-vcf ${normal_phased_vcf}" : ''
    def cn_arg   = cn_map.name != 'NO_FILE' ? "--cn-map ${cn_map}" : ''
    """
    locate prepare-table from-bed \
        --h1-tumor ${h1_tumor} \
        --h2-tumor ${h2_tumor} \
        --h1-normal ${h1_normal} \
        --h2-normal ${h2_normal} \
        ${vcf_args} \
        ${cn_arg} \
        --output ${meta.sampleID}_${meta.chr}_methylation_table.csv
    """
}
