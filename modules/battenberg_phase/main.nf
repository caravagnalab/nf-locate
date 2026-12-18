#!/usr/bin/env nextflow

process BATTENBERG_PHASE {
    tag "${meta.sampleID}-${meta.chr}"
    label "process_medium"
    //label "error_retry"
    container 'docker://lvaleriani/battenberg-phase:1.0.1'


    input:
      tuple val(meta), path(tumor_vcf), path(shapeit_vcf), path(shapeit_csi), path(normal_vcf)

    output:
      tuple val(meta), path('*_battenberg.vcf.gz'), path('*_battenberg.vcf.gz.tbi'), emit: 'vcf'
      tuple val(meta), path('*_battenberg_haplotag.vcf.gz'), path('*_battenberg_haplotag.vcf.gz.tbi'), emit: 'haplotag_vcf'

    script:
    """
    Rscript ${moduleDir}/bin/battenberg_phase.R \
        --tumor ${tumor_vcf} \
        --shapeit ${shapeit_vcf} \
        --normal ${normal_vcf} \
        --output ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz \
        --output-haplotag ${meta.sampleID}_${meta.chr}_battenberg_haplotag.vcf \
        --sample ${meta.sampleID} \
        --chr ${meta.chr}

    # vcfR::write.vcf produces gzip (not BGZF); re-compress for tabix
    mv ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz.tmp
    zcat ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz.tmp | bgzip -c > ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz
    rm ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz.tmp

    tabix -p vcf ${meta.sampleID}_${meta.chr}_battenberg.vcf.gz

    bgzip -c ${meta.sampleID}_${meta.chr}_battenberg_haplotag.vcf > ${meta.sampleID}_${meta.chr}_battenberg_haplotag.vcf.gz
    rm ${meta.sampleID}_${meta.chr}_battenberg_haplotag.vcf
    tabix -p vcf ${meta.sampleID}_${meta.chr}_battenberg_haplotag.vcf.gz
    """
}
