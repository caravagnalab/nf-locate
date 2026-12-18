#!/usr/bin/env nextflow

process LONGPHASE {
    tag "${meta.sampleID}-${meta.type}-${meta.chr}"
    label "process_high"
    label "error_retry"
    container 'https://depot.galaxyproject.org/singularity/longphase%3A1.7.3--hf5e1c6e_0'

    input:
      tuple val(meta), path(bam), path(bai), path(mod), path(vcf), path(csi), path(ref_genome), path(ref_fai)

    output:
      tuple val(meta), path('*snp.vcf'), emit: 'vcf' 
      tuple val(meta), path('*mod.vcf'), emit: 'mod_vcf' 

    script:

    """
    longphase phase \
        -s ${vcf} \
        --mod-file=${mod} \
        -b ${bam} \
        -r ${ref_genome} \
        -t ${task.cpus} \
        -o ${meta.sampleID}_${meta.chr}_snp \
        --ont
    """
}
