#!/usr/bin/env nextflow

process BUILD_CN_HAPLOTYPE_MAP {
    tag "${meta.sampleID}-${meta.chr}"
    label 'process_low'
    label 'error_retry'
    container { params.locate_image }

    input:
      tuple val(meta), path(tumor_vcf), path(tumor_tbi), path(normal_vcf), path(cn_segments), path(purity_ploidy)

    output:
      tuple val(meta), path('*_cn_haplotype_map.csv'), emit: 'cn_map'

    script:
    def frameArg  = params.cn_same_haplotag_frame.toString() == 'true' && params.cn_accept_provisional.toString() == 'true' ? '--same-haplotag-frame' : ''
    def normalArg = normal_vcf.name != 'NO_FILE' ? "--normal-vcf ${normal_vcf}" : ''
    """
    rho=\$(awk -F',' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="purity") c=i} NR==2{print \$c}' ${purity_ploidy})
    test -n "\$rho" || { echo 'Missing purity in ${purity_ploidy}' >&2; exit 1; }
    locate cn-haplotype-map \\
        --cn ${cn_segments} \\
        --vcf ${tumor_vcf} \\
        ${normalArg} \\
        --chrom ${meta.chr} \\
        --purity \$rho \\
        ${frameArg} \\
        --output ${meta.sampleID}_${meta.chr}_cn_haplotype_map.csv
    """
}
