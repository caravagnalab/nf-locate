#!/usr/bin/env nextflow

process CLAIR3 {
  tag "${meta.sampleID}-${meta.chr}-${meta.type}"
  label "process_high_long"
  label "error_retry"
  container "docker://hkubal/clair3:latest"

  input:
  tuple val(meta), path(bam), path(bai), path(vcf), path(ref), path(fai)

  output:
  tuple val(meta), path("pileup.vcf.gz"), path("pileup.vcf.gz.tbi"), emit: 'pileup'
  tuple val(meta), path("merge_output.vcf.gz"), path("merge_output.vcf.gz.tbi"), emit: 'merge'
  tuple val(meta), path("full_alignment.vcf.gz"), path("full_alignment.vcf.gz.tbi"), emit: 'full' 

  script:
  """
  /opt/bin/run_clair3.sh \
  --bam_fn="${bam}" \
  --ref_fn="${ref}" \
  --threads=${task.cpus} \
  --platform="ont" \
  --model_path="/opt/models/${params.model_name}" \
  --output="." \
  --vcf_fn="${vcf}"
  """
}
