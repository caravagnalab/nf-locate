#!/usr/bin/env nextflow

process SEGMENTATION {
    // Runs once per (sampleID, chr) -- MultivariateClaSP has no chromosome
    // concept, so segmenting the whole genome in one call would let it
    // report spurious breakpoints at chromosome junctions. The output is
    // named <chr>_segments.csv (not sampleID-based) because
    // MERGE_BREAKPOINTS parses the chromosome back out of this filename.
    tag "${meta.sampleID}-${meta.chr}"
    label "process_medium"
    label "error_retry"
    container { params.locate_image }

    input:
      tuple val(meta), path(table)

    output:
      tuple val(meta), path("${meta.chr}_segments.csv"), emit: 'segments'

    script:
    // Exact autocorrelation-aware Multivariate PELT (default: method=pelt) with
    // 5-bin rolling-median outlier winsorization and 3 Mb genomic gap splitting
    // on (baf, dr). Validated against binseg and MultivariateClaSP across 90
    // ProCESS sims (F1=0.985, P=100%), 5 CASTLE lines (F1=0.541, 1.76s/genome),
    // 6 PDOs vs ASCAT∩Sequenza consensus (F1=0.493), and low-purity 0.15-0.30
    // focal A-B-A stress tests. Legacy --segmentation_method clasp remains available.
    def method         = params.segmentation_method         ?: 'pelt'
    def frequencies    = params.segmentation_frequencies    ?: 'baf,dr'
    def min_seg_size   = params.segmentation_min_seg_size   ?: 12
    def bic_scale      = params.segmentation_bic_scale      ?: 6.0
    def autocorr_block = params.segmentation_autocorr_block ?: 4
    def winsor_k       = params.segmentation_winsor_k       != null ? params.segmentation_winsor_k : 5.0
    def max_gap_bp     = params.segmentation_max_gap_bp     != null ? params.segmentation_max_gap_bp : 3000000
    def refine_radius  = params.segmentation_refine_radius  != null ? params.segmentation_refine_radius : 6
    def min_effect     = params.segmentation_min_effect     != null ? params.segmentation_min_effect : 0.8
    def mode           = params.segmentation_mode           ?: 'max'
    def window_size    = params.segmentation_window_size    ?: 5
    def threshold      = params.segmentation_threshold      ?: '1e-10'
    """
    locate segmentation \
        --input ${table} \
        --output ${meta.chr}_segments.csv \
        --method ${method} \
        --frequencies ${frequencies} \
        --min-seg-size ${min_seg_size} \
        --bic-scale ${bic_scale} \
        --autocorr-block ${autocorr_block} \
        --winsor-k ${winsor_k} \
        --max-gap-bp ${max_gap_bp} \
        --refine-radius ${refine_radius} \
        --min-effect ${min_effect} \
        --mode ${mode} \
        --window-size ${window_size} \
        --threshold ${threshold}
    """
}
