#!/usr/bin/env nextflow
nextflow.enable.dsl=2
nextflow.enable.moduleBinaries = true

include { SPLIT_ALIGN as SPLIT_ALIGN_N } from "./modules/split_align/main"
include { SPLIT_ALIGN as SPLIT_ALIGN_T } from "./modules/split_align/main"
include { CLAIRS } from "./modules/clairS/main.nf"
include { MPILEUP } from "./modules/mpileup/main.nf"
include { CLAIR3 as CLAIR3_T } from "./modules/clair3/main"
include { CLAIR3 as CLAIR3_N } from "./modules/clair3/main"
include { MODCALL } from "./modules/modcall/"
include { LONGPHASE } from "./modules/longphase/"
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_1 } from "./modules/bcftools_index/"
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_2 } from "./modules/bcftools_index/"
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_3 } from "./modules/bcftools_index/"
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX_4 } from "./modules/bcftools_index/"
include { HAPLOTAG_BAM as HAPLOTAG_BAM_T } from "./modules/haplotag/"
include { HAPLOTAG_BAM as HAPLOTAG_BAM_N } from "./modules/haplotag/"
include { HAPLOTAG_BAM as HAPLOTAG_BAM_T_CORRECTED } from "./modules/haplotag/"
include { SAMTOOLS_INDEX } from "./modules/samtools_index/"
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_CORRECTED } from "./modules/samtools_index/"
include { HAPLOTAGPHASE } from "./modules/haplotagphase/"
include { SHAPEIT4 } from "./modules/shapeit4/"
include { METYLATION_HAPLOTYPE as METYLATION_HAPLOTYPE_T } from "./subworkflows/methylation_haplotype/main"
include { METYLATION_HAPLOTYPE as METYLATION_HAPLOTYPE_N } from "./subworkflows/methylation_haplotype/main"
include { MODKIT as MODKIT_T } from "./modules/modkit/main"
include { MODKIT as MODKIT_N } from "./modules/modkit/main"
include { DMR } from "./modules/dmr/main"
include {BCFTOOLS_BGZIP as BCFTOOLS_BGZIP_N } from "./modules/bcftools_bgzip/"
include {BCFTOOLS_BGZIP as BCFTOOLS_BGZIP_T } from "./modules/bcftools_bgzip/"
include { WHATSHAP } from "./modules/whatshap/"
include { DOWNLOAD_REFERENCES } from "./subworkflows/download_references/main"
include { BATTENBERG_PHASE } from "./modules/battenberg_phase/main"
include { BCFTOOLS_CONCAT } from "./modules/bcftools_concat/main"
include { LOCATE_CN; LOCATE_METHYLATION; LOCATE_METHYLATION_TUMOUR_ONLY; LOCATE_SOMATIC } from "./subworkflows/locate/main"


include { samplesheetToList } from 'plugin/nf-schema'

// run with: nextflow run main.nf --somatic_only true --input <CSV> --outdir <DIR>
workflow SOMATIC {
    input = params.input ? Channel.fromList(samplesheetToList(params.input, "assets/schema_input.json")) : Channel.empty()

    input_T = input.map{ meta, bamT, baiT, bamN, baiN ->
            meta = meta + [type:'Tumor']
            [meta, bamT, baiT] }

    input_N = input.map{ meta, bamT, baiT, bamN, baiN ->
            meta = meta + [type:'Normal']
            [meta, bamN, baiN] }

    ref_genome_ch = Channel.fromPath(params.ref_genome, checkIfExists: true)
    ref_fai_ch = Channel.fromPath(params.ref_fai, checkIfExists: true)
    ref_genome = ref_genome_ch.combine(ref_fai_ch)

    input_vc = input_T.map{meta, bam, bai ->
      [meta.subMap('sampleID'), bam,bai]
    }.join(input_N.map{meta, bam, bai ->
      [meta.subMap('sampleID'), bam,bai]
    }).combine(ref_genome)

    CLAIRS(input_vc)
}

// Run only the LOCATE stages (CN inference + methylation taxonomy) from the outputs of an
// earlier pipeline run, skipping alignment, variant calling, phasing and modkit. Useful to
// (re)run / test LOCATE at full size without redoing the upstream steps.
//   nextflow run main.nf --locate_only true --upstream_dir <results dir of a previous run> \
//       --locate_samples 1395,1437 --outdir <DIR> --reftss_promoters <csv> [--test_chromosomes ...]
// Reads, per sample and chromosome, the same files the full pipeline would have produced:
//   modkit/<s>/{H1,H2}_{Tumor,Normal}_<s>_<chr>_methylation.bed.gz(.tbi)
//   battenberg_phase/<s>/<s>_<chr>_battenberg.vcf.gz(.tbi)     (tumour phasing, per chromosome)
//   longphase/<s>/<s>_<chr>_snp.vcf  (or longphase/<s>/Normal/... in older runs)   (normal phasing)
workflow LOCATE_ONLY {
    if (!params.upstream_dir)   { error "--upstream_dir is required with --locate_only" }
    if (!params.locate_samples) { error "--locate_samples (comma-separated sample IDs) is required with --locate_only" }

    up      = params.upstream_dir.toString()
    samples = params.locate_samples.toString().split(',').collect { it.trim() }.findAll { it }
    chroms  = (params.test_chromosomes ?: (1..22)).collect { 'chr' + it }   // numeric genome order

    // one [meta, file, index] row per sample x chromosome
    meth = { hap, typ ->
        Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
            def stem = "${up}/modkit/${sm}/${hap}_${typ}_${sm}_${ch}_methylation.bed.gz"
            [[sampleID: sm, chr: ch, type: typ], file(stem, checkIfExists: true), file(stem + '.tbi', checkIfExists: true)]
        } })
    }
    bb_rows = samples.collectMany { sm -> chroms.collect { ch ->
        def v = "${up}/battenberg_phase/${sm}/${sm}_${ch}_battenberg.vcf.gz"
        [[sampleID: sm, chr: ch], file(v, checkIfExists: true), file(v + '.tbi', checkIfExists: true)]
    } }
    tumor_phased  = Channel.fromList(bb_rows)
    // current pipeline publishes longphase/<s>/<file>; older runs used longphase/<s>/Normal/<file>
    normal_phased = Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
        def flat   = file("${up}/longphase/${sm}/${sm}_${ch}_snp.vcf")
        def nested = file("${up}/longphase/${sm}/Normal/${sm}_${ch}_snp.vcf")
        def vcf    = flat.exists() ? flat : nested
        if (!vcf.exists()) { error "normal LongPhase VCF not found: ${flat} (or ${nested})" }
        [[sampleID: sm, chr: ch], vcf]
    } })

    // whole-genome tumour VCF per sample (chromosomes already in genome order; --naive concat)
    battenberg_by_sample = Channel.fromList(samples.collect { sm ->
        def rows = bb_rows.findAll { it[0].sampleID == sm }
        [[sampleID: sm], rows.collect { it[1] }, rows.collect { it[2] }]
    })
    concat_vcf = BCFTOOLS_CONCAT(battenberg_by_sample)

    centromere_bed = params.centromere_bed
        ? file(params.centromere_bed, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    low_mappability_bed = params.low_mappability_bed
        ? file(params.low_mappability_bed, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    reftss_promoters = params.run_methylation_taxonomy.toString() == 'true'
        ? file(params.reftss_promoters, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    imprinted_genes = params.imprinted_genes
        ? file(params.imprinted_genes, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")

    // Optional somatic VCFs (ClairS) and total-BAM tumour bedMethyls if present in upstream_dir
    somatic_rows = samples.collectMany { sm ->
        def sv = file("${up}/variant_calling/clairS/${sm}/${sm}_variants.vcf.gz")
        sv.exists() ? [[[sampleID: sm], sv]] : []
    }
    somatic_ch = Channel.fromList(somatic_rows)
    total_rows = samples.collectMany { sm -> chroms.collectMany { ch ->
        def stem = "${up}/modkit/${sm}/Tumor_${sm}_${ch}_methylation.bed.gz"
        def f = file(stem)
        f.exists() ? [[[sampleID: sm, chr: ch], f, file(stem + '.tbi')]] : []
    } }
    meth_total_t = Channel.fromList(total_rows)

    LOCATE_CN(concat_vcf.vcf, somatic_ch, centromere_bed, low_mappability_bed)

    LOCATE_METHYLATION(
        meth.call('H1', 'Tumor'), meth.call('H2', 'Tumor'), meth_total_t,
        meth.call('H1', 'Normal'), meth.call('H2', 'Normal'),
        LOCATE_CN.out.purity_ploidy,
        LOCATE_CN.out.cn_segments,
        reftss_promoters,
        imprinted_genes,
        tumor_phased,
        normal_phased
    )
}

// Re-run cleanly from BATTENBERG_PHASE downward using already-completed upstream outputs
// (split/, haplotagphase/, shapeit4/, longphase/ or whatshap/, variant_calling/clairS/,
// and normal modkit/ when shortread=false). Regenerates interval-corrected battenberg VCFs,
// re-haplotagged tumour BAMs, H1/H2/total tumour modkit tracks, LOCATE_CN, and LOCATE_METHYLATION.
workflow FROM_BATTENBERG {
    if (!params.upstream_dir)   { error "--upstream_dir is required with --from_battenberg" }
    if (!params.locate_samples) { error "--locate_samples (comma-separated sample IDs) is required with --from_battenberg" }

    up      = params.upstream_dir.toString()
    samples = params.locate_samples.toString().split(',').collect { it.trim() }.findAll { it }
    chroms  = (params.test_chromosomes ?: (1..22)).collect { 'chr' + it }

    ref_genome = Channel.fromPath(params.ref_genome, checkIfExists: true)
        .combine(Channel.fromPath(params.ref_fai, checkIfExists: true))

    centromere_bed = params.centromere_bed
        ? file(params.centromere_bed, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    low_mappability_bed = params.low_mappability_bed
        ? file(params.low_mappability_bed, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    run_taxonomy_req = params.run_methylation_taxonomy.toString() == 'true' && params.reftss_promoters
    reftss_promoters = run_taxonomy_req
        ? file(params.reftss_promoters, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")
    imprinted_genes = params.imprinted_genes
        ? file(params.imprinted_genes, checkIfExists: true) : file("${projectDir}/assets/NO_FILE")

    tumor_bam_ch = Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
        def bam = file("${up}/split/${sm}/Tumor/${sm}_Tumor_${ch}.bam", checkIfExists: true)
        def bai = file("${up}/split/${sm}/Tumor/${sm}_Tumor_${ch}.bam.bai", checkIfExists: true)
        [[sampleID: sm, chr: ch], bam, bai]
    } })

    haplotagphase_ch = Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
        def v = file("${up}/haplotagphase/${sm}/${sm}_${ch}_phased.vcf.gz", checkIfExists: true)
        [[sampleID: sm, chr: ch], v]
    } })

    shapeit_raw_ch = Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
        def v = file("${up}/shapeit4/${sm}/shapeit_${sm}-${ch}.vcf", checkIfExists: true)
        [[sampleID: sm, chr: ch], v]
    } })
    shapeit_idx = BCFTOOLS_INDEX_4(shapeit_raw_ch)

    normal_phased_ch = Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
        def candidates = params.shortread.toString() == 'true'
            ? [file("${up}/whatshap/${sm}/${sm}_${ch}.vcf"), file("${up}/whatshap/${sm}/Normal/${sm}_${ch}.vcf")]
            : [file("${up}/longphase/${sm}/${sm}_${ch}_snp.vcf"), file("${up}/longphase/${sm}/Normal/${sm}_${ch}_snp.vcf")]
        def vcf = candidates.find { it.exists() }
        if (!vcf) { error "Normal phased VCF not found for ${sm} ${ch}: tried ${candidates}" }
        [[sampleID: sm, chr: ch], vcf]
    } })

    battenberg_input = haplotagphase_ch
        .join(shapeit_idx.map { meta, v, csi -> [meta.subMap('sampleID', 'chr'), v, csi] })
        .join(normal_phased_ch)
        .map { key, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf ->
            [key, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf]
        }

    BATTENBERG_PHASE(battenberg_input)

    // Choose tumour haplotagging VCF:
    // - Matched ONT normal (shortread=false, shared normal frame): haplotag tumour BAM
    //   directly with normal LONGPHASE.out.vcf so tumour and normal share the EXACT same
    //   H1/H2 haplotype frame by construction (including across LOH/CNLOH arms).
    // - Short-read normal (shortread=true, e.g. PDO organoids): haplotag tumour BAM with
    //   BATTENBERG_PHASE's chromosome-scale Battenberg-corrected SHAPEIT4 VCF.
    if (params.shortread.toString() == 'true') {
        haplotag_vcf_ch = BATTENBERG_PHASE.out.haplotag_vcf
            .map { meta, v, idx -> [meta.subMap('sampleID', 'chr'), v, idx] }
    } else if (params.methylation_shared_normal_frame.toString() == 'true') {
        haplotag_vcf_ch = BCFTOOLS_INDEX_1(normal_phased_ch)
            .map { meta, v, idx -> [meta.subMap('sampleID', 'chr'), v, idx] }
    } else {
        haplotag_vcf_ch = BATTENBERG_PHASE.out.vcf
            .map { meta, v, idx -> [meta.subMap('sampleID', 'chr'), v, idx] }
    }

    input_haplotag_T_corrected = haplotag_vcf_ch
        .join(tumor_bam_ch, by: 0)
        .combine(ref_genome)
        .map { meta, v, idx, bam, bai, ref, fai ->
            [meta + [type: 'Tumor'], v, idx, bam, bai, ref, fai]
        }
    HAPLOTAG_BAM_T_CORRECTED(input_haplotag_T_corrected)
    bam_haplotag_corrected = SAMTOOLS_INDEX_CORRECTED(HAPLOTAG_BAM_T_CORRECTED.out.bam)

    METYLATION_HAPLOTYPE_T(
        HAPLOTAG_BAM_T_CORRECTED.out.bam.join(HAPLOTAG_BAM_T_CORRECTED.out.list),
        ref_genome
    )

    // Always produce total-BAM tumour methylation so unphased CpGs/promoters are preserved
    MODKIT_T(bam_haplotag_corrected.map { meta, bam, bai ->
        [meta + [hp: 'Tumor'], bam, bai]
    }.combine(ref_genome))
    bed_T = BCFTOOLS_BGZIP_T(MODKIT_T.out.bed.map { meta, bed ->
        [meta + [hp: 'Tumor'], bed]
    }).map { meta, bed, idx ->
        [meta.subMap('sampleID', 'chr'), bed, idx]
    }

    battenberg_by_sample = BATTENBERG_PHASE.out.vcf.map { meta, v, idx ->
        [meta.subMap('sampleID'), meta.chr, v, idx]
    }.groupTuple().map { meta, chrs, vcfs, idxs ->
        def order = (0..<chrs.size()).toList().sort(false) { a, b ->
            def ca = chrs[a].replaceFirst(/^chr/, '')
            def cb = chrs[b].replaceFirst(/^chr/, '')
            def ia = ca.isNumber() ? ca.toInteger() : (1000 + ca.hashCode())
            def ib = cb.isNumber() ? cb.toInteger() : (1000 + cb.hashCode())
            ia <=> ib
        }
        [meta, order.collect { vcfs[it] }, order.collect { idxs[it] }]
    }
    concat_vcf = BCFTOOLS_CONCAT(battenberg_by_sample)

    somatic_rows = samples.collectMany { sm ->
        def sv = file("${up}/variant_calling/clairS/${sm}/${sm}_variants.vcf.gz")
        sv.exists() ? [[[sampleID: sm], sv]] : []
    }
    somatic_ch = Channel.fromList(somatic_rows)

    LOCATE_CN(concat_vcf.vcf, somatic_ch, centromere_bed, low_mappability_bed)

    if (params.shortread.toString() == 'true') {
        LOCATE_METHYLATION_TUMOUR_ONLY(
            METYLATION_HAPLOTYPE_T.out.meth_h1,
            METYLATION_HAPLOTYPE_T.out.meth_h2,
            bed_T,
            LOCATE_CN.out.purity_ploidy,
            LOCATE_CN.out.cn_segments,
            reftss_promoters,
            imprinted_genes,
            BATTENBERG_PHASE.out.haplotag_vcf
        )
        LOCATE_SOMATIC(
            somatic_ch,
            bam_haplotag_corrected,
            LOCATE_METHYLATION_TUMOUR_ONLY.out.cn_haplotype_map,
            LOCATE_CN.out.purity_ploidy,
            low_mappability_bed
        )
    } else {
        meth_norm = { hap ->
            Channel.fromList(samples.collectMany { sm -> chroms.collect { ch ->
                def stem = "${up}/modkit/${sm}/${hap}_Normal_${sm}_${ch}_methylation.bed.gz"
                [[sampleID: sm, chr: ch, type: 'Normal'], file(stem, checkIfExists: true), file(stem + '.tbi', checkIfExists: true)]
            } })
        }
        LOCATE_METHYLATION(
            METYLATION_HAPLOTYPE_T.out.meth_h1,
            METYLATION_HAPLOTYPE_T.out.meth_h2,
            bed_T,
            meth_norm.call('H1'),
            meth_norm.call('H2'),
            LOCATE_CN.out.purity_ploidy,
            LOCATE_CN.out.cn_segments,
            reftss_promoters,
            imprinted_genes,
            BATTENBERG_PHASE.out.vcf,
            normal_phased_ch
        )
        LOCATE_SOMATIC(
            somatic_ch,
            bam_haplotag_corrected,
            LOCATE_METHYLATION.out.cn_haplotype_map,
            LOCATE_CN.out.purity_ploidy,
            low_mappability_bed
        )
    }
}

workflow {
  if (params.from_battenberg.toString() == 'true') {
    FROM_BATTENBERG()
  } else if (params.locate_only.toString() == 'true') {
    LOCATE_ONLY()
  } else if (params.somatic_only.toString() == 'true') {
    SOMATIC()
  } else {
    // samplesheet validation
    input = params.input ? Channel.fromList(samplesheetToList(params.input, "assets/schema_input.json")) : Channel.empty()

    input_T = input.map{ meta, bamT, baiT, bamN, baiN ->
            meta = meta + [type:'Tumor']
            [meta, bamT, baiT] }

    input_N = input.map{ meta, bamT, baiT, bamN, baiN -> 
            meta = meta + [type:'Normal']
            [meta, bamN, baiN] }
          
    //reference genome
    ref_genome_ch = Channel.fromPath(params.ref_genome, checkIfExists: true) 
    ref_fai_ch = Channel.fromPath(params.ref_fai, checkIfExists: true)
    ref_genome = ref_genome_ch.combine(ref_fai_ch)

    // call somatic variant
    input_vc = input_T.map{meta, bam, bai -> 
      [meta.subMap('sampleID'), bam,bai]
    }.join(input_N.map{meta, bam, bai -> 
      [meta.subMap('sampleID'), bam,bai]
    }).combine(ref_genome)

    if (params.run_somatic_calling.toString() == 'true') {
      CLAIRS(input_vc)
    }

    // LOCATE_CN's VAF input -- an empty channel (not just "skipped") when
    // run_somatic_calling=false, so LOCATE_CN can detect per-sample
    // presence/absence and skip VAF alignment for samples with no somatic
    // VCF, rather than every sample being silently dropped by a join
    // against nothing.
    somatic_vcf_ch = params.run_somatic_calling.toString() == 'true'
        ? CLAIRS.out.somatic.map { meta, vcf, tbi -> [meta, vcf] }
        : Channel.empty()

    // Centromere regions to exclude when CN_EXPAND_SEGMENTS fills in the
    // genome-wide segment output -- no informative BAF/DR signal there, so
    // a segment overlapping one is split around it rather than reported as
    // one contiguous span across the gap. Falls back to the NO_FILE
    // placeholder (cn-expand-segments treats this as "no centromere data,
    // don't exclude anything") if not provided.
    centromere_bed = params.centromere_bed
        ? file(params.centromere_bed, checkIfExists: true)
        : file("${projectDir}/assets/NO_FILE")

    // Low-mappability regions (e.g. ENCODE) to exclude SNPs from before
    // segmentation/CN inference ever see them -- their depth/BAF signal
    // isn't trustworthy there. Falls back to the NO_FILE placeholder
    // (prepare-table from-vcf treats this as "no filter") if not provided.
    low_mappability_bed = params.low_mappability_bed
        ? file(params.low_mappability_bed, checkIfExists: true)
        : file("${projectDir}/assets/NO_FILE")

    // refTSS promoter reference for the classify-posterior/aggregate-promoters
    // methylation taxonomy (params.run_methylation_taxonomy) -- every alternative
    // promoter/TSS a gene has, not just its MANE canonical one. No vendored
    // default (it's a per-genome-build reference); required (checkIfExists fails
    // loudly on a null/missing path, same as ref_genome/ref_fai above) only when
    // BOTH run_locate and run_methylation_taxonomy are enabled -- this block is
    // evaluated unconditionally (same as centromere_bed/low_mappability_bed
    // above), so without the run_locate guard this would demand a promoter
    // reference even for runs that never call LOCATE_CN/LOCATE_METHYLATION at
    // all (confirmed: this broke the plain `--shortread false` test run, which
    // doesn't pass --run_locate).
    run_taxonomy_requested = params.run_locate.toString() == 'true' && params.run_methylation_taxonomy.toString() == 'true'
    reftss_promoters = run_taxonomy_requested
        ? file(params.reftss_promoters, checkIfExists: true)
        : file("${projectDir}/assets/NO_FILE")

    // optional gene-list CSV/TXT (see `locate methylation build-imprinted-genes`)
    // -- promoters for these genes are dropped from the aggregated output;
    // NO_FILE disables the exclusion (output unfiltered).
    imprinted_genes = params.imprinted_genes
        ? file(params.imprinted_genes, checkIfExists: true)
        : file("${projectDir}/assets/NO_FILE")

    // chr channel
    chromosome = Channel.from(params.test_chromosomes ?: (1..22))
    chromosome = chromosome.map{ chr ->
        ['chr'+chr] }

    // download/locate reference resources (dbSNP vcf, SHAPEIT4 map, 1000G panel)
    DOWNLOAD_REFERENCES(chromosome)
    vcf   = DOWNLOAD_REFERENCES.out.vcf
    gmap  = DOWNLOAD_REFERENCES.out.gmap
    panel = DOWNLOAD_REFERENCES.out.panel

    // shapeit4 reference resources keyed by chr, for joining against per-sample vcfs
    shapeit4_refs = gmap.join(panel)

    // split_bam
    split_T = SPLIT_ALIGN_T(chromosome.combine(input_T)).map {ch, meta, bam, bai -> 
                meta = meta + [chr:ch]
                [meta, bam, bai]
    }

    split_N = SPLIT_ALIGN_N(chromosome.combine(input_N)).map {ch, meta, bam, bai -> 
                meta = meta + [chr:ch]
                [meta, bam, bai]
    }
    
    // input for pileup
    input_T = split_T.map{ meta, bam, bai ->
            def info = [sampleID:meta.sampleID, type:meta.type]
            [meta.subMap('chr'), info, bam, bai]}.combine(vcf, by: 0).map{ meta, info, bam, bai, b ->
            meta = meta + [sampleID:info.sampleID, type:info.type]
            [meta, bam, bai, b]
            }.combine(ref_genome)

    input_N = split_N.map{ meta, bam, bai ->
            def info = [sampleID:meta.sampleID, type:meta.type]
            [meta.subMap('chr'), info, bam, bai]}.combine(vcf, by: 0).map{ meta, info, bam, bai, b ->
            meta = meta + [sampleID:info.sampleID, type:info.type]
            [meta, bam, bai, b]
            }.combine(ref_genome)
    

    // call var in normal and tumor
    CLAIR3_T(input_T)

    if (params.shortread.toString() == 'true'){
      MPILEUP(input_N)
      
      tmp_vcf = MPILEUP.out.vcf.map{ meta, v, tbi ->
                  [meta.subMap('chr', 'sampleID'), v, tbi]}
                  
      tmp_normal = split_N.map{ meta, bam, bai -> 
                  [meta.subMap('chr', 'sampleID'), bam, bai]}
      tmp_tumour = split_T.map{ meta, bam, bai -> 
                  [meta.subMap('chr', 'sampleID'), bam, bai]}

      WHATSHAP(tmp_vcf.join(tmp_normal).combine(ref_genome))
      vcf_phase = WHATSHAP.out.vcf.map { meta, v ->
                meta = meta + [type:'Normal']
                [meta, v]}
      idx_vcf = BCFTOOLS_INDEX_3(vcf_phase)
      
      input_haplotag_T = idx_vcf.map{ meta, v, idx ->
        [meta.subMap('sampleID','chr'), v, idx]
      }.join(tmp_tumour, by:0).combine(ref_genome)

      HAPLOTAG_BAM_T(input_haplotag_T.map{meta,v,idx,bam,bai,ref,fai ->
        meta = meta+[type:'Tumor']
        [meta,v,idx,bam,bai,ref,fai]})
      bam_haplotag = SAMTOOLS_INDEX(HAPLOTAG_BAM_T.out.bam)

      input_phase = CLAIR3_T.out.pileup.join(bam_haplotag, by:0).combine(ref_genome)
      HAPLOTAGPHASE(input_phase)

      out_bcf = BCFTOOLS_INDEX_2(HAPLOTAGPHASE.out.vcf)

      SHAPEIT4(out_bcf.map{ meta, v, idx ->
        [meta.chr, meta, v, idx]
      }.combine(shapeit4_refs, by: 0).map{ chr, meta, v, idx, gmap_f, panel_f, panel_idx ->
        [meta, v, idx, gmap_f, panel_f, panel_idx]
      })

      // annotate tumour phased vcf with battenberg haplotype/segmentation results
      shapeit_idx = BCFTOOLS_INDEX_4(SHAPEIT4.out.vcf)
      normal_for_battenberg = vcf_phase.map{ meta, v -> [meta.subMap('sampleID','chr'), v] }

      battenberg_input = HAPLOTAGPHASE.out.vcf.map{ meta, v ->
        [meta.subMap('sampleID','chr'), meta, v]
      }.join(shapeit_idx.map{ meta, v, csi ->
        [meta.subMap('sampleID','chr'), v, csi]
      }).join(normal_for_battenberg).map{ key, meta, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf ->
        [meta, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf]
      }

      BATTENBERG_PHASE(battenberg_input)

      // re-haplotag tumor bam using chromosome-scale Battenberg-corrected SHAPEIT4 vcf
      input_haplotag_T_corrected = BATTENBERG_PHASE.out.haplotag_vcf.map{ meta, v, idx ->
        [meta.subMap('sampleID','chr'), v, idx]
      }.join(tmp_tumour, by:0).combine(ref_genome).map{ meta, v, idx, bam, bai, ref, fai ->
        meta = meta + [type:'Tumor']
        [meta, v, idx, bam, bai, ref, fai]
      }
      HAPLOTAG_BAM_T_CORRECTED(input_haplotag_T_corrected)
      bam_haplotag_corrected = SAMTOOLS_INDEX_CORRECTED(HAPLOTAG_BAM_T_CORRECTED.out.bam)

      // run methylation on tumor using the corrected haplotag bam
      METYLATION_HAPLOTYPE_T(HAPLOTAG_BAM_T_CORRECTED.out.bam.join(HAPLOTAG_BAM_T_CORRECTED.out.list), ref_genome)

      if (params.run_modkit.toString() == 'true' || params.run_locate.toString() == 'true') {
        MODKIT_T(bam_haplotag_corrected.map{meta, bam, bai ->
          meta = meta + [hp:'Tumor']
          [meta, bam, bai]
        }.combine(ref_genome))
        bed_T_sr = BCFTOOLS_BGZIP_T(MODKIT_T.out.bed.map{meta, bed ->
          meta = meta + [hp:'Tumor']
          [meta, bed]
        }).map{meta, bed, idx ->
          [meta.subMap('sampleID','chr'), bed, idx]
        }
      }

      // segmentation + copy-number inference + tumour-only CN-aware methylation table (LOCATE)
      if (params.run_locate.toString() == 'true') {
        battenberg_by_sample = BATTENBERG_PHASE.out.vcf.map{ meta, v, idx ->
          [meta.subMap('sampleID'), meta.chr, v, idx]
        }.groupTuple().map{ meta, chrs, vcfs, idxs ->
          def order = (0..<chrs.size()).toList().sort(false){ a, b ->
            def ca = chrs[a].replaceFirst(/^chr/, '')
            def cb = chrs[b].replaceFirst(/^chr/, '')
            def ia = ca.isNumber() ? ca.toInteger() : (1000 + ca.hashCode())
            def ib = cb.isNumber() ? cb.toInteger() : (1000 + cb.hashCode())
            ia <=> ib
          }
          [meta, order.collect{ vcfs[it] }, order.collect{ idxs[it] }]
        }

        concat_vcf = BCFTOOLS_CONCAT(battenberg_by_sample)

        LOCATE_CN(concat_vcf.vcf, somatic_vcf_ch, centromere_bed, low_mappability_bed)

        LOCATE_METHYLATION_TUMOUR_ONLY(
          METYLATION_HAPLOTYPE_T.out.meth_h1,
          METYLATION_HAPLOTYPE_T.out.meth_h2,
          bed_T_sr,
          LOCATE_CN.out.purity_ploidy,
          LOCATE_CN.out.cn_segments,
          reftss_promoters,
          imprinted_genes,
          BATTENBERG_PHASE.out.haplotag_vcf
        )
        LOCATE_SOMATIC(
          somatic_vcf_ch,
          bam_haplotag_corrected,
          LOCATE_METHYLATION_TUMOUR_ONLY.out.cn_haplotype_map,
          LOCATE_CN.out.purity_ploidy,
          low_mappability_bed
        )
      }

    } else {
      CLAIR3_N(input_N)

      // phase normal
      modcall = MODCALL(split_N.combine(ref_genome))
      LONGPHASE(split_N.join(modcall).join(CLAIR3_N.out.pileup).combine(ref_genome))
      idx_vcf = BCFTOOLS_INDEX_1(LONGPHASE.out.vcf)
      
      // haplotag tumor bam
      bam_tumor = split_T.map{ meta, bam, bai -> 
        [meta.subMap('sampleID','chr'), bam, bai]
      }
      
      input_haplotag_T = idx_vcf.map{ meta, v, idx ->
        [meta.subMap('sampleID','chr'), v, idx]
      }.join(bam_tumor, by:0).combine(ref_genome)

      HAPLOTAG_BAM_T(input_haplotag_T.map{meta,v,idx,bam,bai,ref,fai ->
        meta = meta+[type:'Tumor']
        [meta,v,idx,bam,bai,ref,fai]})
      bam_haplotag = SAMTOOLS_INDEX(HAPLOTAG_BAM_T.out.bam)

      // haplotag normal    
      input_haplotag_N = idx_vcf.join(split_N, by:0).combine(ref_genome)
      HAPLOTAG_BAM_N(input_haplotag_N)
      
      // phase tumour vcf
      input_phase = CLAIR3_T.out.pileup.join(bam_haplotag, by:0).combine(ref_genome)
      HAPLOTAGPHASE(input_phase)
      
      // phase tumour with shapeit
      SHAPEIT4(BCFTOOLS_INDEX_2(HAPLOTAGPHASE.out.vcf).map{ meta, v, idx ->
        [meta.chr, meta, v, idx]
      }.combine(shapeit4_refs, by: 0).map{ chr, meta, v, idx, gmap_f, panel_f, panel_idx ->
        [meta, v, idx, gmap_f, panel_f, panel_idx]
      })

      // annotate tumour phased vcf with battenberg haplotype/segmentation results
      shapeit_idx = BCFTOOLS_INDEX_4(SHAPEIT4.out.vcf)
      normal_for_battenberg = LONGPHASE.out.vcf.map{ meta, v ->
        [meta.subMap('sampleID','chr'), v]
      }

      battenberg_input = HAPLOTAGPHASE.out.vcf.map{ meta, v ->
        [meta.subMap('sampleID','chr'), meta, v]
      }.join(shapeit_idx.map{ meta, v, csi ->
        [meta.subMap('sampleID','chr'), v, csi]
      }).join(normal_for_battenberg).map{ key, meta, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf ->
        [meta, tumor_vcf, shapeit_vcf, shapeit_csi, normal_vcf]
      }

      BATTENBERG_PHASE(battenberg_input)

      // Tumour methylation haplotagging:
      // By default (methylation_shared_normal_frame=true), reuse HAPLOTAG_BAM_T
      // (already tagged directly with normal LONGPHASE.out.vcf) so tumour and normal
      // share the EXACT same H1/H2 haplotype frame by construction and LOH arms stay
      // tagged to the retained normal haplotype.
      if (params.methylation_shared_normal_frame.toString() == 'true') {
        tumor_meth_bam_list = HAPLOTAG_BAM_T.out.bam.join(HAPLOTAG_BAM_T.out.list)
        tumor_meth_bam_indexed = bam_haplotag
      } else {
        input_haplotag_T_corrected = BATTENBERG_PHASE.out.vcf.map{ meta, v, idx ->
          [meta.subMap('sampleID','chr'), v, idx]
        }.join(bam_tumor, by:0).combine(ref_genome).map{ meta, v, idx, bam, bai, ref, fai ->
          meta = meta + [type:'Tumor']
          [meta, v, idx, bam, bai, ref, fai]
        }
        HAPLOTAG_BAM_T_CORRECTED(input_haplotag_T_corrected)
        tumor_meth_bam_indexed = SAMTOOLS_INDEX_CORRECTED(HAPLOTAG_BAM_T_CORRECTED.out.bam)
        tumor_meth_bam_list = HAPLOTAG_BAM_T_CORRECTED.out.bam.join(HAPLOTAG_BAM_T_CORRECTED.out.list)
      }

      // run methylation on normal and tumor
      METYLATION_HAPLOTYPE_T(tumor_meth_bam_list, ref_genome)
      METYLATION_HAPLOTYPE_N(HAPLOTAG_BAM_N.out.bam.join(HAPLOTAG_BAM_N.out.list), ref_genome)

      if (params.run_modkit.toString() == 'true' || params.run_locate.toString() == 'true') {
        MODKIT_T(tumor_meth_bam_indexed.map{meta, bam, bai ->
          meta = meta + [hp:'Tumor']
          [meta, bam, bai]
        }.combine(ref_genome))

        bed_T = BCFTOOLS_BGZIP_T(MODKIT_T.out.bed.map{meta, bed ->
          meta = meta + [hp:'Tumor']
          [meta, bed]
        }).map{meta, bed, idx ->
          [meta.subMap('sampleID','chr'), bed, idx]
        }
      }

      if (params.run_modkit.toString() == 'true') {
        // modkit normal + tumor-normal DMR
        MODKIT_N(split_N.map{meta, bam, bai ->
          meta = meta + [hp:'Normal']
          [meta, bam, bai]
        }.combine(ref_genome))

        bed_N = BCFTOOLS_BGZIP_N(MODKIT_N.out.bed.map{meta, bed ->
          meta = meta + [hp:'Normal']
          [meta, bed]
        }).map{meta, bed, idx ->
          [meta.subMap('sampleID','chr'), bed, idx]
        }

        // dmr tumor-normal
        DMR(bed_T.join(bed_N).combine(ref_genome).map{meta, bed1, idx1, bed2, idx2, ref, idx ->
          meta = meta + [type:'Tumor-Normal']
          [meta, bed1, idx1, bed2, idx2, ref, idx]
        })
      }

      // segmentation + copy-number + methylation inference (LOCATE)
      if (params.run_locate.toString() == 'true') {
        battenberg_by_sample = BATTENBERG_PHASE.out.vcf.map{ meta, v, idx ->
          [meta.subMap('sampleID'), meta.chr, v, idx]
        }.groupTuple().map{ meta, chrs, vcfs, idxs ->
          def order = (0..<chrs.size()).toList().sort(false){ a, b ->
            def ca = chrs[a].replaceFirst(/^chr/, '')
            def cb = chrs[b].replaceFirst(/^chr/, '')
            def ia = ca.isNumber() ? ca.toInteger() : (1000 + ca.hashCode())
            def ib = cb.isNumber() ? cb.toInteger() : (1000 + cb.hashCode())
            ia <=> ib
          }
          [meta, order.collect{ vcfs[it] }, order.collect{ idxs[it] }]
        }

        concat_vcf = BCFTOOLS_CONCAT(battenberg_by_sample)

        LOCATE_CN(concat_vcf.vcf, somatic_vcf_ch, centromere_bed, low_mappability_bed)

        LOCATE_METHYLATION(
          METYLATION_HAPLOTYPE_T.out.meth_h1,
          METYLATION_HAPLOTYPE_T.out.meth_h2,
          bed_T,
          METYLATION_HAPLOTYPE_N.out.meth_h1,
          METYLATION_HAPLOTYPE_N.out.meth_h2,
          LOCATE_CN.out.purity_ploidy,
          LOCATE_CN.out.cn_segments,
          reftss_promoters,
          imprinted_genes,
          BATTENBERG_PHASE.out.vcf,
          LONGPHASE.out.vcf
        )
        LOCATE_SOMATIC(
          somatic_vcf_ch,
          tumor_meth_bam_indexed,
          LOCATE_METHYLATION.out.cn_haplotype_map,
          LOCATE_CN.out.purity_ploidy,
          low_mappability_bed
        )
      }
    }
  }
}

