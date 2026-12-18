#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(vcfR)
  library(dplyr)
  library(tidyr)
})

suppressPackageStartupMessages(library(Battenberg))

option_list <- list(
  make_option('--tumor',   type = 'character', help = 'HAPLOTAGPHASE tumor VCF (bgzipped)'),
  make_option('--shapeit', type = 'character', help = 'SHAPEIT4 phased VCF (bgzipped)'),
  make_option('--normal',  type = 'character', help = 'Normal sample VCF with DP/AD (bgzipped)'),
  make_option('--output',  type = 'character', help = 'Output VCF path (plain .vcf, will be bgzipped)'),
  make_option('--output-haplotag', type = 'character', default = NULL, dest = 'output_haplotag',
              help = 'Optional chromosome-scale Battenberg-corrected SHAPEIT4 VCF for haplotagging (plain .vcf)'),
  make_option('--sample',  type = 'character', help = 'Sample ID'),
  make_option('--chr',     type = 'character', help = 'Chromosome'),
  make_option('--qual',    type = 'double', default = 10, help = 'Minimum QUAL for tumor records [default %default]'),
  make_option('--min-dp-tumor', type = 'integer', default = 15, dest = 'min_dp_tumor', help = 'Minimum tumor DP for segmentation [default %default]'),
  make_option('--phasing-gamma', type = 'double', default = 3, dest = 'phasing_gamma', help = 'PCF gamma multiplier [default %default]'),
  make_option('--phasing-kmin',  type = 'integer', default = 3, dest = 'phasing_kmin', help = 'PCF kmin [default %default]')
)
opt <- parse_args(OptionParser(option_list = option_list))

read_vcf <- function(path) {
  vcf <- read.vcfR(path, verbose = FALSE) %>% vcfR2tidy(info_only = FALSE)

  fix <- vcf$fix %>%
    select(ChromKey, CHROM, POS, REF, ALT, QUAL, FILTER)

  gt <- vcf$gt %>%
    select(ChromKey, POS, gt_DP, gt_AD, gt_GT, gt_PS)

  inner_join(fix, gt, by = c('ChromKey', 'POS')) %>%
    select(-ChromKey) %>%
    distinct() %>%
    tidyr::separate(gt_AD, into = c('NR', 'NV'), convert = TRUE, extra = 'drop', fill = 'right') %>%
    mutate(BAF = NV / (NR + NV)) %>%
    tidyr::separate(gt_GT, sep = '\\|', into = c('H1', 'H2'), remove = FALSE)
}

read_vcf_shapeit <- function(path) {
  vcf <- read.vcfR(path, verbose = FALSE) %>% vcfR2tidy(info_only = FALSE)

  fix <- vcf$fix %>%
    select(ChromKey, CHROM, POS, REF, ALT, QUAL, FILTER)

  gt <- vcf$gt %>%
    select(ChromKey, POS, gt_GT)

  inner_join(fix, gt, by = c('ChromKey', 'POS')) %>%
    select(-ChromKey) %>%
    distinct() %>%
    tidyr::separate(gt_GT, sep = '\\|', into = c('H1', 'H2'), remove = FALSE)
}

message('Reading tumor VCF: ', opt$tumor)
tumor <- read_vcf(opt$tumor) %>%
  filter(REF %in% c('A', 'G', 'C', 'T'), ALT %in% c('A', 'G', 'C', 'T')) %>%
  mutate(BAF_H1_LP = ifelse(H1 == '1', BAF, 1 - BAF)) %>%
  mutate(BAF_H2_LP = ifelse(H2 == '1', BAF, 1 - BAF))

message('Reading SHAPEIT4 VCF: ', opt$shapeit)
shapeit <- read_vcf_shapeit(opt$shapeit) %>%
  filter(REF %in% c('A', 'G', 'C', 'T'), ALT %in% c('A', 'G', 'C', 'T'))

message('Reading normal VCF: ', opt$normal)
normal_full <- read_vcf(opt$normal) %>%
  filter(REF %in% c('A', 'G', 'C', 'T'), ALT %in% c('A', 'G', 'C', 'T'))

normal <- normal_full %>%
  select(CHROM, POS, gt_DP)

normal_phase <- normal_full %>%
  filter(gt_GT != '1/1', gt_GT != '0/0', gt_GT != '1|1', gt_GT != '0|0') %>%
  select(CHROM, POS, H1_NORMAL = H1, H2_NORMAL = H2)

message('mean DP tumor=', round(mean(tumor$gt_DP, na.rm = TRUE), 2),
        ' normal=', round(mean(normal$gt_DP, na.rm = TRUE), 2))

# gt_DP_T / gt_DP_N (raw per-position tumor/normal depth, kept un-divided) are
# passed through as-is rather than combined into a DR ratio here. This script
# runs once per chromosome (see --chr / BATTENBERG_PHASE's per-chromosome
# tag), so computing/normalizing a depth ratio at this point would only ever
# see one chromosome's depths -- a per-chromosome ratio would normalize each
# chromosome against its own depth, erasing real chromosome-level CN signal
# (e.g. an arm-level gain would partly cancel against its own normalization
# factor). DR must be derived downstream from these raw DP_T/DP_N values
# once all chromosomes are combined for a sample, using the genome-wide mean.
# Site selection: a position is a usable SNP if the NORMAL is heterozygous
# there (the correct definition of "this is a real germline SNP site"), NOT
# if the tumor's own genotype looks heterozygous. Filtering on the tumor's
# genotype (as this used to do, via gt_GT_LP) is circular with respect to
# LOH: a true LOH event makes the tumor homozygous at every one of that
# region's real germline-het sites by definition, so the old filter
# silently discarded exactly the positions where LOH is happening --
# turning "there is a real, strong CN signal here" into "there is no data
# here" instead of letting BAF (computed from the tumor's own read counts
# below) show the extreme value LOH actually produces. inner_join against
# normal_phase (already computed above from the NORMAL's genotype) fixes
# this; BAF itself still comes from the tumor's read counts (via `tumor`'s
# own BAF column) so LOH is now visible as BAF near 0 or 1, not missing.
join <- tumor %>%
  inner_join(normal_phase, by = c('CHROM', 'POS')) %>%
  left_join(shapeit, by = c('CHROM', 'POS'), suffix = c('_LP', '_SI')) %>%
  filter(FILTER_LP == 'PASS') %>%
  # BAF_H1_SI/BAF_H2_SI must be a complementary pair (sum to 1) for every
  # downstream step (PHASED_H1/H2's uniform flip, and prepare-table
  # from-vcf's min(BAF_H1,BAF_H2) fold) to work correctly. The H1_SI/H2_SI-
  # based flip below is only a valid re-orientation when SHAPEIT4 phased a
  # true heterozygous call (H1_SI != H2_SI) -- at a SHAPEIT4-homozygous
  # site (H1_SI == H2_SI, confirmed ~48% of chr1's positions), both
  # formulas take the SAME ifelse branch, producing BAF_H1_SI == BAF_H2_SI
  # == raw BAF (sum = 2*BAF, not 1) instead of a complementary pair -- this
  # non-complementary value then propagates unchanged through every later
  # step (PHASED_H1/H2 flips both together, preserving whatever sum they
  # already had), which is why ~95% of chr1's FINAL exported baf values
  # ended up >0.5 despite the downstream min() fold. At a SHAPEIT4-
  # homozygous site there is no real haplotype asymmetry for H1_SI/H2_SI to
  # resolve anyway, so fold BAF directly to the minor-allele convention
  # there instead (a true, always-complementary pair: min(BAF,1-BAF) and
  # its complement 1-min(BAF,1-BAF)).
  mutate(BAF_H1_SI = ifelse(H1_SI == H2_SI,
                             pmin(BAF, 1 - BAF),
                             ifelse(H1_SI == '1', BAF, 1 - BAF))) %>%
  mutate(BAF_H2_SI = ifelse(H1_SI == H2_SI,
                             pmax(BAF, 1 - BAF),
                             ifelse(H2_SI == '1', BAF, 1 - BAF))) %>%
  filter(QUAL_LP >= opt$qual) %>%
  left_join(normal, by = c('CHROM', 'POS'), suffix = c('_T', '_N'))

seg_input <- join %>%
  filter(gt_DP_T > opt$min_dp_tumor, QUAL_LP > opt$min_dp_tumor) %>%
  filter(!is.na(BAF_H1_SI), !is.na(BAF_H2_SI)) %>%
  distinct(CHROM, POS, .keep_all = TRUE) %>%
  arrange(CHROM, POS)

result <- join %>%
  mutate(SEGMENT_H1 = NA_real_, PHASED_H1 = NA_real_, PHASED_H2 = NA_real_,
         ORIENTATION_SEGMENT = NA_integer_)

# selectFastPcf's runFastPcf (n < 1000 branch) hardcodes L = 8 and requires
# n >= 6*L = 48 data points, otherwise filterMarkS4 indexes with mixed
# positive/negative subscripts and errors out.
MIN_SEG_POINTS <- 49
orientation_intervals <- data.frame()

if (nrow(seg_input) >= MIN_SEG_POINTS) {
  sdev <- Battenberg:::getMad(
    ifelse(seg_input$BAF_H1_SI < 0.5, seg_input$BAF_H1_SI, 1 - seg_input$BAF_H1_SI),
    k = 25
  )
  if (is.na(sdev) || sdev < 0.002) sdev <- 0.002

  hap_segs <- Battenberg:::selectFastPcf(
    seg_input$BAF_H1_SI,
    kmin = opt$phasing_kmin,
    gamma = opt$phasing_gamma * sdev,
    yest = TRUE
  )

  # selectFastPcf returns a piecewise-constant fitted orientation at the SNPs
  # used for segmentation. The previous implementation joined those values
  # back by exact SNP position, so only segmentation-input records were
  # swapped. Other phased germline variants inside the same segment retained
  # the opposite orientation and the corrected VCF became internally
  # inconsistent. Expand each fitted run to a genomic interval before applying
  # the orientation. Boundaries between adjacent runs are placed halfway
  # between their nearest informative markers; sequence outside the first and
  # last informative markers remains unresolved.
  seg_input$SEGMENT_H1 <- hap_segs$yhat
  seg_input$ORIENTATION_SEGMENT <- cumsum(
    c(TRUE, abs(diff(seg_input$SEGMENT_H1)) > 1e-12)
  )

  orientation_intervals <- seg_input %>%
    group_by(ORIENTATION_SEGMENT) %>%
    summarise(
      CHROM = first(CHROM),
      marker_start = min(POS),
      marker_end = max(POS),
      SEGMENT_H1 = first(SEGMENT_H1),
      n_orientation_markers = n(),
      .groups = 'drop'
    ) %>%
    arrange(marker_start)

  orientation_intervals$start <- orientation_intervals$marker_start
  orientation_intervals$end <- orientation_intervals$marker_end
  if (nrow(orientation_intervals) > 1) {
    boundaries <- floor(
      (orientation_intervals$marker_end[-nrow(orientation_intervals)] +
       orientation_intervals$marker_start[-1]) / 2
    )
    orientation_intervals$end[-nrow(orientation_intervals)] <- boundaries
    orientation_intervals$start[-1] <- boundaries + 1
  }

  interval_index <- findInterval(result$POS, orientation_intervals$start)
  in_interval <- interval_index > 0
  in_interval[in_interval] <-
    result$POS[in_interval] <= orientation_intervals$end[interval_index[in_interval]]
  result$ORIENTATION_SEGMENT[in_interval] <-
    orientation_intervals$ORIENTATION_SEGMENT[interval_index[in_interval]]
  result$SEGMENT_H1[in_interval] <-
    orientation_intervals$SEGMENT_H1[interval_index[in_interval]]
  result <- result %>%
    mutate(
      PHASED_H1 = ifelse(
        is.na(SEGMENT_H1), NA_real_,
        ifelse(SEGMENT_H1 < 0.5, 1 - BAF_H1_SI, BAF_H1_SI)
      ),
      PHASED_H2 = ifelse(
        is.na(SEGMENT_H1), NA_real_,
        ifelse(SEGMENT_H1 < 0.5, 1 - BAF_H2_SI, BAF_H2_SI)
      )
    )
} else {
  message('Only ', nrow(seg_input), ' positions passed segmentation filters (gt_DP_T > ', opt$min_dp_tumor,
          ' & QUAL_LP > ', opt$min_dp_tumor, '); need >= ', MIN_SEG_POINTS,
          ' for PCF segmentation. Output will carry empty annotations.')
}

# --- determine whether the corrected tumor H1 frame is globally flipped ---
# --- relative to the normal LONGPHASE H1 frame, at shared het sites ---
concordance <- result %>%
  filter(!is.na(SEGMENT_H1)) %>%
  mutate(CORRECTED_H1 = ifelse(SEGMENT_H1 < 0.5, H2_LP, H1_LP)) %>%
  # H1_NORMAL/H2_NORMAL already came through `join`'s inner_join(normal_phase, ...)
  # above (that's now the site-selection join, not a separate later step) --
  # re-joining normal_phase here would create duplicate/suffixed columns.
  filter(!is.na(CORRECTED_H1), !is.na(H1_NORMAL))

global_flip <- FALSE
if (nrow(concordance) > 0) {
  discordant <- mean(concordance$CORRECTED_H1 != concordance$H1_NORMAL)
  message('Tumor-H1 vs normal-H1 discordance at ', nrow(concordance),
          ' shared het sites: ', round(discordant, 4))
  if (discordant > 0.5) {
    global_flip <- TRUE
    message('Tumor H1 frame is flipped relative to normal H1; applying global swap.')
  }
} else {
  message('No shared het sites with normal for H1/H2 frame alignment; skipping global swap check.')
}

if (global_flip) {
  result <- result %>%
    mutate(
      SEGMENT_H1 = ifelse(is.na(SEGMENT_H1), NA_real_, 1 - SEGMENT_H1),
      tmp = PHASED_H1, PHASED_H1 = PHASED_H2, PHASED_H2 = tmp
    ) %>%
    select(-tmp)
  if (nrow(orientation_intervals) > 0) {
    orientation_intervals$SEGMENT_H1 <- 1 - orientation_intervals$SEGMENT_H1
  }
}

# --- annotate the original tumor VCF and write output ---
message('Writing annotated VCF: ', opt$output)

vcf_in <- read.vcfR(opt$tumor, verbose = FALSE)

ann <- result %>%
  transmute(
    CHROM, POS,
    BAF_H1 = PHASED_H1,
    BAF_H2 = PHASED_H2,
    DP_T = gt_DP_T,
    DP_N = gt_DP_N,
    SEGMENT_H1 = SEGMENT_H1,
    ORIENTATION_SEGMENT = ORIENTATION_SEGMENT,
    SWAP = !is.na(SEGMENT_H1) & SEGMENT_H1 < 0.5
  )

fix_df <- as.data.frame(vcf_in@fix, stringsAsFactors = FALSE)
key <- paste(fix_df$CHROM, fix_df$POS, sep = ':')
ann_key <- paste(ann$CHROM, ann$POS, sep = ':')
idx <- match(key, ann_key)

fmt_num <- function(x, digits = 4) {
  out <- rep('.', length(x))
  ok <- !is.na(x)
  out[ok] <- formatC(x[ok], format = 'f', digits = digits)
  out
}

baf_h1 <- fmt_num(ann$BAF_H1[idx])
baf_h2 <- fmt_num(ann$BAF_H2[idx])
dp_t   <- fmt_num(ann$DP_T[idx], digits = 0)
dp_n   <- fmt_num(ann$DP_N[idx], digits = 0)
seg_h1 <- fmt_num(ann$SEGMENT_H1[idx])
orientation_segment <- fmt_num(ann$ORIENTATION_SEGMENT[idx], digits = 0)

# The BAF/depth annotations above exist only at sites shared with the matched
# normal. Re-haplotagging, however, consumes every phased heterozygous record in
# the tumour VCF. Apply the interval orientation directly to all VCF positions,
# including phased tumour records absent from the tumour-normal BAF join.
segment_for_vcf <- rep(NA_real_, nrow(fix_df))
orientation_for_vcf <- rep(NA_integer_, nrow(fix_df))
if (nrow(orientation_intervals) > 0) {
  vcf_pos <- as.integer(fix_df$POS)
  vcf_interval_index <- findInterval(vcf_pos, orientation_intervals$start)
  vcf_in_interval <- vcf_interval_index > 0
  vcf_in_interval[vcf_in_interval] <-
    vcf_pos[vcf_in_interval] <= orientation_intervals$end[vcf_interval_index[vcf_in_interval]]
  segment_for_vcf[vcf_in_interval] <-
    orientation_intervals$SEGMENT_H1[vcf_interval_index[vcf_in_interval]]
  orientation_for_vcf[vcf_in_interval] <-
    orientation_intervals$ORIENTATION_SEGMENT[vcf_interval_index[vcf_in_interval]]
}
seg_h1 <- fmt_num(segment_for_vcf)
orientation_segment <- fmt_num(orientation_for_vcf, digits = 0)

new_info <- paste0('BAF_H1=', baf_h1, ';BAF_H2=', baf_h2, ';DP_T=', dp_t, ';DP_N=', dp_n,
                   ';SEGMENT_H1=', seg_h1, ';ORIENTATION_SEGMENT=', orientation_segment)
existing_info <- fix_df$INFO
existing_info[is.na(existing_info) | existing_info == '.'] <- ''
sep <- ifelse(existing_info == '', '', ';')
fix_df$INFO <- paste0(existing_info, sep, new_info)
vcf_in@fix[, 'INFO'] <- fix_df$INFO

vcf_in@meta <- c(
  vcf_in@meta,
  '##INFO=<ID=BAF_H1,Number=1,Type=Float,Description="Battenberg-corrected B-allele frequency for haplotype 1">',
  '##INFO=<ID=BAF_H2,Number=1,Type=Float,Description="Battenberg-corrected B-allele frequency for haplotype 2">',
  '##INFO=<ID=DP_T,Number=1,Type=Integer,Description="Raw tumor read depth at this position (un-normalized; combine with DP_N downstream across all chromosomes for a genome-wide-normalized depth ratio)">',
  '##INFO=<ID=DP_N,Number=1,Type=Integer,Description="Raw normal read depth at this position (un-normalized; combine with DP_T downstream across all chromosomes for a genome-wide-normalized depth ratio)">',
  '##INFO=<ID=SEGMENT_H1,Number=1,Type=Float,Description="PCF segment value for haplotype 1 BAF, expanded across its genomic orientation interval">',
  '##INFO=<ID=ORIENTATION_SEGMENT,Number=1,Type=Integer,Description="Chromosome-local Battenberg orientation interval identifier">'
)

# --- swap GT alleles where SEGMENT_H1 < 0.5, so the output VCF reflects ---
# --- the Battenberg-corrected haplotype assignment for re-haplotagging ---
swap <- !is.na(segment_for_vcf) & segment_for_vcf < 0.5

if (any(swap)) {
  gt_mat <- vcf_in@gt
  fmt <- gt_mat[, 'FORMAT']
  gt_field_idx <- sapply(strsplit(fmt, ':'), function(x) match('GT', x))

  sample_cols <- colnames(gt_mat)[colnames(gt_mat) != 'FORMAT']
  for (col in sample_cols) {
    values <- strsplit(gt_mat[, col], ':')
    swapped <- mapply(function(v, fi, do_swap) {
      if (do_swap && !is.na(fi) && !is.na(v[fi])) {
        gt <- v[fi]
        sep <- if (grepl('\\|', gt)) '|' else if (grepl('/', gt)) '/' else NA
        if (!is.na(sep)) {
          alleles <- strsplit(gt, sep, fixed = TRUE)[[1]]
          if (length(alleles) == 2) {
            v[fi] <- paste(alleles[2], alleles[1], sep = sep)
          }
        }
      }
      paste(v, collapse = ':')
    }, values, gt_field_idx, swap, SIMPLIFY = TRUE)
    gt_mat[, col] <- swapped
  }
  vcf_in@gt <- gt_mat
}

write.vcf(vcf_in, file = opt$output)

# write.vcf always writes .vcf.gz; rename if needed to match requested --output
written <- paste0(opt$output, ifelse(grepl('\\.gz$', opt$output), '', '.gz'))
if (written != opt$output && file.exists(written)) {
  file.rename(written, opt$output)
}

# --- optional: write chromosome-scale Battenberg-corrected SHAPEIT4 VCF ---
# --- for haplotagging short-read-normal cohorts (e.g. PDO organoids)    ---
if (!is.null(opt$output_haplotag) && nzchar(opt$output_haplotag)) {
  message('Writing Battenberg-corrected SHAPEIT4 haplotag VCF: ', opt$output_haplotag)
  contig_lines <- grep('^##contig=', vcf_in@meta, value = TRUE)
  sample_name <- if (!is.null(opt$sample) && nzchar(opt$sample)) opt$sample else 'TUMOR'
  hdr <- c(
    '##fileformat=VCFv4.2',
    contig_lines,
    '##INFO=<ID=SEGMENT_H1,Number=1,Type=Float,Description="PCF segment value for haplotype 1 BAF, expanded across its genomic orientation interval">',
    '##INFO=<ID=ORIENTATION_SEGMENT,Number=1,Type=Integer,Description="Chromosome-local Battenberg orientation interval identifier">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Battenberg-corrected SHAPEIT4 phased genotype">',
    '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set (1-based start of Battenberg orientation interval)">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Tumour allelic depths for REF and ALT">',
    paste(c('#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', sample_name), collapse = '\t')
  )

  si_het <- shapeit %>%
    filter(H1 %in% c('0', '1'), H2 %in% c('0', '1'), H1 != H2) %>%
    distinct(CHROM, POS, .keep_all = TRUE) %>%
    arrange(POS)

  tumor_ad <- tumor %>%
    select(CHROM, POS, REF, ALT, NR, NV) %>%
    distinct(CHROM, POS, REF, ALT, .keep_all = TRUE)

  si_het <- si_het %>%
    left_join(tumor_ad, by = c('CHROM', 'POS', 'REF', 'ALT'))

  body_lines <- character(0)
  if (nrow(si_het) > 0 && nrow(orientation_intervals) > 0) {
    si_pos <- as.integer(si_het$POS)
    si_idx <- findInterval(si_pos, orientation_intervals$start)
    si_in <- si_idx > 0
    si_in[si_in] <- si_pos[si_in] <= orientation_intervals$end[si_idx[si_in]]
    if (any(si_in)) {
      si_sub <- si_het[si_in, , drop = FALSE]
      iv_idx <- si_idx[si_in]
      seg_vals <- orientation_intervals$SEGMENT_H1[iv_idx]
      orient_ids <- orientation_intervals$ORIENTATION_SEGMENT[iv_idx]
      ps_vals <- orientation_intervals$start[iv_idx]
      do_swap <- !is.na(seg_vals) & seg_vals < 0.5
      gt_h1 <- ifelse(do_swap, si_sub$H2, si_sub$H1)
      gt_h2 <- ifelse(do_swap, si_sub$H1, si_sub$H2)
      gt_str <- paste0(gt_h1, '|', gt_h2)
      nr_val <- ifelse(is.na(si_sub$NR), 0L, as.integer(si_sub$NR))
      nv_val <- ifelse(is.na(si_sub$NV), 0L, as.integer(si_sub$NV))
      ad_str <- paste0(nr_val, ',', nv_val)
      info_str <- paste0('SEGMENT_H1=', fmt_num(seg_vals), ';ORIENTATION_SEGMENT=', orient_ids)
      smp_str <- paste0(gt_str, ':', ps_vals, ':', ad_str)
      body_lines <- paste(
        si_sub$CHROM, as.integer(si_sub$POS), '.', si_sub$REF, si_sub$ALT,
        '.', 'PASS', info_str, 'GT:PS:AD', smp_str,
        sep = '\t'
      )
    }
  }
  writeLines(c(hdr, body_lines), con = opt$output_haplotag)
  message('Wrote ', length(body_lines), ' phased SHAPEIT4 records to haplotag VCF.')
}

message('Done.')
