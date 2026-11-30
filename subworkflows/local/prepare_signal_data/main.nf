#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * Subworkflow: PREPARE_SIGNAL_DATA
 * Purpose: Prepare signal-level data for downstream analysis (Tombo, f5c, Yanocomp, Xpore).
 *
 * Inputs:
 *   - mapped_fastqs:   [ val(meta), path(fastq) ] - unified channel for all mapped FASTQs
 *   - mapped_bams:     [ val(meta), path(bam), path(bai) ] - unified channel for all mapped BAMs
 *   - fast5_dirs:      [ val(type), path(fast5_dir) ] - one FAST5 directory per sample type
 *
 * Outputs:
 *   - single_fast5: [ val(meta), path(fast5) ] - single-read FAST5 files for Tombo
 *   - f5c_ready:    [ val(meta), path(fastq), path(bam), path(bai), path(fast5) ] - for f5c processing
 *
 * Note: Data is processed dynamically based on meta.rrna and meta.type.
 *       No hardcoded target types - supports any rRNA target.
 */

include { EXTRACT_READ_IDS      } from '../../../modules/local/extract_read_ids'
include { FAST5_SUBSET          } from '../../../modules/local/fast5_subset'
include { MULTI_TO_SINGLE_FAST5 } from '../../../modules/local/multi_to_single_fast5'

workflow PREPARE_SIGNAL_DATA {
    take:
        mapped_fastqs     // [ val(meta), path(fastq) ] - unified channel
        mapped_bams       // [ val(meta), path(bam), path(bai) ] - unified channel
        fast5_dirs        // [ val(type), path(fast5_dir) ] - one FAST5 directory per sample type

    main:
        // Join mapped FASTQs with BAMs by sample ID
        // Result: [ meta, fastq, bam, bai ]
        ch_mapped_all = mapped_fastqs.join(mapped_bams)

        // 1. Extract read IDs from mapped FASTQ files
        ch_fastqs_for_ids = ch_mapped_all.map { meta, fastq, _bam, _bai -> [ meta, fastq ] }
        EXTRACT_READ_IDS ( ch_fastqs_for_ids )

        // 2. Subset the FAST5 directory to get relevant files
        // Select correct FAST5 directory based on sample type (native/ivt)
        ch_fast5_subset_input = EXTRACT_READ_IDS.out.read_ids
            .map { meta, read_ids -> [ meta.type, meta, read_ids ] }
            .combine(fast5_dirs, by: 0)
            .map { _type, meta, read_ids, fast5_dir -> [ meta, read_ids, fast5_dir ] }

        FAST5_SUBSET ( ch_fast5_subset_input )

        // 3. Convert multi-read FAST5 to single-read FAST5 for Tombo
        MULTI_TO_SINGLE_FAST5 ( FAST5_SUBSET.out.fast5 )

        // Prepare input for f5c: [ meta, fastq, bam, bai, fast5 ]
        // Join original inputs (fastq, bam, bai) with subsetted fast5s
        ch_f5c_ready = ch_mapped_all
            .join(FAST5_SUBSET.out.fast5)
            .map { meta, fastq, bam, bai, fast5 ->
                [ meta, fastq, bam, bai, fast5 ]
            }

    emit:
        single_fast5 = MULTI_TO_SINGLE_FAST5.out.fast5  // [ val(meta), path(fast5) ]
        f5c_ready    = ch_f5c_ready                      // [ val(meta), path(fastq), path(bam), path(bai), path(fast5) ]
}
