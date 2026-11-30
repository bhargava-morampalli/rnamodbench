#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * RNAMODBENCH Workflow
 *
 * Dynamic RNA modification detection pipeline supporting arbitrary target rRNA types.
 * Samples are mapped directly to their designated references based on the 'target' column
 * in the samplesheet (no dual-mapping overhead).
 */

include { MAPPING_RRNA         } from '../subworkflows/local/mapping_rrna'
include { QC_STATS             } from '../subworkflows/local/qc_stats'
include { PREPARE_SIGNAL_DATA  } from '../subworkflows/local/prepare_signal_data'
include { SIGNAL_PROCESSING    } from '../subworkflows/local/signal_processing'
include { MODIFICATION_CALLING } from '../subworkflows/local/modification_calling'
include { DOWNSTREAM_ANALYSIS  } from '../modules/local/downstream_analysis'
include { GENERATE_ERROR_REPORT } from '../modules/local/generate_error_report'
include { UNTARFAST5           } from '../modules/local/untarfast5'
include { samplesheetToList     } from 'plugin/nf-schema'

// Canonical identity of a FAST5 source: real path for local files, full URI for remote ones
def fast5SourceKey(Path p) {
    return p.toUri().scheme == 'file' ? p.toRealPath().toString() : p.toUriString()
}

workflow RNAMODBENCH {
    // =========================================================================
    // PARSE REFERENCES CSV
    // =========================================================================
    // Format: target,reference (e.g., 16s,/path/to/16s.fa)
    // Creates channel: [ val(target), path(reference) ]

    if (params.references) {
        ch_references = channel
            .fromPath(params.references, checkIfExists: true)
            .splitCsv(header: true)
            .map { row ->
                def target = row instanceof Map ? row.target : row[0]
                def reference = row instanceof Map ? row.reference : row[1]
                def ref_file = file(reference, checkIfExists: true)
                target = target.toString().toLowerCase()
                [ target, ref_file ]
            }

        // Also create a reference map for downstream use
        ch_ref_map = ch_references.collect().map { ref_list ->
            def ref_map = [:]
            if (ref_list && ref_list[0] instanceof List) {
                ref_list.each { item ->
                    def target = item[0]
                    def ref_file = item[1]
                    ref_map[target.toString()] = ref_file
                }
            } else {
                ref_list.collate(2).each { item ->
                    if (item.size() == 2) {
                        def target = item[0]
                        def ref_file = item[1]
                        ref_map[target.toString()] = ref_file
                    }
                }
            }
            ref_map
        }
    } else if (params.ref_16s && params.ref_23s) {
        // DEPRECATED: Support legacy ref_16s/ref_23s parameters for backwards compatibility
        log.warn "Using deprecated ref_16s/ref_23s parameters. Please migrate to --references CSV format."
        ch_references = channel.of(
            ['16s', file(params.ref_16s, checkIfExists: true)],
            ['23s', file(params.ref_23s, checkIfExists: true)]
        )
        ch_ref_map = channel.value([
            '16s': file(params.ref_16s),
            '23s': file(params.ref_23s)
        ])
    } else {
        error "ERROR: Please provide --references parameter (CSV file mapping targets to reference FASTA files)"
    }

    // =========================================================================
    // PARSE SAMPLESHEET
    // =========================================================================
    // Creates ch_samples: [ val(meta), path(fastq), path(fast5_dir_or_archive) ]
    //         reads:      [ val(meta), path(fastq) ]
    // meta contains: id, single_end, type, replicate, rrna

    // samplesheetToList validates every row against assets/schema_input.json
    // (patterns, allowed values, file/dir existence) and returns [ meta, fastq, fast5 ]
    ch_samples = channel
        .fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .map { meta, fastq, fast5 ->
            [ meta + [ single_end: true, rrna: meta.rrna.toLowerCase() ], fastq, fast5 ]
        }

    reads = ch_samples.map { meta, fastq, _fast5 -> [ meta, fastq ] }

    // Get unique targets from samplesheet for validation
    ch_targets = reads.map { meta, _fastq -> meta.rrna }.unique()

    // Validate that all targets in samplesheet have corresponding references
    ch_targets
        .combine(ch_ref_map)
        .map { target, ref_map ->
            if (!ref_map.containsKey(target)) {
                error "ERROR: Target '${target}' in samplesheet has no corresponding reference in references CSV. Available: ${ref_map.keySet()}"
            }
        }
        .collect()

    // Validate that each target+replicate has both native AND IVT samples
    // All downstream modification calling tools require native vs IVT comparison
    reads
        .map { meta, _fastq ->
            def key = "${meta.rrna}_${meta.replicate}"
            [ key, meta.type ]
        }
        .groupTuple()
        .map { key, types ->
            def has_native = types.contains('native')
            def has_ivt = types.contains('ivt')
            if (!has_native || !has_ivt) {
                def missing = []
                if (!has_native) missing << 'native'
                if (!has_ivt) missing << 'ivt'
                error "ERROR: Target+replicate '${key}' is missing ${missing.join(' and ')} sample(s). " +
                      "All modification calling tools require both native and IVT samples for comparison."
            }
        }
        .collect()

    // =========================================================================
    // MAPPING
    // =========================================================================
    // Maps each sample ONCE to its designated reference (based on meta.rrna)

    MAPPING_RRNA(reads, ch_references)

    // Drop BAMs with too few primary mapped reads (e.g. a sample with no reads for a target).
    // Counts come from samtools flagstat; an unparsable/empty flagstat (stub runs) counts as -1 = keep.
    
    ch_mapped_counts = MAPPING_RRNA.out.flagstat.map { meta, flagstat ->
        def line = flagstat.readLines().find { l -> l.contains('primary mapped') }
        [ meta, line ? (line.tokenize(' ')[0] as long) : -1L ]
    }

    ch_bams_checked = MAPPING_RRNA.out.mapped_bams
        .join(ch_mapped_counts)
        .branch { _meta, _bam, _bai, n_mapped ->
            pass: n_mapped < 0 || n_mapped >= params.min_mapped_reads
            fail: true
        }

    ch_bams_checked.fail.map { meta, _bam, _bai, n_mapped ->
        log.warn "Skipping '${meta.id}': ${n_mapped} primary mapped reads (< --min_mapped_reads ${params.min_mapped_reads})"
    }

    ch_mapped_bams = ch_bams_checked.pass.map { meta, bam, bai, _n -> [ meta, bam, bai ] }

    // =========================================================================
    // QC STATS
    // =========================================================================
    // Unified BAM channel - QC_STATS processes all BAMs regardless of target

    QC_STATS(ch_mapped_bams)

    // =========================================================================
    // PREPARE SIGNAL DATA
    // =========================================================================
    // Pooled FAST5 mode: exactly one FAST5 source (directory or .tar.gz) per sample type.
    ch_fast5_sources = ch_samples
        .map { meta, _fastq, fast5 -> [ meta.type, fast5SourceKey(fast5), fast5 ] }
        .unique { type, key, _fast5 -> [ type, key ] }
        .groupTuple()
        .map { type, keys, fast5s ->
            if (keys.size() != 1) {
                error "ERROR: Pooled FAST5 mode requires exactly one FAST5 directory for type '${type}'. Found ${keys.size()}: ${keys.sort().join(', ')}"
            }
            [ [ id: "${type}_fast5", type: type ], fast5s[0] ]
        }
        .branch { _meta, fast5 ->
            archive: fast5.name.endsWith('.tar.gz') || fast5.name.endsWith('.tgz')
            directory: true
        }

    UNTARFAST5(ch_fast5_sources.archive)

    ch_fast5_dirs = ch_fast5_sources.directory
        .mix(UNTARFAST5.out.dir)
        .map { meta, dir -> [ meta.type, dir ] }   // [ type, fast5_dir ]

    PREPARE_SIGNAL_DATA(
        MAPPING_RRNA.out.mapped_fastqs,
        ch_mapped_bams,
        ch_fast5_dirs
    )

    // =========================================================================
    // SIGNAL PROCESSING
    // =========================================================================

    SIGNAL_PROCESSING(
        PREPARE_SIGNAL_DATA.out.single_fast5,
        PREPARE_SIGNAL_DATA.out.f5c_ready,
        ch_ref_map
    )

    // =========================================================================
    // MODIFICATION CALLING
    // =========================================================================

    MODIFICATION_CALLING(
        SIGNAL_PROCESSING.out.tombo_resquiggled,
        SIGNAL_PROCESSING.out.eventalign,
        SIGNAL_PROCESSING.out.eventalign_xpore,
        ch_mapped_bams,
        ch_ref_map
    )
    ch_report_trigger = MODIFICATION_CALLING.out.done

    // =========================================================================
    // OPTIONAL DOWNSTREAM ANALYSIS (default: disabled)
    // =========================================================================

    if (params.run_downstream) {
        def gt_input = params.ground_truth ? file(params.ground_truth, checkIfExists: true).toString() : 'NO_FILE'
        def refs_input = params.references ? file(params.references, checkIfExists: true).toString() : 'NO_FILE'

        ch_modifications_dir = MODIFICATION_CALLING.out.done
            .map { _trigger -> file("${params.outdir}/modifications") }

        DOWNSTREAM_ANALYSIS(
            ch_modifications_dir,
            channel.value(gt_input),
            channel.value(refs_input),
            file("${projectDir}/bin/downstream_analysis", checkIfExists: true)
        )
        ch_report_trigger = DOWNSTREAM_ANALYSIS.out.results
    }

    ch_report_run_dir = ch_report_trigger.map { _trigger -> file(params.outdir).toString() }
    GENERATE_ERROR_REPORT(ch_report_run_dir)

    // =========================================================================
    // COLLECT VERSIONS (via topic channel)
    // =========================================================================
    // Every process publishes [ process, tool, version ] tuples to the 'versions'
    // topic; here we group them by process and write a single YAML file.

    channel.topic('versions')
        .map { process, tool, version ->
            [ process.tokenize(':').last(), "  ${tool}: ${version}" ]
        }
        .unique()
        .groupTuple()
        .map { process, tool_versions ->
            "${process}:\n${tool_versions.sort().join('\n')}"
        }
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'software_versions.yml',
            sort: true,
            newLine: true
        )
}
