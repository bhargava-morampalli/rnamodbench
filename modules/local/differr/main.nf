process DIFFERR {
    tag "$meta.id"
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"
    container 'community.wave.seqera.io/library/pysam_samtools_click_git_pruned:40e89830d92dce94'

    input:
    tuple val(meta), path(native_bam), path(native_bai), path(ivt_bam), path(ivt_bai), path(reference)

    output:
    tuple val(meta), path("${prefix}.bed"), emit: bed
    tuple val(meta), path("${prefix}.hdf5"), emit: hdf5, optional: true
    path "*.log"                           , emit: log, optional: true
    tuple val("${task.process}"), val('differr'), val('a554d00'), emit: versions_differr, topic: versions
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed \'s/Python //\' || echo unknown'), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_differr"
    // Set FDR threshold to 1.0 to output ALL positions for ROC curve analysis
    def fdr_threshold = task.ext.fdr ?: '1.0'
    """
    # Capture stdout and stderr to log file
    exec > >(tee -a ${prefix}.log) 2>&1

    echo "=== DIFFERR started at \$(date) ==="
    echo "Sample: ${meta.id}"
    echo "Native BAM: $native_bam"
    echo "IVT BAM: $ivt_bam"
    echo "Reference: $reference"
    echo "FDR threshold: $fdr_threshold"
    echo "Arguments: $args"
    echo "==========================================="

    # DiffErr has no licence, so no published image contains it. Unless it is already installed
    # (-profile conda installs it from environment.yml), install the pinned commit into the task directory.
    if ! command -v differr >/dev/null 2>&1; then
        pip install --quiet --no-cache-dir --no-deps --target "\$PWD/.differr" \\
            "git+https://github.com/bartongroup/differr_nanopore_DRS.git@a554d00c894d76cd4e91e2312cf88d611b0af3d2"
        export PYTHONPATH="\$PWD/.differr\${PYTHONPATH:+:\$PYTHONPATH}"
        export PATH="\$PWD/.differr/bin:\$PATH"
    fi
    if ! command -v differr >/dev/null 2>&1; then
        echo "ERROR: 'differr' command not found and could not be installed."
        exit 1
    fi

    # Index reference if not already indexed
    if [ ! -f ${reference}.fai ]; then
        samtools faidx $reference
    fi

    # Run differr comparing native (WT/modified) vs IVT (control/unmodified)
    # -b: native/WT samples (modifications present)
    # -a: IVT samples (modifications absent)
    # Using FDR threshold of 1.0 to output ALL positions for ROC curve analysis
    differr \\
        -b $native_bam \\
        -a $ivt_bam \\
        -r $reference \\
        -o ${prefix}.bed \\
        -f ${fdr_threshold} \\
        $args

    # Also try to get raw output files if differr creates intermediate files
    find . -name "*.bed" -o -name "*.csv" -o -name "*.tsv" | xargs -I {} cp {} . 2>/dev/null || true

    # Create header if no output
    if [ ! -f "${prefix}.bed" ] || [ ! -s "${prefix}.bed" ]; then
        echo -e "chr\\tstart\\tend\\todds_ratio\\tg_stat\\tpval\\tfdr" > ${prefix}.bed
        echo -e "# No positions found - check if BAM files have sufficient coverage" >> ${prefix}.bed
    fi

    echo "=== DIFFERR completed at \$(date) ==="

    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_differr"
    """
    # Create stub BED file with expected columns
    echo -e "chr\\tstart\\tend\\todds_ratio\\tg_stat\\tpval\\tfdr" > ${prefix}.bed

    """
}
