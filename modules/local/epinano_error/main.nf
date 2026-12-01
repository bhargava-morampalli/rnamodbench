process EPINANO_ERROR {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pysam_samtools_git_numpy_pruned:8ded0925b275ac26' :
        'community.wave.seqera.io/library/pysam_samtools_git_numpy_pruned:7b3d397ed3473f51' }"

    input:
    tuple val(meta), path(native_bam), path(native_bai), path(ivt_bam), path(ivt_bai), path(reference)

    output:
    tuple val(meta), path("${prefix}"), emit: results
    path "*.log"                      , emit: log, optional: true
    tuple val("${task.process}"), val('epinano'), val('eba4700'), emit: versions_epinano, topic: versions
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed \'s/Python //\' || echo unknown'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('R'), eval('R --version 2>&1 | head -1 | sed \'s/R version \\([^ ]*\\).*/\\1/\' || echo unknown'), emit: versions_r, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_epinano_error"
    def zscore_threshold = task.ext.zscore ?: '3'
    def coverage_threshold = task.ext.coverage ?: '30'
    def error_threshold = task.ext.error_threshold ?: '0.1'
    def epinano_home = task.ext.epinano_home ?: ''
    """
    # Capture stdout and stderr to log file
    exec > >(tee -a ${prefix}.log) 2>&1

    echo "=== EPINANO_ERROR started at \$(date) ==="
    echo "Sample: ${meta.id}"
    echo "Native BAM: $native_bam"
    echo "IVT BAM: $ivt_bam"
    echo "Reference: $reference"
    echo "Z-score threshold: $zscore_threshold"
    echo "Coverage threshold: $coverage_threshold"
    echo "Error threshold: $error_threshold"
    echo "CPUs: $task.cpus"
    echo "==========================================="

    mkdir -p ${prefix}

    # Clone EpiNano at pinned commit (not pip-installable — it's standalone scripts)
    EPINANO_HOME="${epinano_home}"
    if [ -z "\$EPINANO_HOME" ]; then
        git init --quiet epinano_repo
        git -C epinano_repo fetch --quiet --depth 1 https://github.com/novoalab/EpiNano.git eba4700953cc6e6e0ad0a4f846e7e071c43fe51c
        git -C epinano_repo checkout --quiet FETCH_HEAD
        EPINANO_HOME="epinano_repo"
    fi

    if [ -n "\$EPINANO_HOME" ]; then
        EPINANO_VARIANTS="\$EPINANO_HOME/Epinano_Variants.py"
        EPINANO_DIFFERR="\$EPINANO_HOME/Epinano_DiffErr.R"
        EPINANO_SUMERR="\$EPINANO_HOME/misc/Epinano_sumErr.py"
    else
        EPINANO_VARIANTS=\$(command -v Epinano_Variants.py || true)
        EPINANO_DIFFERR=\$(command -v Epinano_DiffErr.R || true)
        EPINANO_SUMERR=\$(command -v Epinano_sumErr.py || true)
    fi

    if [ -z "\$EPINANO_VARIANTS" ] || [ -z "\$EPINANO_DIFFERR" ] || [ -z "\$EPINANO_SUMERR" ]; then
        echo "ERROR: EpiNano scripts not found. Install EpiNano in the module environment/container or set task.ext.epinano_home."
        exit 1
    fi

    # Index reference if not already indexed
    if [ ! -f ${reference}.fai ]; then
        samtools faidx $reference
    fi

    # Extract variants for native (WT/modified) sample using EpiNano
    # Using -r (lowercase) for reference as per current EpiNano API
    python "\$EPINANO_VARIANTS" \\
        -r $reference \\
        -b $native_bam \\
        -c $task.cpus \\
        -o native_variants || true

    # Extract variants for IVT (KO/unmodified) sample
    python "\$EPINANO_VARIANTS" \\
        -r $reference \\
        -b $ivt_bam \\
        -c $task.cpus \\
        -o ivt_variants || true

    # Find the per-site CSV files - EpiNano outputs per-strand files (.fwd. and .rev.)
    # Prefer forward strand (where rRNA reads align) to avoid near-zero coverage from reverse
    native_var=\$(find native_variants -name "*.fwd.per.site.csv" 2>/dev/null | head -1)
    if [ -z "\$native_var" ]; then
        native_var=\$(find native_variants -name "*.per.site.csv" -o -name "*.per_site.*.csv" 2>/dev/null | sort | head -1)
    fi

    ivt_var=\$(find ivt_variants -name "*.fwd.per.site.csv" 2>/dev/null | head -1)
    if [ -z "\$ivt_var" ]; then
        ivt_var=\$(find ivt_variants -name "*.per.site.csv" -o -name "*.per_site.*.csv" 2>/dev/null | sort | head -1)
    fi

    # If not found in output dirs, check current directory (older EpiNano versions)
    if [ -z "\$native_var" ]; then
        native_var=\$(find . -maxdepth 1 -name "*\$(basename $native_bam .bam)*.fwd.per.site.csv" 2>/dev/null | head -1)
        [ -z "\$native_var" ] && native_var=\$(find . -maxdepth 1 -name "*\$(basename $native_bam .bam)*.per.site.csv" 2>/dev/null | sort | head -1)
    fi
    if [ -z "\$ivt_var" ]; then
        ivt_var=\$(find . -maxdepth 1 -name "*\$(basename $ivt_bam .bam)*.fwd.per.site.csv" 2>/dev/null | head -1)
        [ -z "\$ivt_var" ] && ivt_var=\$(find . -maxdepth 1 -name "*\$(basename $ivt_bam .bam)*.per.site.csv" 2>/dev/null | sort | head -1)
    fi

    # Copy per-site CSV files to output - these contain RAW per-position data for ROC curves
    # Columns: #Ref, pos, base, strand, cov, q_mean, q_median, q_std, mis, ins, del
    if [ -f "\$native_var" ]; then
        cp "\$native_var" ${prefix}/native_per_site.csv
    fi
    if [ -f "\$ivt_var" ]; then
        cp "\$ivt_var" ${prefix}/ivt_per_site.csv
    fi

    # Fix column header: R treats '#' as comment, rename '#Ref' to 'X.Ref' (R's expected format)
    if [ -f "\$native_var" ]; then
        sed 's/^#Ref/X.Ref/' "\$native_var" > native_fixed.csv
    fi
    if [ -f "\$ivt_var" ]; then
        sed 's/^#Ref/X.Ref/' "\$ivt_var" > ivt_fixed.csv
    fi

    # Run differential error analysis if both per-site files exist
    if [ -f "native_fixed.csv" ] && [ -f "ivt_fixed.csv" ]; then

        # Analysis 1: Mismatch only (-f mis)
        # Uses per_site.csv files directly
        echo "Running mismatch analysis (-f mis)..."
        Rscript "\$EPINANO_DIFFERR" \\
            -k "ivt_fixed.csv" \\
            -w "native_fixed.csv" \\
            -t $zscore_threshold \\
            -o ${prefix}/${meta.id}_mismatch \\
            -c $coverage_threshold \\
            -f mis \\
            -d $error_threshold \\
            $args || true

        # Preprocessing for sum_err analysis: run Epinano_sumErr.py
        # This creates sum_err.csv files required for -f sum_err
        echo "Running Epinano_sumErr.py preprocessing..."
        python "\$EPINANO_SUMERR" \\
            --file "\$native_var" \\
            --out native_sum_err.csv \\
            --kmer 0 || true

        python "\$EPINANO_SUMERR" \\
            --file "\$ivt_var" \\
            --out ivt_sum_err.csv \\
            --kmer 0 || true

        # Fix sum_err headers for R (same #Ref → X.Ref replacement)
        if [ -f "native_sum_err.csv" ]; then
            sed -i 's/^#Ref/X.Ref/' native_sum_err.csv
        fi
        if [ -f "ivt_sum_err.csv" ]; then
            sed -i 's/^#Ref/X.Ref/' ivt_sum_err.csv
        fi

        # Analysis 2: Sum Error (-f sum_err)
        # Epinano_DiffErr.R computes sum_err internally from mis/ins/del, so pass header-fixed per-site CSVs.
        # Keep Epinano_sumErr outputs as published intermediates (not direct R inputs).
        if [ -f "native_sum_err.csv" ] && [ -f "ivt_sum_err.csv" ]; then
            echo "Running sum_err analysis (-f sum_err)..."
            Rscript "\$EPINANO_DIFFERR" \\
                -k "ivt_fixed.csv" \\
                -w "native_fixed.csv" \\
                -t $zscore_threshold \\
                -o ${prefix}/${meta.id}_sumerr \\
                -c $coverage_threshold \\
                -f sum_err \\
                -d $error_threshold \\
                $args || true
        fi
    fi

    # Move any generated files to output directory
    mv *.csv ${prefix}/ 2>/dev/null || true
    mv *.pdf ${prefix}/ 2>/dev/null || true

    # Create header file if no diff_err results generated
    if [ ! -f "${prefix}/${meta.id}"*.csv ] 2>/dev/null; then
        echo -e "# EpiNano DiffErr analysis" > ${prefix}/${meta.id}_diff_err.csv
        echo -e "# No differential error results could be generated" >> ${prefix}/${meta.id}_diff_err.csv
        echo -e "# Check that per_site.csv files were created and have sufficient coverage" >> ${prefix}/${meta.id}_diff_err.csv
    fi

    echo "=== EPINANO_ERROR completed at \$(date) ==="

    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_epinano_error"
    """
    mkdir -p ${prefix}
    touch ${prefix}/native_per_site.csv
    touch ${prefix}/ivt_per_site.csv
    touch ${prefix}/${meta.id}_mismatch_diff_err.csv
    touch ${prefix}/${meta.id}_sumerr_diff_err.csv

    """
}
