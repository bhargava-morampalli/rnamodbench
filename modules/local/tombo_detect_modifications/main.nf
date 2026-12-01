process TOMBO_DETECT_MODIFICATIONS {
    tag "$key"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/ont-tombo_numpy_pandas_python:b8ae9a4174af1f1f' :
        'community.wave.seqera.io/library/ont-tombo_numpy_pandas_python:09e7fad9590bd00b' }"

    input:
    tuple val(key), val(types), path(fast5_dirs)

    output:
    tuple val(key), path("*.tombo.stats"), emit: stats
    path "*.log"                         , emit: log, optional: true
    tuple val("${task.process}"), val('tombo'), eval('tombo --version 2>&1 | grep -oE \'[0-9]+(\\.[0-9]+)+\' | head -1 | grep . || echo unknown'), emit: versions_tombo, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${key}"
    def native_idx = types.findIndexOf { it -> it == 'native' }
    def ivt_idx = types.findIndexOf { it -> it == 'ivt' }
    def native_dir = fast5_dirs[native_idx]
    def ivt_dir = fast5_dirs[ivt_idx]
    """
    # Capture stdout and stderr to log file
    exec > >(tee -a ${prefix}_tombo_detect.log) 2>&1

    echo "=== TOMBO_DETECT_MODIFICATIONS started at \$(date) ==="
    echo "Key: ${key}"
    echo "Native dir: ${native_dir}"
    echo "IVT dir: ${ivt_dir}"
    echo "CPUs: $task.cpus"
    echo "==========================================="

    tombo detect_modifications level_sample_compare \\
        --fast5-basedirs ${native_dir} \\
        --alternate-fast5-basedirs ${ivt_dir} \\
        --statistics-file-basename ${prefix} \\
        --store-p-value \\
        --minimum-test-reads 1 \\
        --statistic-type ks \\
        --processes ${task.cpus}

    echo "=== TOMBO_DETECT_MODIFICATIONS completed at \$(date) ==="
    """

    stub:
    def prefix = task.ext.prefix ?: "${key}"
    """
    touch ${prefix}.tombo.stats
    """
}
