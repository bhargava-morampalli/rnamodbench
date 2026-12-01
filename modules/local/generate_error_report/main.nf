process GENERATE_ERROR_REPORT {
    tag "${run_dir}"
    label 'process_single'
    cache false

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pandas_python:0c1ef326c8f2d320' :
        'community.wave.seqera.io/library/pandas_python:0219dce7b5f2fadb' }"

    input:
    val run_dir

    output:
    path "process_status.tsv", emit: process_status
    path "log_events.tsv", emit: log_events
    path "tool_availability_per_run.tsv", emit: availability
    path "error_summary.html", emit: html
    path "error_summary.csv" , emit: csv
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | sed \'s/Python //\' || echo unknown'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pandas'), eval('python -c \'import pandas; print(pandas.__version__)\' 2>/dev/null || echo unknown'), emit: versions_pandas, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    echo "=== GENERATE_ERROR_REPORT started at \$(date) ==="
    echo "Run directory: $run_dir"

    generate_error_report.py \\
        --run-dir "$run_dir" \\
        --pipeline-info-dir . \\
        --output error_summary
    """

    stub:
    """
    touch process_status.tsv
    touch log_events.tsv
    touch tool_availability_per_run.tsv
    touch error_summary.html
    touch error_summary.csv
    """
}
