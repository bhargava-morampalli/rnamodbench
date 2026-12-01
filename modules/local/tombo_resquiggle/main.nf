process TOMBO_RESQUIGGLE {
    tag "$meta.id"
    label 'process_high'
    // tombo resquiggle writes into its input fast5 files and creates lock files
    // inside the input folder; copy inputs so upstream outputs stay untouched
    stageInMode 'copy'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/ont-tombo_numpy_pandas_python:b8ae9a4174af1f1f' :
        'community.wave.seqera.io/library/ont-tombo_numpy_pandas_python:09e7fad9590bd00b' }"

    input:
    tuple val(meta), path(fast5), path(reference)

    output:
    tuple val(meta), path(fast5), emit: resquiggled
    tuple val("${task.process}"), val('tombo'), eval('tombo --version 2>&1 | grep -oE \'[0-9]+(\\.[0-9]+)+\' | head -1 | grep . || echo unknown'), emit: versions_tombo, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: '--rna --overwrite --num-most-common-errors 5'
    """
    tombo resquiggle \\
        $args \\
        --processes $task.cpus \\
        $fast5 \\
        $reference
    """

    stub:
    """
    mkdir -p ${fast5}
    """
}
