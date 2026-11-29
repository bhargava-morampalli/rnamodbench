process UNTARFAST5 {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ont-fast5-api:4.1.0--pyhdfd78af_0':
        'quay.io/biocontainers/ont-fast5-api:4.1.0--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(archive)

    output:
    tuple val(meta), path("${meta.id}"), emit: dir
    tuple val("${task.process}"), val('tar'), eval('tar --version | head -n 1 | sed "s/^.*//"'), emit: versions_tar, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${meta.id}
    tar -xzf ${archive} -C ${meta.id} $args
    """

    stub:
    """
    mkdir -p ${meta.id}
    """
}
