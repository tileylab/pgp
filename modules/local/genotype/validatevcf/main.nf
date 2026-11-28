process GENOTYPE_VALIDATEVCF {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'docker.io/python:3.12'

    input:
    tuple val(meta), path(vcf)
    path ploidy_map

    output:
    path "validated.ok", emit: ok
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    validate_polyploid_vcf.py --vcf ${vcf} --ploidy-map ${ploidy_map}
    touch validated.ok
    """

    stub:
    """
    touch validated.ok
    """
}
