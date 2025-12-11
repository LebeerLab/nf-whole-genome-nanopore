process ANNOTATION {
    container null
    errorStrategy 'ignore'
    //needs container locally: "oschwengers/bakta"
    tag "${pair_id}"

    input:
    tuple val(pair_id), path(assembly)
    path(bakta_db)

    output:
    tuple val(pair_id), path("annotation"), emit: annotation
    path('versions.yml'), emit: versions

    script:
    """
    bakta-docker.sh --db ${bakta_db} --output annotation \
    --prefix "${pair_id}" \
    --strain "${pair_id}" \
    --compliant --threads ${task.cpus} \
    --force \
    ${assembly}
    
    gzip annotation/*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bakta: \$(docker run oschwengers/bakta --version | sed 'bakta //';)
    END_VERSIONS    
    """
}
