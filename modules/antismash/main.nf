process ANTISMASH {
    container null
    tag "${pair_id}"

    input:
    tuple val(pair_id), path(annotation) 

    output:
    tuple val(pair_id), path("antismash/*"), emit: results
    path("versions.yml"), emit: versions
    script:
    """
    gunzip -c $annotation/*.gbff.gz > antismash.gbff
    run_antismash antismash.gbff . -c ${task.cpus} \
      --genefinding-tool none

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        antismash: \$(docker run antismash/standalone . --help | grep -oP '\\d{1,2}.\\d{1,2}.\\d{1,2}';)
    END_VERSIONS    
    """

}

