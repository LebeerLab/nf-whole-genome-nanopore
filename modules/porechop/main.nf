process CHOP_CHOP {

    tag "$id"

    conda "bioconda::porechop"
    container 'TheOaphidian/porechop:0.2.4-pigz'    
    errorStrategy 'ignore'

    input: 
    tuple val(id), path(fastq)

    output:
    tuple val(id), path("porechop/*.fastq.gz"), emit: reads
    tuple val(id), path("porechop/*.log"), emit: log

    script:
    """
    mkdir porechop
    porechop -i $fastq -t $task.cpus  \
    --discard_middle \
    -o porechop/${id}.fastq.gz > porechop/${id}_chop.log
    """
}
