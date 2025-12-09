BASE_MODEL = null
DORADO = null
INPUT_EXT = "fast5"
BARCODE = "SQK-NBD114-24"

process FAST5_TO_POD5 {

    tag "$id"
    conda "${projectDir}/conda-env/pod5.yml"
    publishDir "$launchDir/data/pod5", mode: 'copy'
    cpus 2

    input:
    tuple val(id), path(fast5_file)

    output:
    tuple val(id), path("${id}.pod5")

    script:
    """
    pod5 convert fast5 $fast5_file --output "${id}.pod5" -t $task.cpus
    """
}

process DORADO_BASECALL {
    tag "$id"

    publishDir "$launchDir/data/fastq", mode: 'copy'
    cpus 20

    input:
    tuple val(id), path(pod5_files)

    output:
    tuple val(id), path("$id-duplex.fastq"), emit: duplex_fastq

    script:
    """
    $params.dorado/bin/dorado duplex $params.dorado/models/$params.base_model \
        . --emit-fastq -b 64 > $id-duplex.fastq
    """
}

process DORADO_BARCODE {

    publishDir "$launchDir/data/fastq", mode: 'copy'
    cpus 20

    input: tuple val(id), path(fastq)

    output: tuple val(id), path("*.fastq"), emit: barcoded_fastq

    script:
    """
    $params.dorado/bin/dorado demux \
    --output-dir . \
    --kit-name $params.BARCODE \
    --threads $task.cpus \
    --emit-fastq \
    $fastq
    """
}

workflow BASECALL {

    take: reads

    main:
    
    if (params.INPUT_EXT == "fast5") {
        FAST5_TO_POD5(reads)
            .map{ tuple( it[0].toString().tokenize("-")[0], it[1] )}
            .groupTuple()
            .set{ pod5_per_barcode }
    } else if (params.samplesheet) {
      reads.map{ tuple( it[0].toString().tokenize("-")[0], it[1] )}
        .groupTuple()
        .set{ pod5_per_barcode }
      pod5_per_barcode = reads
    } else {
      pod5_per_barcode = reads
    }

    DORADO_BASECALL(pod5_per_barcode)
    
    emit:
    fastq = DORADO_BASECALL.out.duplex_fastq

}
