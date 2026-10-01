params.base_model = null
params.dorado = null
params.input_ext = "fast5"
params.barcode = "SQK-NBD114-24"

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
    path(dorado)
    path(model)
    tuple val(id), path(pod5_files)

    output:
    tuple val(id), path("$id-duplex.bam"), emit: bam

    script:
    """
    ./dorado basecaller $model . \
        --kit-name $params.barcode \
       --device cuda:0 \
       > $id-duplex.bam
    """
}

process DORADO_BARCODE {

    publishDir "$launchDir/data/fastq", mode: 'copy'
    cpus 20

    input: 
    path(dorado)
    tuple val(id), path(bam)

    output: tuple val(id), path("demux"), emit: barcoded

    script:
    """
    ./dorado demux \
    --output-dir demux \
    --threads $task.cpus \
    --no-classify \
    --emit-fastq \
    $bam
    """
}



workflow BASECALL {

    take: 
    dorado
    model
    reads

    main:
    
    if (params.input_ext == "fast5") {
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

    dorado = Channel.fromPath(params.dorado + "/bin/dorado")
    model = Channel.fromPath(params.dorado + "/models/" + params.base_model)

    DORADO_BASECALL(dorado, model, pod5_per_barcode)
    DORADO_BARCODE(dorado, DORADO_BASECALL.out.bam)
    
    emit:
    fastq = DORADO_BARCODE.out.barcoded

}


