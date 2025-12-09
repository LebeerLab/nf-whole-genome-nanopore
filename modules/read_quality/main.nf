OUTPUT = "results"

process READ_QUAL {

    tag "$id"

    conda "bioconda::nanoplot"
    publishDir "$OUTPUT/qc_reads", mode: 'copy'
    // If fastq is empty after host depletion, ignore error
    errorStrategy 'ignore'

    input: 
    tuple val(id), path(fastq)
    val prefix

    output:
    tuple val(id), path("${prefix}_*")

    script:
    def gzipped = fastq.getName().endsWith(".gz")
    def outdir = gzipped ? "${prefix}_${file(id).baseName}" : "${prefix}_${id}"
    """
    NanoPlot -o $outdir --N50 --fastq $fastq
    """
}
