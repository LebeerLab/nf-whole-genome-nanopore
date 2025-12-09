
include { ASSEMBLY_QC } from './modules/assembly_qc' 
include { CHOP_CHOP } from './modules/porechop'
include { amrfinder } from './workflows/amrfinder'
include { classification } from './workflows/classification'

params.samplesheet = "data/samplesheet.tsv"
params.mash_db = null
params.gtdb_db = null

process FLYE {
    tag "$id"
    
    conda "bioconda::flye"
    container 'staphb/flye:2.9.6'

    input:
    tuple val(id), path(fastq)

    output:
    tuple val(id), path("out_nano/assembly.fasta"), emit: assembly
    tuple val(id), path("out_nano/*.gfa"), emit: graph
    tuple val(id), path("out_nano/*.txt"), emit: info
    tuple val(id), path("out_nano/*.log"), emit: log
    

    script:
    """
    mkdir -p out_nano
    flye --nano-raw $fastq \
    --out-dir out_nano \
    --threads $task.cpus
    cp .command.log out_nano/${id}.log
    """

}

process MEDAKA {
    tag "$id"
    
    conda "bioconda::medaka"
    container 'staphb/medaka:2.1.1'

    input:
    tuple val(id), path(fastq), path(assembly)

    output:
    tuple val(id), path("medaka_out/*_consensus.fasta")

    script:
    """
    medaka_consensus -i $fastq -d $assembly -o medaka_out -t $task.cpus
    mv medaka_out/consensus.fasta medaka_out/${id}_consensus.fasta
    """
}

workflow {
  main:
  ch_samples = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true, sep:"\t")
        .take( params.debug ? 2 : -1 )
        .map( s -> tuple( s.isolate, file(s.reads) ))

  CHOP_CHOP(ch_samples)
  FLYE(CHOP_CHOP.out.reads)

  reads_and_assembly = ch_samples.join(FLYE.out.assembly)

  MEDAKA(reads_and_assembly)

  amrfinder(MEDAKA.out)
  //classification(MEDAKA.out)


  publish:
  porechop = CHOP_CHOP.out.log
  flye = FLYE.out.assembly
  medaka = MEDAKA.out
  amrfinder = amrfinder.out.amrfinder

}

output {

    porechop {}
    flye {
      path { id, assembly -> "flye/${id}.fna" }
    }
    medaka {
      path { id, assembly -> "medaka/${id}.fna"}
    }
    amrfinder {}
}
