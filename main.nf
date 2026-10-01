include { ASSEMBLY_QC } from './modules/assembly_qc' 
include { CHOP_CHOP } from './modules/porechop'
include { ANNOTATION } from './modules/annotation'
include { ANTISMASH } from './modules/antismash'

//include { amrfinder } from './workflows/amrfinder'
include { AMR_FINDER_UPDATE_DB; AMR_FINDER; search_amr_genes } from './modules/amr'

include { classification } from './workflows/classification'
include { assembly_qc } from './workflows/qc'

params.samplesheet = "data/samplesheet.tsv"
params.mash_db = null
params.gtdb_db = null
params.bakta_db = null

process FLYE {
    tag "$id"
    
    maxForks 1    
    conda "bioconda::flye"
    container 'staphb/flye:2.9.6'

    input:
    tuple val(id), path(fastq)

    output:
    tuple val(id), path("*.fna"), emit: assembly
    tuple val(id), path("*.gfa"), emit: graph
    tuple val(id), path("*_assembly_info.txt"), emit: info
    tuple val(id), path("flye.log"), emit: log
    

    script:
    """
    mkdir -p out_nano
    flye --nano-hq $fastq \
    --out-dir out_nano \
    --threads $task.cpus
    cp .command.log out_nano/${id}.log
    sed -s 's/>/>${id}_/g' out_nano/assembly.fasta > ${id}.fna
    mv out_nano/assembly_graph.gfa ${id}_assembly_graph.gfa
    mv out_nano/assembly_info.txt ${id}_assembly_info.txt
    mv out_nano/flye.log flye.log
    """

}

process MEDAKA {
    tag "$id"
    
    maxForks 1
    
    conda "bioconda::medaka"
    container 'staphb/medaka:2.1.1'

    input:
    tuple val(id), path(fastq), path(assembly)

    output:
    tuple val(id), path("${id}_consensus.fasta")

    script:
    """
    export PYTORCH_CUDA_ALLOC_CONF='expandable_segments:True'
    medaka_consensus \
    -i $fastq \
    -d $assembly \
    -o medaka_out \
    --bacteria \
    -t $task.cpus
    mv medaka_out/consensus.fasta ${id}_consensus.fasta
    """
}

process POLYPOLISH_PREP {
    tag "$id"

    container null
    conda "bioconda::bwa"
    
    input:
    tuple val(id), path(nanopore_reads), path(fw_reads), path(rv_reads),  path(draft)

    output:
    tuple val(id), path(draft), path("alignments_1.sam"), path("alignments_2.sam")

    script:
    """
    bwa index $draft
    bwa mem -t $task.cpus -a $draft $fw_reads > alignments_1.sam
    bwa mem -t $task.cpus -a $draft $rv_reads > alignments_2.sam
    """

}
 

process POLYPOLISH {
    tag "$id"
    
    conda "bioconda::polypolish"
    container 'staphb/polypolish:0.6.1'

    input:
    tuple val(id), path(draft), path(fw_aln), path(rv_aln)

    output:
    tuple val(id), path("${id}_polished.fasta")

    script:
    """
    polypolish filter --in1 $fw_aln --in2 $rv_aln\
    --out1 filtered_1.sam --out2 filtered_2.sam
    
    polypolish polish $draft \
    filtered_1.sam filtered_2.sam > ${id}_polished.fasta
    """

}

workflow polypolish {

  take:
  hybrid_reads

  main:
  POLYPOLISH_PREP(hybrid_reads)
  POLYPOLISH(POLYPOLISH_PREP.out)

  emit:
  polished = POLYPOLISH.out

}


workflow first_pass {
  
  take:
  long_reads

  main:
  CHOP_CHOP(long_reads)
  FLYE(CHOP_CHOP.out.reads)

  reads_and_assembly = long_reads.join(FLYE.out.assembly)

  flye_finished = reads_and_assembly
  flye_finished
    .toList()
    .flatMap()
    .set{ reads_and_assembly_finished }

  MEDAKA(reads_and_assembly_finished)

  emit:
  porechop = CHOP_CHOP.out.log
  flye_assembly = FLYE.out.assembly
  flye_graph = FLYE.out.graph
  flye_info = FLYE.out.info 
  flye_log = FLYE.out.log
  polished = MEDAKA.out
  
}

workflow {
  main:
  ch_samples = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true, sep:"\t")
        .take( params.debug ? 2 : -1 )
        .map{ s -> tuple( s.isolate, s.reads.tokenize( ';' ))}
        .branch{
          v ->
            nanopore: v[1].size() == 1
            hybrid: v[1].size() > 1
        }
  
  nanopore_samples = ch_samples.nanopore.map { s -> tuple(s[0], file(s[1][0])) }
  
  hybrid_samples = ch_samples.hybrid
     .map { s-> tuple(
        s[0], file(s[1][0]),
        file(s[1][1]), file(s[1][2])
     )}
  hybrid_samples_nanopore = hybrid_samples.map{
    s -> tuple(s[0], s[1])
  }

  all_samples = nanopore_samples.mix(hybrid_samples_nanopore)
  first_pass(all_samples)

  hybrid_assemblies = hybrid_samples.join(first_pass.out.polished)

  polypolish(hybrid_assemblies)
  
  single_pass = nanopore_samples.join(first_pass.out.polished)
    .map{ s -> tuple(s[0], s[2])}
  final_assemblies = polypolish.out.polished.mix(single_pass)

  if (!params.skip_amr) {
        search_amr_genes(final_assemblies)
    }
  
  classification(final_assemblies, file(params.mash_db), file(params.gtdb_db))

  assembly_qc(final_assemblies, params.gunc_db)
        .collectFile(
                keepHeader: true, 
                name: "qc_checkm_gunc.tsv", 
                storeDir: "${params.outdir}")  

  ANNOTATION(final_assemblies, params.bakta_db)
  ANTISMASH(ANNOTATION.out.annotation)  

  // save info to tsv for labkey upload
  //ID      fw_reads        rv_reads        run_id  assembly
  header = Channel.of(
   "ID\tfw_reads\trv_reads\trun_id\tassembly"

  )

  nanopore_samples
     .map{ t -> tuple(t[0], t[1], "", "") }
     .mix(hybrid_samples)
     .join(final_assemblies)
     .map{ s -> "${s[0]}\t${s[1]}\t${s[2]}\trun01\t${s[4]}" }
     .collectFile(name : "samplesheet_out.tsv", 
                  storeDir:"${params.outdir}",
                  newLine: true)


  publish:
  porechop = first_pass.out.porechop
  flye = first_pass.out.flye_assembly
  flye_graph = first_pass.out.flye_graph
  flye_info = first_pass.out.flye_info
  flye_log = first_pass.out.flye_log
  assembly = final_assemblies
  classification = classification.out.classif
  annotation = ANNOTATION.out.annotation
  antismash = ANTISMASH.out.results

}

output {

    porechop { mode 'copy' }
    // individual results
    flye {
        path { id,assembly -> "${id}/draft_assembly"}
        mode 'copy'
    }

    flye_graph {
        path { id, graph -> "${id}/draft_assembly" }
        mode 'copy'
    }

    flye_log {
        path { id, log -> "${id}/draft_assembly" }
        mode 'copy'
    }
    flye_info {
        path { id, info -> "${id}/draft_assembly" }
        mode 'copy'
    }
    assembly {
        path { id, assembly -> "${id}/assembly" }
        mode 'copy'
    }
    annotation {
        path { id, assembly -> "${id}" }
        mode 'copy'
    }
    antismash {
        path { id, result -> "${id}" }
        mode 'copy'
    }
    //shared results
    classification {
       mode 'copy'
    }

}
