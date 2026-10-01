//// IO
params.samplesheet = "${launchDir}/data/samplesheet.tsv"
params.outdir = "results"
params.runName = "run01"
params.input_dir = "${launchDir}/data/fast5_pass"
params.input_ext = "fast5"

// Settings
params.basecall = true
params.dorado = false
params.base_model = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"

include { BASECALL; DORADO_BARCODE } from './modules/basecall' 

workflow{

  input_files = Channel.fromPath("${params.input_dir}/**/*.${params.input_ext}")

  samples = input_files
      .map{ 
            def name = it.baseName.toString().tokenize("_")[2]
            tuple(name, it)
        }
      .groupTuple()
  
  BASECALL(params.dorado, params.base_model, samples)
  reads = BASECALL.out.fastq
    //.map{ file(it[1]) }
    //.flatten()
    //.map{ file -> tuple(file.baseName, file)}

}
