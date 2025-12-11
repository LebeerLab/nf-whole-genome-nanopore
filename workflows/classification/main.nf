process CLASSIFICATION {
    container "theoaphidian/gtdbtk-entry"
    containerOptions "-v ${params.gtdb_db}:/refdata"
    label "big_mem"

    input:
    path(contigs)
    path(gtdb_db)
    path(mash_db)

    output:
    tuple path("*bac120.summary.tsv"), path("**bac120.ani_summary.tsv"), emit: classif
    path("versions.yml"), emit: versions
    //path("mash_db"), emit: mash_db

    script:
    def fastani = params.skip_fastani ? "--skip_ani_screen" : "--mash_db $mash_db"
    """
    gtdbtk classify_wf \
    --genome_dir . \
    --out_dir . \
    --cpus ${task.cpus} \
    --pplacer_cpus 1 \
    --scratch_dir tmp \
    --extension .fasta \
    $fastani
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gtdbtk: \$(gtdbtk -v | grep -oP '\\d{1,2}.\\d{1,2}.\\d{1,2}';)
    END_VERSIONS    
    """
}


process MERGE_CLASSIFICATION {

    publishDir "${params.outdir}/${params.runName}", mode: 'move'

    input:
    tuple path(bac_summ), path(bac_ani_summ)

    output:
    path("classification_summary.tsv")

    script:
    """
    merge_class.py
    """

}


workflow classification {
    take: 
    contigs
    gtdb_db
    mash_db
    main:
      
        ch_versions = Channel.empty()
        all_contigs = contigs.map{s -> s[1]}.collect()
        CLASSIFICATION(all_contigs, file(gtdb_db), file(mash_db))
        ch_versions = ch_versions.mix(
            CLASSIFICATION.out.versions.first()
        )
        MERGE_CLASSIFICATION(CLASSIFICATION.out.classif)

    emit:
    versions = ch_versions
    classif = MERGE_CLASSIFICATION.out
}
