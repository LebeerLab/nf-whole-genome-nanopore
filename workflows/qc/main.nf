process GUNC {
    container "metashot/gunc:1.0.5-1"

    input:
    path(assembly)
    path(guncdb)

    output:
    path("*.tsv"), emit: gunc
    path("versions.yml"), emit: versions

    script:
    """
    gunc run --input_dir . -r ${guncdb} \
        --file_suffix .fasta \
        --threads ${task.cpus}        

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gunc: \$(gunc -v ;)
    END_VERSIONS    
    """
}

process CHECKM {
    container "theoaphidian/checkm:latest"

    label 'big_mem'


    input:
    path(assembly)

    output:
    path("checkm_results.tsv"), emit: results
    path("versions.yml"), emit: versions

    script:
    """ 
    checkm lineage_wf . lin --reduced_tree -t ${task.cpus} -x .fasta
    checkm qa lin/lineage.ms lin -t ${task.cpus} -o 2 --tab_table -f checkm_results.tsv
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        checkm: \$(checkm | grep -oP '\\d{1,2}.\\d{1,2}.\\d{1,2}';)
    END_VERSIONS    
    """
}

process MERGE_QC {
    container "metashot/gunc:1.0.5-1"

    input:
    path(checkm_f)
    path(gunc_f)

    output:
    path("qc/*.tsv")

    script:
    """
    mkdir qc
    gunc merge_checkm --gunc_file ${gunc_f} --checkm_file ${checkm_f} --out_dir qc
    """
}


workflow assembly_qc {

  take:
  assembly
  gunc_db

  main:

  assemblies = assembly.map{it -> it[1]}.collect()
  CHECKM(assemblies)
  GUNC(assemblies, gunc_db)
  MERGE_QC(CHECKM.out.results, GUNC.out.gunc)

  emit:
  qc = MERGE_QC.out

}
