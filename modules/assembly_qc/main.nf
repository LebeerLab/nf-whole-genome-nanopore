
params.output = "results"
params.guncdb = null

process CHECKM {
    container "theoaphidian/checkm:latest"
    tag "${pair_id}" 
    label 'big_mem'

    input:
    tuple val(pair_id), path(assembly)

    output:
    tuple val(pair_id), path("checkm_results.tsv"), emit: results
    path("versions.yml"), emit: versions

    script:
    """ 
    checkm lineage_wf . lin --reduced_tree -t ${task.cpus} -x .fa
    checkm qa lin/lineage.ms lin -t ${task.cpus} -o 2 --tab_table -f checkm_results.tsv
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        checkm: \$(checkm | grep -oP '\\d{1,2}.\\d{1,2}.\\d{1,2}';)
    END_VERSIONS    
    """
}

process DETECT_CHIMERS_CONTAMINATION {
    container "metashot/gunc:1.0.5-1"

    tag "${pair_id}"

    input:
    tuple val(pair_id), path(assembly)
    path(guncdb)

    output:
    tuple val(pair_id), path("*.tsv"), emit: gunc
    path("versions.yml"), emit: versions

    script:
    """
    gunc run --input_dir . -r ${params.guncdb} \
        --file_suffix .fa \
        --threads ${task.cpus}        

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gunc: \$(gunc -v ;)
    END_VERSIONS    
    """
}

process MERGE_QC {
    container "metashot/gunc:1.0.5-1"

    tag "${id}"

    input:
    tuple val(id), path(checkm_f), path(gunc_f)

    output:
    path("GUNC_checkM.merged.tsv")

    script:
    """
    mkdir qc
    gunc merge_checkm --gunc_file ${gunc_f} --checkm_file ${checkm_f} --out_dir .
    """
}


workflow ASSEMBLY_QC {

    take: 
    assemblies
    db

    main:

    CHECKM(assemblies)
    DETECT_CHIMERS_CONTAMINATION(assemblies, db)
    qc_metrics = CHECKM.out.results.join(DETECT_CHIMERS_CONTAMINATION.out.gunc)
    MERGE_QC(qc_metrics)

    emit:
    summary = MERGE_QC.out
}
