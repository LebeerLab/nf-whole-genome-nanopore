params.outdir = "results"
params.amr_db = null

include { AMR_FINDER_UPDATE_DB; AMR_FINDER } from '../../modules/amr' 

workflow amrfinder {
    take: assembly
    
    main:

    ch_versions = Channel.empty()
    if (params.amr_db != null) {
      amr_db = file(params.amr_db)
    } else {
      AMR_FINDER_UPDATE_DB()
      amr_db = AMR_FINDER_UPDATE_DB.out.amr_db
    }
    AMR_FINDER(assembly, amr_db)
    ch_versions = ch_versions.mix(
        AMR_FINDER.out.versions.first()
    )
    
    emit:
        amrfinder = AMR_FINDER.out.amr
        versions = ch_versions
}
