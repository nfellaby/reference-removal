/*
    Resolve the reference(s) once, and build only the indexes that are needed.

    --reference may be a single FASTA, a comma-separated list, or a glob. Multiple
    FASTAs are concatenated into one combined reference so Deacon and minimap2 see
    exactly the same sequence set.

    A prebuilt --deacon_index is used as-is and DEACON_INDEX is skipped.
    minimap2 indexes the FASTA on the fly with each sample's preset (sr, map-ont,
    map-hifi), since a .mmi is preset-specific. --minimap2_index is only safe when
    every sample in the run uses the preset the .mmi was built with.
*/

include { FIND_CONCATENATE } from '../../../modules/nf-core/find/concatenate/main'
include { DEACON_INDEX     } from '../../../modules/nf-core/deacon/index/main'

workflow PREPARE_REFERENCE {

    main:
    def ref_id = params.reference_name ?: 'reference'

    //
    // Combined reference FASTA (value channel), or empty if only prebuilt indexes were supplied
    //
    ch_fasta = channel.empty()
    if (params.reference) {
        def fastas = params.reference.toString().tokenize(',')
            .collectMany { pattern -> files(pattern.trim(), checkIfExists: true) }
            .sort { f -> f.name }
        if (fastas.size() == 1) {
            ch_fasta = channel.value([ [ id: ref_id ], fastas[0] ])
        } else {
            log.info "Combining ${fastas.size()} reference FASTAs into '${ref_id}'"
            FIND_CONCATENATE ( channel.of([ [ id: ref_id ], fastas ]) )
            ch_fasta = FIND_CONCATENATE.out.file_out.first()
        }
    }

    //
    // Deacon minimizer index
    //
    if (params.deacon_index) {
        ch_deacon_index = channel.value([ [ id: ref_id ], file(params.deacon_index, checkIfExists: true) ])
    } else {
        DEACON_INDEX ( ch_fasta )
        ch_deacon_index = DEACON_INDEX.out.index        // value channel (input is a value)
    }

    //
    // minimap2 target (all platforms)
    //
    ch_minimap2_ref = params.minimap2_index
        ? channel.value([ [ id: ref_id ], file(params.minimap2_index, checkIfExists: true) ])
        : ch_fasta

    emit:
    fasta         = ch_fasta          // [ meta, fasta ]
    deacon_index  = ch_deacon_index   // [ meta, idx ]
    minimap2_ref  = ch_minimap2_ref   // [ meta, fasta | mmi ]
}
