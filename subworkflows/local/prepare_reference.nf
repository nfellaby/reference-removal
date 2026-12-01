/*
    Resolve the reference(s) once, and build only the indexes that are needed.

    --reference may be a single FASTA, a comma-separated list, or a glob. Multiple
    FASTAs are concatenated into one combined reference so Deacon and minimap2 see
    exactly the same sequence set.

    A prebuilt --deacon_index is used as-is and DEACON_INDEX is skipped.
    minimap2 indexes the FASTA on the fly with each sample's preset (sr, map-ont,
    map-hifi), since a .mmi is preset-specific. --minimap2_index is only safe when
    every sample in the run uses the preset the .mmi was built with.

    DIAMOND searches PROTEINS, so it does not use --reference. It takes a prebuilt
    --diamond_db (.dmnd), or builds one from --diamond_proteins (protein FASTA).

    Only the indexes for the steps in --tools are resolved or built.
*/

include { FIND_CONCATENATE } from '../../modules/nf-core/find/concatenate/main'
include { DEACON_INDEX     } from '../../modules/nf-core/deacon/index/main'
include { DIAMOND_MAKEDB    } from '../../modules/nf-core/diamond/makedb/main'

workflow PREPARE_REFERENCE {

    take:
    tools   // list: selected tools, lower case

    main:
    def ref_id = params.reference_name ?: 'reference'

    //
    // Combined reference FASTA (value channel), or empty if only prebuilt indexes were supplied
    //
    ch_fasta = channel.empty()
    // bowtie2 (paired-end Illumina in the minimap2 step) also builds from the FASTA
    def needs_fasta = ('deacon' in tools && !params.deacon_index) ||
        ('minimap2' in tools && (!params.minimap2_index || !params.bowtie2_index))
    if (needs_fasta && params.reference) {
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
    ch_deacon_index = channel.empty()
    if ('deacon' in tools) {
        if (params.deacon_index) {
            ch_deacon_index = channel.value([ [ id: ref_id ], file(params.deacon_index, checkIfExists: true) ])
        } else {
            DEACON_INDEX ( ch_fasta )
            ch_deacon_index = DEACON_INDEX.out.index        // value channel (input is a value)
        }
    }

    //
    // minimap2 target (all platforms)
    //
    ch_minimap2_ref = channel.empty()
    if ('minimap2' in tools) {
        ch_minimap2_ref = params.minimap2_index
            ? channel.value([ [ id: ref_id ], file(params.minimap2_index, checkIfExists: true) ])
            : ch_fasta
    }

    //
    // DIAMOND protein database
    //
    ch_diamond_db = channel.empty()
    if ('diamond' in tools) {
        if (params.diamond_db) {
            ch_diamond_db = channel.value([ [ id: ref_id ], file(params.diamond_db, checkIfExists: true) ])
        } else {
            // makedb: proteins, taxonmap, taxonnodes, taxonnames (taxonomy not needed for removal)
            DIAMOND_MAKEDB (
                channel.value([ [ id: "${ref_id}_proteins" ], file(params.diamond_proteins, checkIfExists: true) ]),
                [], [], []
            )
            ch_diamond_db = DIAMOND_MAKEDB.out.db       // value channel (input is a value)
        }
    }

    emit:
    fasta         = ch_fasta          // [ meta, fasta ]
    deacon_index  = ch_deacon_index   // [ meta, idx ]
    minimap2_ref  = ch_minimap2_ref   // [ meta, fasta | mmi ]
    diamond_db    = ch_diamond_db     // [ meta, dmnd ]
}
