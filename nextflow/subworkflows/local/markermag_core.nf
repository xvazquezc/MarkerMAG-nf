// MARKERMAG_CORE subworkflow
//
// Runs the main linkage analysis (LINK_16S), the summary of its candidate
// linkages (LINK_CANDIDATES) and then, unless --skip_cp_num, the copy-number
// estimation (GET_CP_NUM).
//
// Inputs:
//   ch_samples : [meta, r1, r2, mag_dir, mag_ext, marker_16s]
//
// Emits:
//   linkages_gnm : [meta, linkages_by_genome.txt]
//   cp_num_16s   : [meta, copy_num_by_16S.txt]   (may be empty if skipped)
//   cp_num_mag   : [meta, copy_num_by_MAG.txt]   (may be empty if skipped)

include { LINK_16S        } from '../../modules/local/link_16s/main'
include { LINK_CANDIDATES } from '../../modules/local/link_candidates/main'
include { GET_CP_NUM  } from '../../modules/local/get_cp_num/main'

workflow MARKERMAG_CORE {

    take:
    ch_samples  // [meta, r1, r2, mag_dir, mag_ext, marker_16s]

    main:
    //
    // Core linking — polishing and clustering already done upstream,
    // so -no_polish and -no_cluster are always passed from within LINK_16S.
    //
    LINK_16S ( ch_samples )

    //
    // Every candidate linkage and what became of it, with the linked and
    // near-miss 16S and warnings (16S matching several MAGs, 16S divergent
    // from the MAG's own), and each linked 16S joined to its contig(s) (from
    // link's Tablet folders, gaps sized with the insert size of the
    // reads-to-16S alignment). all_16s, round 2, the MAGs' barrnap calls and
    // the Tablet folders may be missing: given as [].
    //
    ch_candidates = LINK_16S.out.linkages_gnm
        .join( LINK_16S.out.qc_16s, by: 0 )
        .join( LINK_16S.out.candidates_rd1, by: 0 )
        .join( LINK_16S.out.all_16s, by: 0, remainder: true )
        .join( LINK_16S.out.candidates_rd2, by: 0, remainder: true )
        .join( LINK_16S.out.mag_barrnap, by: 0, remainder: true )
        .join( LINK_16S.out.visualization, by: 0, remainder: true )
        .filter { row -> row[1] != null }
        .join( LINK_16S.out.sam_16s, by: 0 )
        .join( ch_samples, by: 0 )
        .map { meta, linkages, qc_16s, stats_combined, linkages_qc, all_16s, gapfilling, mag_barrnap,
               visualization, sam_16s, _r1, _r2, mag_dir, mag_ext, _marker ->
            tuple(meta, linkages, qc_16s, all_16s ?: [], stats_combined, linkages_qc, gapfilling ?: [],
                  mag_barrnap ?: [], mag_dir, mag_ext, visualization ?: [], sam_16s)
        }

    LINK_CANDIDATES ( ch_candidates )

    //
    // Copy number, once (LINK_16S runs with -skip_cn), from the 16S and the
    // reads-to-16S alignment that linking used.
    //
    ch_cp_num_16s = Channel.empty()
    ch_cp_num_mag = Channel.empty()

    if ( !Flags.get(params, 'skip_cp_num') ) {
        ch_get_cp_inputs = ch_samples
            .join( LINK_16S.out.linkages_gnm, by: 0 )
            .join( LINK_16S.out.qc_16s, by: 0 )
            .join( LINK_16S.out.sam_16s, by: 0 )
            .map { meta, r1, r2, mag_dir, mag_ext, _marker, linkages, qc_16s, sam_16s ->
                tuple(meta, r1, r2, mag_dir, mag_ext, qc_16s, linkages, sam_16s)
            }

        GET_CP_NUM ( ch_get_cp_inputs )

        ch_cp_num_16s = GET_CP_NUM.out.cp_num_16s
        ch_cp_num_mag = GET_CP_NUM.out.cp_num_mag
    }

    emit:
    linkages_gnm = LINK_16S.out.linkages_gnm   // [meta, linkages_by_genome.txt]
    cp_num_16s   = ch_cp_num_16s
    cp_num_mag   = ch_cp_num_mag
}
