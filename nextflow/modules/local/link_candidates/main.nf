// LINK_CANDIDATES — every candidate 16S-MAG linkage of LINK_16S and what
// became of it (linked, failed the read checks, below --min_link, 16S or MAG
// linked to another, not selected), the status of every 16S, the linked and
// near-miss 16S sequences, and warnings for each linkage:
//   multi_MAG(n)            the 16S matches n >= 2 MAGs (candidates that
//                           passed the read checks)
//   divergent_from_MAG_16S  the MAG has a 16S of its own on a contig of at
//                           least --own_16s_min_ctg_len bp, and the linked 16S
//                           is less than 100 - --max_16s_div % identical to it
//                           (a MAG's 16S on a shorter contig, which may be
//                           misbinned, gives only a note)
// See bin/markermag_link_candidates.py.
//
// It reads LINK_16S's tables, so it adds no time to linking, and a finished
// LINK_16S is not rerun to get it.

process LINK_CANDIDATES {
    tag   "${meta.id}"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/link_16s" }, mode: 'copy'

    input:
    tuple val(meta), path(linkages_gnm), path(qc_16s), path(all_16s),
          path(stats_combined), path(linkages_qc), path(gapfilling),
          path(mag_barrnap), path(mag_dir), val(mag_ext)

    output:
    tuple val(meta), path("${meta.id}_linkage_candidates.tsv"), emit: candidates
    tuple val(meta), path("${meta.id}_linkage_warnings.tsv"),   emit: warnings
    tuple val(meta), path("${meta.id}_16S_status.tsv"),         emit: status
    tuple val(meta), path("${meta.id}_16S_linked.fasta"),       emit: linked_16s
    tuple val(meta), path("${meta.id}_16S_near_miss.fasta"),    emit: near_miss_16s

    script:
    """
    markermag_link_candidates.py \\
        --prefix         ${meta.id}             \\
        --min_link       ${params.min_link}     \\
        --linkages       ${linkages_gnm}        \\
        --qc_16s         ${qc_16s}              \\
        --stats_combined ${stats_combined}      \\
        --linkages_qc    ${linkages_qc}         \\
        --max_16s_div    ${params.max_16s_div}  \\
        --own_16s_min_ctg_len ${params.own_16s_min_ctg_len} \\
        --own_16s_min_len     ${params.own_16s_min_len}     \\
        ${all_16s ? "--all_16s ${all_16s}" : ''} \\
        ${gapfilling ? "--gapfilling ${gapfilling}" : ''} \\
        ${mag_barrnap ? "--mag_gff ${mag_barrnap} --mag_dir ${mag_dir} --mag_ext ${mag_ext}" : ''}
    """
}
