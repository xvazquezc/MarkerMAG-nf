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
//   contig_end_16S_differs  the contig end joined to the 16S holds a
//                           different 16S
//   join_not_confirmed      a join without overlap, reads across it or read
//                           pairs to size the gap
//   expected_overlap_not_found  the read pairs put the ends overlapping by
//                           >= 50 bp, but the sequences do not overlap
//   internal_link_without_16S  round 1, no join: link's reads reach no contig
//                           end (linkages_QC.txt), and the contig(s)
//                           have no barrnap 16S of at least
//                           --own_16s_min_len bp
//
// Each linked 16S is also joined to the contig(s) its linking reads reach
// (link's Tablet folders, mapped again with bowtie2; gaps sized with the
// insert size from link's reads-to-16S alignment): the scaffolds, how each
// join was made, the MAGs with their 16S (all linkages, and the trusted ones:
// no warning, 16S scaffolded or already in the MAG).
// See bin/markermag_link_candidates.py and bin/markermag_scaffold_16s.py.
//
// It reads LINK_16S's outputs, so a finished LINK_16S is not rerun to get it.

process LINK_CANDIDATES {
    tag   "${meta.id}"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/link_16s" }, mode: 'copy'

    input:
    tuple val(meta), path(linkages_gnm), path(qc_16s), path(all_16s),
          path(stats_combined), path(linkages_qc), path(gapfilling),
          path(mag_barrnap), path(mag_dir), val(mag_ext),
          path(visualization), path(sam_16s)

    output:
    tuple val(meta), path("${meta.id}_linkage_candidates.tsv"), emit: candidates
    tuple val(meta), path("${meta.id}_linkage_warnings.tsv"),   emit: warnings
    tuple val(meta), path("${meta.id}_16S_status.tsv"),         emit: status
    tuple val(meta), path("${meta.id}_16S_linked.fasta"),       emit: linked_16s
    tuple val(meta), path("${meta.id}_16S_near_miss.fasta"),    emit: near_miss_16s
    tuple val(meta), path("${meta.id}_16S_scaffolds.tsv"),      optional: true, emit: scaffolds
    tuple val(meta), path("${meta.id}_MAGs_with_16S", type: 'dir'), optional: true, emit: mags_with_16s

    script:
    def vis1 = "${meta.id}_linkage_visualization_rd1"
    def vis2 = "${meta.id}_linkage_visualization_rd2"
    """
    vis=""
    if [ -d "${vis1}" ]; then vis="\$vis --vis_rd1 ${vis1}"; fi
    if [ -d "${vis2}" ]; then vis="\$vis --vis_rd2 ${vis2}"; fi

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
        --threads        ${task.cpus}           \\
        \$vis \\
        ${sam_16s ? "--sam_16s ${sam_16s}" : ''} \\
        ${all_16s ? "--all_16s ${all_16s}" : ''} \\
        ${gapfilling ? "--gapfilling ${gapfilling}" : ''} \\
        ${mag_barrnap ? "--mag_gff ${mag_barrnap}" : ''} \\
        --mag_dir ${mag_dir} --mag_ext ${mag_ext}
    """
}
