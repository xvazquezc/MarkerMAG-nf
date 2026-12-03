// GET_CP_NUM — copy number of the linked 16S rRNA genes.
//
// The only copy-number estimate (LINK_16S always runs with -skip_cn). It is
// given what `MarkerMAG link` gives its own copy-number step: the 16S that
// passed link's length filter, link's reads-to-16S alignment, and link's
// settings (`MarkerMAG get_cp_num` alone defaults to -aln_len 50; link: 45).

process GET_CP_NUM {
    tag   "${meta.id}"
    label 'process_high'

    publishDir { "${params.outdir}/${meta.id}/get_cp_num" }, mode: 'copy'

    input:
    tuple val(meta), path(r1), path(r2), path(mag_dir), val(mag_ext),
          path(marker_16s), path(linkages_gnm), path(sam_16s)

    output:
    tuple val(meta), path("${meta.id}_get_16S_cp_num_wd/${meta.id}_copy_num_by_16S.txt"),
          optional: true, emit: cp_num_16s
    tuple val(meta), path("${meta.id}_get_16S_cp_num_wd/${meta.id}_copy_num_by_MAG.txt"),
          optional: true, emit: cp_num_mag
    // What the copy numbers are made of: MAG depth and GC, 16S coverage by
    // the linked and by all the 16S, the 16S regions (V-Xtractor), each
    // MAG's GC bias (table and plot), and the log.
    tuple val(meta), path("${meta.id}_get_16S_cp_num_wd/${meta.id}{.log,_MAG_depth_GC_content.txt,_MAG_16S_cov_*.txt,_16S_cov_GC_content_*.txt,_16S_vxtractor.csv}"),
          optional: true, emit: details
    tuple val(meta), path("${meta.id}_get_16S_cp_num_wd/${meta.id}_GC_bias", type: 'dir'),
          optional: true, emit: gc_bias

    script:
    """
    MarkerMAG get_cp_num             \\
        -p           ${meta.id}      \\
        -r1          ${r1}           \\
        -r2          ${r2}           \\
        -marker      ${marker_16s}   \\
        -mag         ${mag_dir}      \\
        -x           ${mag_ext}      \\
        -linkages    ${linkages_gnm} \\
        -sam_16s_sorted_by_read ${sam_16s} \\
        -t           ${task.cpus}    \\
        -mismatch    ${params.mismatch} \\
        -aln_len     ${params.aln_len}  \\
        -subsample_pct      ${params.subsample_pct}      \\
        -ignore_lowest_pct  ${params.ignore_lowest_pct}  \\
        -ignore_highest_pct ${params.ignore_highest_pct} \\
        -seed               ${params.cp_num_seed} \\
        ${params.tmp_dir ? "-tmp_dir \"${params.tmp_dir}\"" : ''}
    """
}
