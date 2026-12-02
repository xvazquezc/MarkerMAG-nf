// LINK_16S — core MarkerMAG linking step.
//
// Maps paired-end reads to both 16S sequences and MAGs, identifies
// read pairs that bridge them, validates linkages via mini-assembly
// (Round 2), and optionally estimates 16S copy number.
//
// -no_polish and -no_cluster are always passed because POLISH_16S and
// UCLUST_16S have already been run as separate upstream processes.
//
// -skip_cn is always passed: copy number is estimated once, by GET_CP_NUM,
// with what link would have given it (the length-filtered 16S, link's
// reads-to-16S alignment and link's settings). A copy-number failure then
// does not cost the linking, which is kept.

process LINK_16S {
    tag   "${meta.id}"
    label 'process_high'

    // The reads-to-16S SAM is only for GET_CP_NUM (~10 GB for a full
    // sample): not published.
    publishDir { "${params.outdir}/${meta.id}/link_16s" }, mode: 'copy',
               saveAs: { filename ->
                   filename.contains('_MarkerMAG_wd') && !filename.endsWith('.sam') ? filename : null
               }

    input:
    tuple val(meta), path(r1), path(r2), path(mag_dir), val(mag_ext), path(marker_16s)

    output:
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/${meta.id}_linkages_by_genome.txt"),
          emit: linkages_gnm
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/${meta.id}_linkages_by_contig.txt"),
          optional: true, emit: linkages_ctg
    // The 16S of at least --min_16s_len bp that linking used.
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/*_unpolished_min${params.min_16s_len}bp.fasta"),
          emit: qc_16s
    // All the 16S before the length filter.
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/*_all.fasta"),
          optional: true, emit: all_16s
    // Reads mapped to those 16S, sorted by read name.
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/${meta.id}_rd1_wd/${meta.id}_input_reads_to_16S_sorted.sam"),
          emit: sam_16s
    tuple val(meta), path("${meta.id}_MarkerMAG_wd/*.log"),
          emit: log

    script:
    // --tmp_dir (e.g. node-local disk): link's large working files, such as
    // its FASTA copies of the reads (about the size of the reads)
    """
    MarkerMAG link                   \\
        -p       ${meta.id}          \\
        -r1      ${r1}               \\
        -r2      ${r2}               \\
        -marker  ${marker_16s}       \\
        -mag     ${mag_dir}          \\
        -x       ${mag_ext}          \\
        -t       ${task.cpus}        \\
        -min_link    ${params.min_link}    \\
        -min_16s_len ${params.min_16s_len} \\
        -max_16s_div ${params.max_16s_div} \\
        -mismatch    ${params.mismatch}    \\
        -aln_len     ${params.aln_len}     \\
        -aln_pct     ${params.aln_pct}     \\
        -no_polish                   \\
        -no_cluster                  \\
        -skip_cn                     \\
        ${params.tmp_dir ? "-tmp_dir \"${params.tmp_dir}\"" : ''}
    """
}
