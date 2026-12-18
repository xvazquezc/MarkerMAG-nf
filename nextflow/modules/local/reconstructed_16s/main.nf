// RECONSTRUCTED_16S — the sample's reconstructed 16S, whether or not they are
// linked to a MAG (also with --reconstruct_only): every 16S after clustering
// and polishing, those of at least --min_16s_len bp (the ones linking uses),
// and a table of their lengths and barrnap's 16S calls.
// See bin/markermag_16s_summary.py.

process RECONSTRUCTED_16S {
    tag   "${meta.id}"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/16S" }, mode: 'copy'

    input:
    tuple val(meta), path(polished), path(barrnap_gff)

    output:
    tuple val(meta), path("${meta.id}_16S.fasta"),                          emit: all_16s
    tuple val(meta), path("${meta.id}_16S_min${params.min_16s_len}bp.fasta"), emit: long_16s
    tuple val(meta), path("${meta.id}_16S.tsv"),                            emit: table

    script:
    """
    markermag_16s_summary.py \\
        --prefix  ${meta.id}              \\
        --fasta   ${polished}             \\
        --min_len ${params.min_16s_len}   \\
        ${barrnap_gff ? "--gff ${barrnap_gff}" : ''}
    """
}
