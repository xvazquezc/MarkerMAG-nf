// POLISH_16S — runs Barrnap on assembled/clustered 16S sequences and removes
// any sequences that Barrnap does not identify as 16S rRNA. Barrnap runs with
// the bacterial and archaeal models; of overlapping calls, the model's
// covering the most bases are kept
// (MarkerMAG/barrnap_utils.py).

process POLISH_16S {
    tag   "${meta.id}"
    label 'process_low'

    publishDir { "${params.outdir}/${meta.id}/polish_16s" }, mode: 'copy'

    input:
    tuple val(meta), path(seqs_in)

    output:
    tuple val(meta), path("${meta.id}_16S_polished.fasta"), emit: polished
    // Barrnap's 16S calls on the clustered 16S (and its log).
    tuple val(meta), path("${meta.id}_16S_polished.{gff,log}"), optional: true, emit: barrnap

    script:
    """
    MarkerMAG polish_16s \\
        -in  ${seqs_in}                      \\
        -out ${meta.id}_16S_polished.fasta
    """
}
