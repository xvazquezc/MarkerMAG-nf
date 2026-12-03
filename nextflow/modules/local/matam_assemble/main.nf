// MATAM_ASSEMBLE — runs one MATAM assembly for a single subsample percentage.
//
// Each percentage from params.matam_pcts is dispatched as an independent
// Nextflow process (separate HPC job), directly solving the CPU-efficiency
// problem of the original sequential loop in matam_16s.py.
//
// The wrapper always emits one per-depth FASTA. It is empty when the selected
// subset has no reads or MATAM succeeds without producing scaffolds.
//
// `alignments` is MATAM's mapping of the whole read set (MATAM_FILTER): the
// subsample's read mapping is taken from it, not redone. An empty list maps
// the subsample again (params.matam_map_once = false).

process MATAM_ASSEMBLE {
    tag   "${meta.id}:pct${pct}"
    label 'process_matam'

    // Published: the scaffolds and MATAM's log (as <id>_matam_pct<pct>.log).
    publishDir { "${params.outdir}/${meta.id}/matam_assemble" }, mode: 'copy',
               saveAs: { filename ->
                   filename.endsWith('matam.log') ? "${meta.id}_matam_pct${pct}.log" : filename
               }

    input:
    tuple val(meta), val(pct), path(forward), path(reverse), path(alignments)
    val   matam_db              // absolute MATAM DB prefix on shared storage

    output:
    tuple val(meta), path("${meta.id}_subsample_*_scaffolds.fasta"),
          emit: assembly
    tuple val(meta), path("${meta.id}_matam_pct*_wd/matam.log"),
          optional: true, emit: log

    script:
    """
    markermag_matam_assemble_pct.py \\
        --forward   ${forward}                       \\
        --reverse   ${reverse}                       \\
        --pct       ${pct}                           \\
        --seed      ${params.matam_subsample_seed}   \\
        --matam_seed ${params.matam_seed}            \\
        --min_overlap_edge ${params.matam_min_overlap_edge.toString().trim()} \\
        --prefix    ${meta.id}                       \\
        --matam_db  '${matam_db}'                      \\
        --cpu       ${task.cpus}                     \\
        --mem_mb    ${params.matam_mem_mb}            \\
        --matam     '${params.matam_executable}' \
        ${alignments ? "--sam ${alignments}" : ''} \
        ${params.tmp_dir ? "--tmp_dir \"${params.tmp_dir}\"" : ''}
    """
}
