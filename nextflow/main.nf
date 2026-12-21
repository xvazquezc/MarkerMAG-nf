#!/usr/bin/env nextflow
// DSL2 is the default in Nextflow >=22.03; the explicit enable line is not needed.

// ── Subworkflows ───────────────────────────────────────────────────────────────
include { ASSEMBLE_16S   } from './subworkflows/local/assemble_16s'
include { MARKERMAG_CORE } from './subworkflows/local/markermag_core'

// ── Standalone modules (used in direct paths) ──────────────────────────────────
include { UCLUST_16S   } from './modules/local/uclust_16s/main'
include { POLISH_16S   } from './modules/local/polish_16s/main'
include { RECONSTRUCTED_16S } from './modules/local/reconstructed_16s/main'

// ──────────────────────────────────────────────────────────────────────────────
// Help
// ──────────────────────────────────────────────────────────────────────────────
def help_message() {
    log.info """
    ╔══════════════════════════════════════════════════════════════════════════╗
    ║                           M a r k e r M A G                            ║
    ║        Link MAGs to 16S rRNA marker genes via paired-end reads          ║
    ╚══════════════════════════════════════════════════════════════════════════╝

    Usage:
        nextflow run main.nf [options]

    ── Input / output ────────────────────────────────────────────────────────────
      --input          CSV samplesheet  [required]
                       Columns: sample, r1, r2, mag_dir, mag_ext,
                                16s_reads_r1, 16s_reads_r2,
                                16s_fasta
                       16s_fasta: use completed 16S sequences.
                       16s_reads_r1/r2: paired extracted candidate reads.
                       Leave all extracted-read fields empty to run extraction.
      --outdir         Output directory  [default: ${params.outdir}]
      --reconstruct_only
                       Stop after 16S clustering and polishing; skip MAG linking.
                       MAGs are optional, and r1/r2 are only required when
                       neither extracted 16S reads nor 16s_fasta is supplied.

    ── MATAM 16S assembly ────────────────────────────────────────────────────────
      --matam_db       Indexed MATAM DB directory or full prefix       [required
                       for extracted-read and raw-read assembly routes]
                       Build: matam_db_preprocessing.py -i SILVA.fasta -d \$DBDIR
                              --clustering_id_threshold 0.99 (see README)
      --matam_pcts     Subsample percentages, comma-separated           [default: ${params.matam_pcts}]
                       Each value spawns an independent HPC job.
      --matam_map_once Map each sample's 16S reads once and reuse the   [default: ${params.matam_map_once}]
                       alignments at every percentage (false: map every
                       subsample again, as before)
      --matam_subsample_seed
                       Random seed for deterministic paired subsampling  [default: ${params.matam_subsample_seed}]
      --matam_seed     Random seed of MATAM's graph compaction          [default: ${params.matam_seed}]
                       (reproducible scaffolds from the same reads)
      --matam_min_overlap_edge
                       MATAM -E: remove graph edges with at most this    [default: ${params.matam_min_overlap_edge}]
                       many read overlaps (0: no edge filter, as in
                       MATAM 1.0-1.6)
      --matam_threads  CPUs per MATAM assembly job                      [default: ${params.matam_threads}]
      --matam_filter_threads
                       CPUs of the raw-read 16S filtering job            [default: ${params.matam_filter_threads}]
                       (MATAM_FILTER; ~18 h at 16 for 750 M read pairs)
                       (tool default: 1; MATAM scales well to ~8–16)
      --matam_mem_mb   MATAM --max_memory (MB); jobs request this       [default: ${params.matam_mem_mb}]
                       + 4 GB per attempt (MATAM_FILTER: 96/120/168 GB)
                       (tool default: 10000)
      --skip_matam     Disable MATAM; all samples must provide 16s_fasta [default: ${params.skip_matam}]
      --matam_executable
                       MATAM fork executable                            [default:
                       ${params.matam_executable}]

    ── 16S QC ────────────────────────────────────────────────────────────────────
      --cluster_iden   UCLUST identity threshold for 16S clustering     [default: ${params.cluster_iden}]
                       (uclust_16s.py default: 1.0; matam_16s.py default: 0.999)
      --min_16s_len    Minimum 16S length (bp) accepted for linking     [default: ${params.min_16s_len}]
                       (tool default: 1200)

    ── Linking (MarkerMAG link) ──────────────────────────────────────────────────
      --min_link       Min paired-end linkages to report a MAG–16S hit  [default: ${params.min_link}]
                       (tool default: 9)
      --max_16s_div    Max genetic divergence (%) between linked 16S     [default: ${params.max_16s_div}]
                       (tool default: 1)
      --mismatch       Max mismatch (%) in read-to-16S alignments        [default: ${params.mismatch}]
                       (tool default: 2)
      --aln_len        Min read alignment length (bp)                    [default: ${params.aln_len}]
                       (tool default: 45)
      --aln_pct        Min read alignment percentage (%)                 [default: ${params.aln_pct}]
                       (tool default: 35)

    ── Linkage warnings, 16S scaffolds (LINK_CANDIDATES) ─────────────────────────
      --own_16s_min_ctg_len  Min contig length (bp) for a MAG's own 16S  [default: ${params.own_16s_min_ctg_len}]
                       to flag a linked 16S divergent from it (beyond --max_16s_div);
                       on shorter contigs (may be misbinned) only a note
      --own_16s_min_len      Min length (bp) of a MAG's own 16S (barrnap) [default: ${params.own_16s_min_len}]

    ── Copy number estimation ────────────────────────────────────────────────────
      --skip_cp_num    Skip copy number estimation (GET_CP_NUM)          [default: ${params.skip_cp_num}]
      --subsample_pct  % of reads used for MAG coverage and GC bias      [default: ${params.subsample_pct}]
                       (tool default: 25)
      --ignore_lowest_pct   % of lowest 16S depths left out              [default: ${params.ignore_lowest_pct}]
      --ignore_highest_pct  % of highest 16S depths left out             [default: ${params.ignore_highest_pct}]
                       (tool defaults: 25 and 25)
      --cp_num_seed    Random seed: reads on several 16S assigned to one  [default: ${params.cp_num_seed}]


    ── Large working files ───────────────────────────────────────────────────────
      --tmp_dir        Folder for every tool's large working files       [default: ${params.tmp_dir ?: 'tmp in each task'}]
                       (e.g. '\$PBS_JOBFS': node-local disk on PBS clusters)

    ── Resource ceilings ─────────────────────────────────────────────────────────
      --max_cpus       Maximum CPUs per process                          [default: ${params.max_cpus}]
      --max_memory     Maximum memory per process                        [default: ${params.max_memory}]
      --max_time       Maximum wall time per process                     [default: ${params.max_time}]

    ── Profiles ──────────────────────────────────────────────────────────────────
      -profile standard      Local execution (default)
      -profile hpc           HPC scheduler (PBS/SLURM — edit conf/hpc.config)
      -profile docker        Docker container
      -profile singularity   Singularity container
    Example:
        nextflow run main.nf \\
            -profile singularity,hpc \\
            --input assets/samplesheet.csv \\
            --matam_db /path/to/SILVA_144/SILVA_144_SSURef_NR99_tax_silva_NR99 \\
            --matam_threads 12 \\
            --outdir results
    """.stripIndent()
}

// ──────────────────────────────────────────────────────────────────────────────
// Parameter validation
// ──────────────────────────────────────────────────────────────────────────────
def validate_params() {
    if ( !params.input ) {
        error "ERROR: --input samplesheet is required.\n" +
              "Example: --input assets/samplesheet.csv"
    }
    // Stop on a value other than true/false before any work starts.
    ['help', 'reconstruct_only', 'matam_map_once', 'skip_matam', 'skip_cp_num'].each { name ->
        try {
            Flags.get(params, name)
        } catch ( IllegalArgumentException e ) {
            error "ERROR: ${e.message}"
        }
    }
    if ( !(params.cp_num_seed.toString().trim() ==~ /\d+/) ) {
        error "ERROR: --cp_num_seed must be a whole number >= 0, not '${params.cp_num_seed}'"
    }
    ['own_16s_min_ctg_len', 'own_16s_min_len'].each { name ->
        if ( !(params[name].toString().trim() ==~ /\d+/) ) {
            error "ERROR: --${name} must be a whole number >= 0, not '${params[name]}'"
        }
    }
    if ( !(params.matam_min_overlap_edge.toString().trim() ==~ /\d+/) ) {
        error "ERROR: --matam_min_overlap_edge must be a whole number >= 0, " +
              "not '${params.matam_min_overlap_edge}'"
    }
}

// Resolve either a MATAM database directory or an explicit database prefix.
def resolve_matam_db_prefix(db_arg) {
    def db_path = file(db_arg).toAbsolutePath()

    if ( db_path.toFile().isDirectory() ) {
        def clustered_fastas = db_path.toFile().listFiles()
            .findAll { it.isFile() && it.name.endsWith(".clustered.fasta") }
            .sort { it.name }

        if ( clustered_fastas.size() == 0 ) {
            error "ERROR: No *.clustered.fasta MATAM database found in: ${db_path}"
        }
        if ( clustered_fastas.size() > 1 ) {
            def candidates = clustered_fastas.collect { it.name }.join(", ")
            error "ERROR: Multiple MATAM databases found in ${db_path}: ${candidates}. " +
                  "Provide the full prefix for the intended database."
        }

        def prefix = clustered_fastas[0].absolutePath
            .replaceFirst(/\.clustered\.fasta$/, "")
        check_matam_db_indexed(prefix)
        return prefix
    }

    def prefix = db_path.toString()
    def clustered_fasta = file("${prefix}.clustered.fasta")
    if ( !clustered_fasta.toFile().isFile() ) {
        error "ERROR: MATAM database file not found: ${clustered_fasta}"
    }
    check_matam_db_indexed(prefix)
    return prefix
}

// MATAM uses only prebuilt SortMeRNA indexes (MarkerMAG-nf never passes
// --no_require_index: one job per sample and depth must not each index the
// database), so check before any task that both SortMeRNA indexes
// exist: a MATAM index record, or the index statistics of an index built
// before records, which MATAM checks and adopts. MATAM validates the index
// against its fasta when each task starts.
def check_matam_db_indexed(prefix) {
    def missing = []
    ['clustered', 'complete'].each { kind ->
        def fasta = new File("${prefix}.${kind}.fasta")
        def idx_dir = new File("${prefix}.${kind}.smr/idx")
        if ( !fasta.isFile() ) {
            error "ERROR: MATAM database file not found: ${fasta}"
        }
        def indexed = idx_dir.isDirectory() && (
            new File(idx_dir, 'matam_index.json').isFile() ||
            idx_dir.listFiles().any { idx_file -> idx_file.name.endsWith('.idx_stats.yaml') })
        if ( !indexed ) {
            missing << idx_dir.toString()
        }
    }
    if ( missing ) {
        error "ERROR: MATAM database ${prefix} has no SortMeRNA index in: " +
              "${missing.join(', ')}.\n" +
              "Index it once before running MarkerMAG-nf, with the MATAM fork:\n" +
              "  index_ref_db.py -i ${prefix} --max_memory ${params.matam_mem_mb}\n" +
              "(or remake it with matam_db_preprocessing.py without --skip_index)."
    }
}

// ──────────────────────────────────────────────────────────────────────────────
// Helper: parse samplesheet row → channel tuple
// ──────────────────────────────────────────────────────────────────────────────
def parse_samplesheet_row(row) {
    def meta = [ id: row.sample ]

    def r1        = row.r1      ? file(row.r1,      checkIfExists: true) : []
    def r2        = row.r2      ? file(row.r2,      checkIfExists: true) : []
    def mag_dir   = row.mag_dir ? file(row.mag_dir, checkIfExists: true) : []
    def mag_ext   = row.mag_ext ?: 'fa'
    def reads_16s_r1 = row['16s_reads_r1']
        ? file(row['16s_reads_r1'], checkIfExists: true)
        : []
    def reads_16s_r2 = row['16s_reads_r2']
        ? file(row['16s_reads_r2'], checkIfExists: true)
        : []
    if ( (reads_16s_r1 == []) != (reads_16s_r2 == []) ) {
        error "ERROR: Sample '${meta.id}' must provide both 16s_reads_r1 and 16s_reads_r2, or neither."
    }
    def reads_16s = reads_16s_r1 != [] ? [reads_16s_r1, reads_16s_r2] : []
    def seqs_16s  = row['16s_fasta'] ? file(row['16s_fasta'], checkIfExists: true) : []

    if ( (r1 == []) != (r2 == []) ) {
        error "ERROR: Sample '${meta.id}' must provide both r1 and r2, or neither."
    }

    if ( !Flags.get(params, 'reconstruct_only') ) {
        if ( r1 == [] || r2 == [] ) {
            error "ERROR: Sample '${meta.id}' must provide r1 and r2 for MAG–16S linking."
        }
        if ( mag_dir == [] ) {
            error "ERROR: Sample '${meta.id}' must provide mag_dir for MAG–16S linking."
        }
    }

    if ( seqs_16s == [] ) {
        if ( Flags.get(params, 'skip_matam') ) {
            error "ERROR: Sample '${meta.id}' must provide 16s_fasta when --skip_matam is set."
        }
        if ( !params.matam_db ) {
            error "ERROR: Sample '${meta.id}' requires MATAM assembly, but --matam_db was not provided."
        }
    }

    if ( seqs_16s == [] && reads_16s == [] && (r1 == [] || r2 == []) ) {
        error "ERROR: Sample '${meta.id}' must provide r1 and r2 when MATAM extraction is required."
    }

    return tuple(meta, r1, r2, mag_dir, mag_ext, reads_16s, seqs_16s)
}

// ──────────────────────────────────────────────────────────────────────────────
// Main workflow
// ──────────────────────────────────────────────────────────────────────────────
workflow {

    if ( Flags.get(params, 'help') ) {
        help_message()
        exit 0
    }

    validate_params()

    // ── Samplesheet → channel ────────────────────────────────────────────────
    ch_raw = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row -> parse_samplesheet_row(row) }

    // ── Branch: completed 16S, extracted 16S reads, or raw reads ─────────────
    ch_raw.branch {
            meta, r1, r2, mag_dir, mag_ext, reads_16s, s16 ->
        has_16s:              s16 != []
        has_extracted_reads:  reads_16s != []
        needs_matam_filter:   true
    }.set { ch_branched }

    // ── Path A: user provided 16S ─────────────────────────────────────────────
    // Cluster and polish the provided sequences before linking.
    UCLUST_16S (
        ch_branched.has_16s.map { meta, r1, r2, mag_dir, mag_ext, reads_16s, s16 ->
            tuple(meta, s16)
        },
        params.cluster_iden
    )
    POLISH_16S ( UCLUST_16S.out.clustered )

    ch_provided_16s_ready = POLISH_16S.out.polished

    // ── Path B: run MATAM 16S assembly ──────────────────────────────────────
    if ( !Flags.get(params, 'skip_matam') && params.matam_db ) {
        // Discover the index prefix when a database directory is supplied,
        // then pass its absolute value without staging or renaming it.
        ch_matam_db = Channel.value(resolve_matam_db_prefix(params.matam_db))
        ASSEMBLE_16S (
            ch_branched.needs_matam_filter.map {
                    meta, r1, r2, mag_dir, mag_ext, reads_16s, s16 ->
                tuple(meta, r1, r2)
            },
            ch_branched.has_extracted_reads.map {
                    meta, r1, r2, mag_dir, mag_ext, reads_16s, s16 ->
                tuple(meta, reads_16s)
            }.filter { meta, reads -> reads.size() == 2 }
             .map { meta, reads -> tuple(meta, reads[0], reads[1]) },
            ch_matam_db
        )

        ch_matam_16s_ready = ASSEMBLE_16S.out.seqs_16s
        ch_matam_barrnap   = ASSEMBLE_16S.out.barrnap
    } else {
        ch_matam_16s_ready = Channel.empty()
        ch_matam_barrnap   = channel.empty()
    }

    // ── Merge both paths into a single 16S channel ──────────────────────────
    ch_16s_ready = ch_provided_16s_ready.mix( ch_matam_16s_ready )

    // ── The reconstructed 16S, linked or not (<outdir>/<sample>/16S) ────────
    RECONSTRUCTED_16S (
        ch_16s_ready
            .join( POLISH_16S.out.barrnap.mix( ch_matam_barrnap ), by: 0, remainder: true )
            .filter { row -> row[1] != null }
            .map { meta, polished, barrnap ->
                def files = barrnap == null ? [] : (barrnap instanceof List ? barrnap : [barrnap])
                tuple(meta, polished, files.find { f -> f.name.endsWith('.gff') } ?: [])
            }
    )

    if ( !Flags.get(params, 'reconstruct_only') ) {
        // ── Reconstruct full sample tuples for MARKERMAG_CORE ───────────────
        ch_samples_for_link = ch_raw
            .map { meta, r1, r2, mag_dir, mag_ext, reads_16s, s16 ->
                tuple(meta, r1, r2, mag_dir, mag_ext)
            }
            .join( ch_16s_ready, by: 0 )
            .map { meta, r1, r2, mag_dir, mag_ext, marker ->
                tuple(meta, r1, r2, mag_dir, mag_ext, marker)
            }

        // ── Core analysis ────────────────────────────────────────────────────
        MARKERMAG_CORE ( ch_samples_for_link )

        // ── Summary reporting ────────────────────────────────────────────────
        MARKERMAG_CORE.out.linkages_gnm
            .map { meta, f ->
                "${meta.id}\t${params.outdir}/${meta.id}/link_16s/${meta.id}_MarkerMAG_wd/${f.name}"
            }
            .collectFile(name: 'linkages_summary.tsv', newLine: true,
                         storeDir: "${params.outdir}")
    }
}
