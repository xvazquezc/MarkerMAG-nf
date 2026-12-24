
## MarkerMAG-nf: a Nextflow implementation of MarkerMAG

This repository extends MarkerMAG with a reproducible Nextflow DSL2 workflow
while retaining the original MarkerMAG command-line implementation.

[![pypi licence](https://img.shields.io/pypi/l/MarkerMAG.svg)](https://opensource.org/licenses/gpl-3.0.html)
[![pypi version](https://img.shields.io/pypi/v/MarkerMAG.svg)](https://pypi.python.org/pypi/MarkerMAG) 
[![Bioconda](https://img.shields.io/conda/vn/bioconda/markermag.svg?color=green)](https://anaconda.org/bioconda/markermag)
[![DOI](https://img.shields.io/static/v1.svg?label=DOI&message=10.1093/bioinformatics/btac398&color=orange)](https://doi.org/10.1093/bioinformatics/btac398)


Publication
---

+ **Weizhi Song**, Shan Zhang, Torsten Thomas*, MarkerMAG: linking metagenome-assembled genomes (MAGs) with 16S rRNA marker genes using paired-end short reads, Bioinformatics, 2022, btac398, [https://doi.org/10.1093/bioinformatics/btac398](https://doi.org/10.1093/bioinformatics/btac398)
+ Contact: Dr. Weizhi Song (songwz03@gmail.com), Prof. Torsten Thomas (t.thomas@unsw.edu.au)
+ Center for Marine Science & Innovation, University of New South Wales, Sydney, Australia


Updates
---

+ 2022-05-08 - MarkerMAG is now available on Bioconda, please refers to "**How to install**" for details.
+ 2022-03-12 - A [demo dataset](https://doi.org/10.5281/zenodo.6466784) (together with command) has now been provided! You can use it to check if MarkerMAG is installed successfully on your system.


MarkerMAG modules
---

1. Main module

    + `link`: linking MAGs with 16S rRNA marker genes
    
1. Supplementary modules

    + `matam_16s`: assemble 16S rRNA genes with Matam ([manual](doc/README_matam_16s.md))
    + `uclust_16s`: cluster 16S rRNA gene sequences with VSEARCH
    + `polish_16s`: trim non-16S sequence ends with Barrnap
    + `barrnap_16s`: identify 16S rRNA genes from genomes/MAGs with Barrnap ([manual](doc/README_barrnap_16s.md))


How to install
---

+ MarkerMAG is implemented in [python3](https://www.python.org), 
  It has been tested on Linux and MacOS, but NOT on Windows.

Download the repository of MarkerMAG-nf and MATAM (from the [xvazquezc's fork](https://github.com/xvazquezc/matam)):

```bash
git clone https://github.com/xvazquezc/MarkerMAG-nf
git clone --recursive https://github.com/xvazquezc/matam
```

Create and activate the `markermag-nf` environment. This is an explicit user
step; Nextflow will not create or modify the environment:

```bash
cd MarkerMAG-nf
conda env create --file nextflow/environment.yml
conda activate markermag-nf
```

Build the MATAM fork with that environment and expose its commands from the
same Conda prefix:

```bash
cd ../matam
python build.py
for executable in "$PWD"/bin/*; do
    ln -sfn "$executable" "$CONDA_PREFIX/bin/$(basename "$executable")"
done
```

Verify the installation before launching the workflow:

```bash
command -v MarkerMAG
command -v matam_assembly.py
```



How to run
---

+ MarkerMAG’s input consists of 
   1. A set of user-provided MAGs
   2. A set of 16S rRNA gene sequences (either user-provided or generated with the `matam_16s` module) 
   3. Input reads need to be **quality-filtered** and in fasta format (no quality score).
   
+ MarkerMAG is designed for paired short-read data such as Illumina R1/R2
  files. Read identifiers are never changed. Each sample's mate naming is
  detected from its first 1,000 read pairs: mates sharing the read ID (CASAVA
  1.8+, SRA), or IDs that differ only by a `/1 /2`, `.1 .2`, `_1 _2` or `:1 :2`
  suffix. Mates are then matched by that naming; which mate a SAM record is
  comes from its first/second-mate flags. R1/R2 files out of step, or mixing
  two namings, stop the run.

+ Although you can use your preferred tool to reconstruct 16S rRNA gene sequences from the metagenomic dataset, 
   MarkerMAG does have a supplementary module (`matam_16s`) to reconstruct 16S rRNA genes. 
   Please refer to the manual [here](doc/README_matam_16s.md) if you want to give it a go.

+ Link 16S rRNA gene sequences with MAGs ([demo dataset](https://doi.org/10.5281/zenodo.6466784)): 

      MarkerMAG link -p Demo -r1 demo_R1.fasta -r2 demo_R2.fasta -marker demo_16S.fasta -mag demo_MAGs -x fa -t 12


Nextflow implementation
---

An experimental [Nextflow DSL2](https://www.nextflow.io/) implementation is
available in the [`nextflow`](nextflow) directory. It coordinates read
preprocessing, 16S assembly or preparation, MAG–16S linking, and optional copy
number estimation as reproducible processes.

The workflow has three per-sample entry points:

1. If `16s_fasta` is supplied, the sequences are clustered with `uclust_16s`,
   polished with Barrnap, and passed to `MarkerMAG link`.
2. If the `16s_reads_r1`/`16s_reads_r2` pair is supplied, MATAM extraction is
   skipped and those reads enter assembly.
3. If all optional 16S fields are empty, MATAM extracts candidate reads from
   `r1` and `r2`.

For the two assembly routes, each value in `--matam_pcts` is assembled as an
independent Nextflow task, making the expensive assemblies suitable for
parallel HPC submission. The assemblies are then combined, clustered,
polished, and linked. Each MATAM task stops after scaffolding
(`--stop_after scaffolding`): MarkerMAG-nf uses only the scaffolds, so MATAM's
abundance calculation is skipped. A depth that assembles no scaffold gives an
empty assembly instead of failing the task.

MATAM paired-read subsampling is deterministic. Use
`--matam_subsample_seed` to choose the random seed (default: `42`); use the
same seed to reproduce a previous set of subsamples. MATAM's own random step
(graph compaction) uses `--matam_seed` (default: `42`), so the same reads give
the same scaffolds in every run.

`--matam_min_overlap_edge` (default: `1`, MATAM's own default) is passed to MATAM
as `-E`: graph edges with at most that many read overlaps are removed before the
components are assembled. `0` turns the edge filter off and reproduces MATAM
1.0-1.6 for the same `--matam_seed`; on the Heavy production pairs, `1` gave a few
chimeric scaffolds fewer.

### Requirements

+ Nextflow 23.10 or newer.
+ The user-created and activated `markermag-nf` Conda environment described
  under “How to install”, containing all workflow dependencies.
+ VSEARCH available on `PATH` from the activated environment.
+ MATAM and an indexed MATAM reference database when using the assembly route.

The workflow never creates, updates, or activates Conda environments. Activate
`markermag-nf` before starting Nextflow and ensure scheduler jobs inherit its
`PATH`.

### Samplesheet

Pass a CSV file with `--input`. Relative paths are resolved from the directory
where Nextflow is launched.

| Column | Description |
|:---|:---|
| `sample` | Unique sample identifier |
| `r1` | Forward reads (FASTQ or FASTA, gzipped or not); optional in `--reconstruct_only` mode when extracted 16S reads or `16s_fasta` are supplied |
| `r2` | Reverse reads; required under the same conditions as `r1` |
| `mag_dir` | Directory containing the sample's MAG files; optional in `--reconstruct_only` mode |
| `mag_ext` | MAG filename extension without the leading dot, such as `fa` |
| `16s_reads_r1` | Optional forward candidate 16S reads; requires `16s_reads_r2` |
| `16s_reads_r2` | Optional reverse candidate 16S reads; requires `16s_reads_r1` |
| `16s_fasta` | Optional prepared 16S FASTA; leave empty to run MATAM |

See [`nextflow/assets/samplesheet.csv`](nextflow/assets/samplesheet.csv) for a
template containing examples of all three checkpoints. If optional reads and
sequences are both populated, `16s_fasta` takes precedence.

### Run with supplied 16S sequences

    cd nextflow
    nextflow run main.nf \
        --input assets/samplesheet.csv \
        --skip_matam \
        --outdir results

All samples must provide `16s_fasta` when `--skip_matam` is used.

On/off options (`--skip_matam`, `--skip_cp_num`, `--reconstruct_only`,
`--matam_map_once`) take `true` or `false`, or no value for `true`
(`--skip_matam false` runs MATAM). Any other value stops the run.

### Reconstruct 16S sequences only

Use `--reconstruct_only` to stop after 16S clustering and Barrnap polishing,
without running MAG–16S linking or copy-number estimation:

    cd nextflow
    nextflow run main.nf \
        --reconstruct_only \
        --input samplesheet.csv \
        --matam_db /path/to/SILVA_144/SILVA_144_SSURef_NR99_tax_silva_NR99 \
        --outdir results

Input requirements depend on the selected checkpoint:

+ With `16s_fasta`, `r1`, `r2`, and `mag_dir` may all be empty.
+ With `16s_reads_r1`/`16s_reads_r2`, `r1`, `r2`,
  and `mag_dir` may all be empty, but `--matam_db` remains required.
+ With no optional 16S input, `r1` and `r2` are required for MATAM extraction;
  `mag_dir` remains optional.

The final sequences are written to
`<outdir>/<sample>/polish_16s/<sample>_16S_polished.fasta`.

### Resume from extracted 16S reads

Put paired candidate reads in `16s_reads_r1` and `16s_reads_r2`. Interleaved
and single-end reads are not supported. Leave `16s_fasta` empty. The original
`r1` and `r2` files are still required for the later MarkerMAG linking stage.

    cd nextflow
    nextflow run main.nf \
        --input assets/samplesheet.csv \
        --matam_db /path/to/SILVA_144/SILVA_144_SSURef_NR99_tax_silva_NR99 \
        --matam_pcts 1,5,10,25,50,75,100 \
        --outdir results

This checkpoint bypasses `MATAM_FILTER`; the supplied reads enter
`MATAM_ASSEMBLE` directly. A MATAM database is still required for assembly.

Paired files are subsampled together by record position before each MATAM task.

### Assemble 16S sequences with MATAM

    cd nextflow
    nextflow run main.nf \
        --input assets/samplesheet.csv \
        --matam_db /path/to/SILVA_144/SILVA_144_SSURef_NR99_tax_silva_NR99 \
        --matam_pcts 1,5,10,25,50,75,100 \
        --matam_threads 8 \
        --matam_mem_mb 20480 \
        --outdir results

Starting from raw reads, `MATAM_FILTER` maps every read of a sample to find
its 16S reads: about 0.65 ms of CPU per read with the SILVA 144 database. It
runs as one job per sample with `--matam_filter_threads` CPUs (default `16`)
and a 48 h walltime; a sample of 750 M read pairs takes about 18 h at 16 CPUs
and 7.5 h at 48 (about 25% more SU). The assemblies use `--matam_threads`.

`--matam_db` may be a directory containing exactly one `*.clustered.fasta`
MATAM index, or the full database prefix when a directory contains multiple
indexes. The resolved prefix is passed to MATAM as an absolute path and must
be visible from every compute node.

Build the database once from SILVA SSU Ref NR99 (release 144), clustered at 99% identity
for MarkerMAG:

```bash
wget https://www.arb-silva.de/fileadmin/silva_databases/release_144/Exports/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz
gunzip SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz
matam_db_preprocessing.py -i SILVA_144_SSURef_NR99_tax_silva_trunc.fasta -d $DBDIR/SILVA_144 \
    --out_db_name SILVA_144_SSURef_NR99_tax_silva_NR99 --clustering_id_threshold 0.99 \
    --cpu 12 --max_memory 30000 -v
```

`--matam_db` is then `$DBDIR/SILVA_144/SILVA_144_SSURef_NR99_tax_silva_NR99`.

The database must already have its SortMeRNA indexes (`<prefix>.clustered.smr/idx`
and `<prefix>.complete.smr/idx`), as built by `matam_db_preprocessing.py` without
`--skip_index`. MarkerMAG-nf checks for them before starting any task, and MATAM
uses only these indexes: it never builds its own in each task (hours for SILVA). To index an existing database once, run
`index_ref_db.py -i <prefix> --max_memory 30000`.

Indexing runs on a single core, whatever `--cpu` is set to. `--cpu` speeds up only the
clustering in `matam_db_preprocessing.py`. So an HPC job that only indexes needs just
1-2 CPUs. That covers `index_ref_db.py`, and `matam_db_preprocessing.py
--clustered_ref` with an existing clustered set. Request more CPUs only when the job
also clusters the database.

On Gadi (`normal` queue), the recipe above for SILVA 144 took 5 h 34 min with 12 CPUs,
peaking at 16.2 GB:

| Step | Time |
|---|---|
| Clustering at 99% (vsearch, 12 CPUs) | 1 h 42 min |
| Complete index (1 core) | 1 h 56 min |
| Clustered index (1 core) | 1 h 53 min |

At 99%, SILVA's NR99 set barely shrinks (875,850 of 902,267 sequences are kept), so the
clustered index costs as much as the complete one. Request at least 20 GB of memory.

Use `--matam_executable /path/to/matam/bin/matam_assembly.py` to select
the fork explicitly.

### Execution profiles

| Profile | Purpose |
|:---|:---|
| `standard` | Local execution using tools already on `PATH` |
| `test` | Small local resources and the supplied synthetic test |
| `hpc` | PBS Pro by default; edit [`conf/hpc.config`](nextflow/conf/hpc.config) for the local scheduler and queue |
| `docker` | Run with the local `markermag:latest` image |
| `singularity` | Run from `docker://markermag:latest` |

Use `-profile hpc` for scheduler execution. Docker and Singularity remain
optional, explicitly built container runtimes. Build the Docker image from the
repository root:

    docker build -f nextflow/Dockerfile -t markermag:latest .

### Large working files

`--tmp_dir` gives every tool one folder for its large working files: MATAM's
overlap graph and per-component assemblies (about half a million files for a
large sample), MarkerMAG link's FASTA copies of the reads (about the size of
the reads) and `samtools sort`'s temporary files. Unset, each tool uses `tmp`
in its task's working directory. On a cluster whose shared filesystem has a
file-count quota, point it to node-local disk and request that disk for the
jobs, e.g. on NCI Gadi:

    params.tmp_dir = '$PBS_JOBFS'
    process {
        withName: '.*MATAM_ASSEMBLE' { clusterOptions = { "-l ncpus=${task.cpus},mem=${task.memory.toMega()}mb,jobfs=200GB,storage=gdata/<project>+scratch/<project>" } }
        withName: '.*LINK_16S'       { clusterOptions = { "-l ncpus=${task.cpus},mem=${task.memory.toMega()}mb,jobfs=400GB,storage=gdata/<project>+scratch/<project>" } }
        withName: '.*GET_CP_NUM'     { clusterOptions = { "-l ncpus=${task.cpus},mem=${task.memory.toMega()}mb,jobfs=100GB,storage=gdata/<project>+scratch/<project>" } }
    }

`$PBS_JOBFS` is quoted so that each job expands it. With PBS Pro, a `-l` in
`clusterOptions` makes Nextflow leave out its own resource line, so the whole
line is given (CPUs, memory, storage, plus jobfs): with only `-l jobfs=...`
the jobs get 1 CPU, 500 MB and no access to `/g/data`. MATAM_FILTER needs no
such folder (SortMeRNA 7 keeps about 20 MB on disk).

### Nextflow outputs

Per-sample outputs are written beneath `--outdir/<sample>/`:

+ `matam_filter/` (MATAM route): the 16S read pair MATAM extracted
  (`<sample>_16S_R1/R2`) and MATAM's log (`<sample>_matam_filter.log`).
+ `matam_assemble/` (MATAM route): each subset's scaffolds
  (`<sample>_subsample_<pct>_scaffolds.fasta`) and MATAM log
  (`<sample>_matam_pct<pct>.log`), and all of them combined before
  clustering (`<sample>_assembled_16S_combined.fasta`).
+ `uclust_16s/`: clustered 16S FASTA, VSEARCH `.uc` table, and membership table.
+ `polish_16s/`: Barrnap-polished 16S FASTA, with Barrnap's `.gff` and log.
  Barrnap runs everywhere (16S polishing, the MAGs' rRNA genes in link and
  copy number) with both the bacterial and the archaeal models: each finds
  the other domain's genes too, but often only part of one or in pieces, so
  of overlapping calls of the same rRNA those of the model covering the most
  bases are kept (on a tie, fewer calls, then bacterial);
  `kingdom=bac`/`kingdom=arc` in the `.gff` says which. The archaeal
  database's 5.8S model (a eukaryotic gene, hitting inside archaeal 23S) is
  ignored.
+ `16S/`: the reconstructed 16S, linked or not: all of them
  (`<sample>_16S.fasta`), those of at least `--min_16s_len` bp, which link
  uses (`<sample>_16S_min<N>bp.fasta`), and a table of their lengths and
  barrnap calls (`<sample>_16S.tsv`). Also with `--reconstruct_only`.
+ `link_16s/<sample>_MarkerMAG_wd/`: MarkerMAG link's outputs: the linkages
  by genome and by contig, the 16S before and after the length filter
  (`*_all.fasta`, `*_min<N>bp.fasta`), the log, the linkage plots
  (`*_linkages_plot_round1/2.html`) and the linking profiles for Tablet
  (`*_linkage_visualization_rd1/2/`); and the candidate linkages link chose
  from: round 1 at genome level after the read checks
  (`<sample>_rd1_wd/<sample>_stats_combined.txt`) and at contig level with
  the read checks (`<sample>_linkages_QC.txt`), the pairwise identities of
  the 16S (`<sample>_pairwise_marker_similarity.txt`), round 2
  (`<sample>_rd2_wd/stats_GapFilling_gnm.txt`,
  `stats_mini_assembly_to_*_qc_report.txt`), and barrnap's rRNA calls on the
  MAGs (`<sample>_rd1_wd/input_MAGs/combined_barrnap.gff`). Not the
  reads-to-16S SAM.
+ `link_16s/` (LINK_CANDIDATES, from those tables):
  + `<sample>_linkage_candidates.tsv`: every 16S-MAG pair with linking reads,
    its round and read pairs, and what became of it: `linked`, `failed_QC`
    (round 1: no contig of the MAG passed the read checks), `below_min_link`,
    `16S_linked_to_other_MAG`, `MAG_linked_to_other_16S` or `not_selected`
    (left out by link's other rules: 16S similarity, ties).
  + `<sample>_16S_status.tsv`: every 16S given to link, its length and status
    (`linked`, `near_miss`: a candidate passed the read checks but was not
    kept, `failed_QC_only`, `no_candidate`, `below_min_len`), its best
    candidate MAG, the number of MAGs it matches and its warnings.
  + `<sample>_linkage_warnings.tsv`: every linkage, with the other MAGs its
    16S matches, the MAG's own 16S (barrnap, from link's run on the MAGs) and
    the linked 16S's identity to it (blastn, longest alignment), and warnings:
    + `multi_MAG(n)`: the 16S matches n >= 2 MAGs (candidates that passed
      link's read checks, any round), whichever was linked. Also given for
      every 16S in `<sample>_16S_status.tsv`.
    + `divergent_from_MAG_16S`: the MAG has a 16S of its own (at least
      `--own_16s_min_len` bp, default 500) on a contig of at least
      `--own_16s_min_ctg_len` bp (default 10000; a full rRNA operon is
      ~5 kb), and the linked 16S is less than 100 - `--max_16s_div` %
      identical to it (or does not align over half of it). A MAG's 16S on a
      shorter contig, which may be misbinned, gives only a note.
    + `contig_end_16S_differs`: the contig end the 16S joins holds part of
      a different 16S (alike, but not overlapping: another copy of the gene,
      or link removed a 16S there that is not the linked one).
    + `join_not_confirmed`: no overlap, reads across the join or pairs to
      size the gap: the 16S is joined with 100 N.
    + `expected_overlap_not_found`: the read pairs with a mate on each side
      put the two ends overlapping by 50 bp or more (from the insert size
      and each mate's distance to its end), but the sequences do not
      overlap there and the reads do not close the join: they disagree
      where they should be the same DNA (a different sequence on the contig
      end, or the wrong end). Joined with 10 N.
    + `internal_link_without_16S`: round 1, nothing to join: link's reads
      reach none of the contigs' ends (`Linked_to_ctg_end` False in link's
      `linkages_QC.txt`; link accepts >= 750 bp of the contig matched
      instead), but barrnap finds no 16S of
      at least `--own_16s_min_len` bp on those contigs, so there is no 16S
      there to compare the linked one with (reads inside a contig normally
      fall on the contig's own copy of the 16S).
    and the linkage's placement and whether it is trusted (below).
  + `<sample>_16S_status.tsv` and `<sample>_linkage_warnings.tsv` also give
    each linkage's `Placement` and `Trusted`.
  + `<sample>_16S_scaffolds.tsv`: every linkage (multi-MAG and divergent
    ones too) and where its 16S went:
    + `scaffolded`: joined to the contig(s) link found it on, at the contig
      end link's reads point to: the 16S and contig joined by their overlap,
      by the reads across the join (consensus of their clipped parts), or by
      N (as many as the read pairs give, or 100 if none). A 16S linked to
      contigs at both of its ends joins them (contig-16S-contig) if there is
      one contig at each end; contigs that share an end each get a copy of
      the 16S. Round 2 puts link's mini-assembly between the contig and the
      16S. A 16S part link removed from a contig end (within 100 bp of it)
      is put back if it overlaps the linked 16S.
    + `already_in_MAG`: the linking reads are inside the contig (no end
      to join), and the MAG's own 16S is the linked one (within
      `--max_16s_div`): the MAG is kept as it is.
    + `conflict_with_MAG_16S`: as above, but the MAG's own 16S differs.
    + `unplaced`: no contig to join it to.
    With the scaffold's name (`<contig>_with_<16S>[_with_<contig>]`),
    length, contigs, layout (pieces and strands), how each join was made,
    the warnings and whether the linkage is trusted: no warnings at all, and
    scaffolded or already in the MAG.
  + `<sample>_MAGs_with_16S/all/`: each MAG with a linked 16S, its contigs
    replaced by their scaffolds (the scaffold's header gives the 16S, round
    and layout; the other records are as they were). A 16S not scaffolded
    (`conflict_with_MAG_16S`, `unplaced`) is added as a record of its own.
    A MAG with several 16S gets the scaffolds by linking reads, the most
    first; a later one on a contig already used is left out (see the
    table's `Note`).
  + `<sample>_MAGs_with_16S/trusted/`: the MAGs with trusted linkages only,
    with those scaffolds only.
  + `<sample>_16S_linked.fasta` and `<sample>_16S_near_miss.fasta` (the 16S
    with candidates but no linkage; the best candidate is in the header).
+ `get_cp_num/`: copy number of the linked 16S (unless `--skip_cp_num`),
  with what it is made of: MAG depth and GC, 16S coverage by the linked and
  by all the 16S, the 16S regions (V-Xtractor), each MAG's GC bias (table and
  plot), and the log.
  Estimated once, after linking (LINK_16S runs with `-skip_cn`), from the
  16S and the reads-to-16S alignment that linking used and with link's
  settings, so the results are those of `MarkerMAG link`. A failure here
  keeps the linking results.
  MAG coverage and GC bias use all reads by default (`--subsample_pct 100`;
  MarkerMAG's own default is 25): the reads-to-MAG alignments are streamed
  through the filters into `samtools sort` and `samtools depth` for the MAGs
  with linked 16S, so no alignment file is written.
  MAG depth and GC bias leave out the 100 bp windows on the MAGs' rRNA genes
  (barrnap), as MarkerMAG means to: MarkerMAG compared the window positions
  as text with the positions to leave out as numbers, so it kept them all.
  These windows collect reads from every operon copy and from related
  genomes; they raised the MAG depth slightly and, in the GC bias, the depth
  in the bins near the 16S's own GC, which can be sparse in a high-GC MAG
  and which the normalised copy number divides by.

The top-level `linkages_summary.tsv` maps each sample to its persistent
genome-level linkage table.

### Quick test

The test generator creates a small deterministic dataset from the bundled SILVA
reference:

    cd nextflow
    python test/generate_test_data.py
    nextflow run main.nf \
        -profile test \
        --input test/samplesheet.csv \
        --outdir test/results

The test follows the supplied-16S route and does not require a MATAM database.
Nextflow runtime state is written to ignored paths and can be removed with
`nextflow clean -f` after a run.


Output files
---

1. Summary of identified linkages at genome level:

    | Marker | MAG | Linkage | Round |
    |:---:|:---:|:---:|:---:|
    | matam_16S_7   | MAG_6 | 181| Rd1 |
    | matam_16S_12  | MAG_9 | 102| Rd1 |
    | matam_16S_6   | MAG_59| 55 | Rd2 |

2. Summary of identified linkages at contig level (with figure):

    |Marker___MAG (linkages)	|Contig	        |Round_1	|Round_2	|
    |:---:|:---:|:---:|:---:|
    |matam_16S_7___MAG_6(181)	            |Contig_1799	|176	    |0          |
    |matam_16S_7___MAG_6(181)	            |Contig_1044	|5	        |0          |
    |matam_16S_12___MAG_9(102)	            |Contig_840	    |102	    |0          |
    |matam_16S_6___MAG_59(39)	            |Contig_171	    |0	        |55         |

   ![linkages](doc/images/linkages_plot_2.png)

3. Copy number of linked 16S rRNA genes.


4. Visualization of individual linkage.
  
   MarkerMAG supports the visualization of identified linkages (needs [Tablet](https://ics.hutton.ac.uk/tablet/)). 
   Output files for visualization can be found in the [Prefix]_linkage_visualization_rd1/2 folders.
   You can visualize how the linking reads are aligned to MAG contig and 16S rRNA gene by double-clicking the corresponding ".tablet" file. 
   Fifty Ns are added between the linked MAG contig and 16S rRNA gene.
 
   ![linkages](doc/images/linking_reads.png)
 
   *If you saw error message from Tablet that says input files format can not be understood, 
   please refer to [here](https://github.com/cropgeeks/tablet/issues/15) for a potential solution.
