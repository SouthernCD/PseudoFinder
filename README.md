# PseudoFinder

[简体中文](README.zh-CN.md)

PseudoFinder finds candidate pseudogene and coding loci for one or more protein queries in one target genome.

## Run from source

From the repository root, use Python 3.11 or later with `miniprot` and `diamond` on PATH. Loci selected for refinement also require `genewise` and its configuration files.

```python
from pseudofinder import run_simple

results = run_simple("query.faa", "genome.fa", "results", gff="annotation.gff3")
```

```sh
python -m pseudofinder simple --query query.faa --target genome.fa --out results --gff annotation.gff3 --threads 8
```

## Run modes

After installation, use `pf`. All modes take one target genome (`--target`), an output directory (`--out`), and optional target annotation (`--gff`). The original positional command line and the `run_pseudofinder` API remain available.

| Mode | Query input | Current output |
| --- | --- | --- |
| `simple` | `--query` protein FASTA | One CSV, GFF3, and two FASTA files per original query |
| `family` | `--query` protein FASTA with optional OG labels and weights in `--query-metadata` | Evidence for one family and support for exact selected CDS structures |
| `genome` | `--orthogroups Orthogroups.tsv --proteomes proteomes/` | Per-representative evidence, OG labels in the structure support table, and `query_sources.tsv` |

```sh
pf family --query p450.faa --target genome.fa --out results/p450
pf genome --orthogroups Orthogroups.tsv --proteomes proteomes/ --target genome.fa --out results/genome
```

An orthogroup table starts with an `Orthogroup` column followed by one column per species. Each species cell is empty or contains comma-separated protein IDs. For each species column, supply one `<species>.faa` or `<species>.faa.gz` file. A protein ID matches the first token of its FASTA header. PF resolves proteins by species and ID, validates the input before alignment, and deduplicates queries within each OG. `query_sources.tsv` records the original OG, species, and protein ID for every query.

The Python entry points are `run_simple(query_fasta, genome_fasta, output_dir, ...)`, `run_family(query_fasta, genome_fasta, output_dir, ...)`, and `run_genome(orthogroups, proteomes_dir, genome_fasta, output_dir, ...)`. The family and genome entry points currently summarize structure evidence. Family consensus structures and reconciliation across OGs are separate implementation stages. The `--miniprot-mode` option still selects the miniprot scan strategy.

### Simple mode reports

Every original query participates in the scan. One-query and multi-query runs use the same layout. `queries.tsv` maps original identifiers to directories under `queries/`. In each directory, `locus_id` links the four main files:

- `loci.csv` has 14 columns and one row per locus. It reports coordinates, classification, the selected tool, query coverage, disruption counts, and the best known annotation. The best annotation is the same-strand gene or pseudogene sharing the most candidate CDS bases. Other features are available in the detail table.
- `predictions.gff3` links a `protein_match` to its `match_part` blocks and those blocks to their disruption events. Top-level attributes summarize the query, classification, coverage, disruption counts, and best annotation. Pieces of a split event share an `event_id` and count as one event. Coordinates are 1-based and inclusive. When start and end are equal, `interbase=true` marks the position immediately after the indicated reference base. Without the flag, equal coordinates describe a single-base span.
- `pseudo_cds.fna` contains the original target bases spliced in the model's coding orientation.
- `pseudo_aa.faa` contains the selected model's predicted peptide, with stops and frameshifts shown as `X`.

The files under `details/` link to the summary by `locus_id`. `annotation_overlaps.tsv` has one row per overlapping feature, `models.tsv` has one row per model and includes selection, scores, and GeneWise decisions, and `disruptions.tsv` has one row per event segment.

Known coding CDS overlap guides GeneWise refinement and model selection. Simple mode reports loci affected by annotation filtering, including loci that GeneWise resolves to a known coding structure. In the CSV and GFF3, `query_coverage` is a fraction from 0 to 1. The CSV columns `candidate_overlap_pct` and `annotation_overlap_pct` use percentages from 0 to 100, with the candidate CDS and the known feature's CDS or span as denominators, respectively. A query with no hits produces header-only tables and GFF3 and empty FASTA files. Use a new results directory when upgrading to this report format.

### Family and genome query clustering

In family and genome modes, PF collapses exact protein copies and uses MMseqs2 (`mmseqs` on PATH) to cluster similar proteins before the genome scan. Each member must align directly to its representative with at least 80% amino acid identity and 80% coverage of both sequences. If MMseqs2 cannot find any usable seeds in the input proteins, PF uses the exact deduplication results. Use `--query-min-identity` and `--query-min-coverage` to change these fractions, or `--no-query-deduplication` to scan every input. An optional `--query-metadata` TSV keyed by `query_id` accepts `orthogroup` and `weight` columns. PF clusters within each label if groups are supplied. Unlabeled records group together. Each member has weight 1 unless the table supplies a finite, nonnegative weight.

`--query-batch-size` controls the maximum number of representatives per miniprot batch (default 128). Each representative keeps its own miniprot loci, DIAMOND scores, and GeneWise decisions. DIAMOND and GeneWise share the worker limit. GeneWise can use idle workers on multiple loci from one query. Multi-query runs load the target genome in memory and omit miniprot's alignment display lines from the raw GFF3 files.

`query_representatives.faa` contains the proteins sent to the genome scan. `query_members.tsv` records each original member, its representative, group, and weight. `queries.tsv` maps representatives to result directories and reports each representative's member count and summed weight. Top-level `loci.tsv` adds `query_id` to the combined per-query records. For each exact selected CDS structure on the same chromosome and strand, `locus_support.tsv` gives the representative count (`query_count`), the number of original members they represent, and the sum of their weights (`support_weight`). The member counts and weights are assigned from clustering. Only the representatives supply genome alignments.

Raw miniprot output and window manifests are under `raw/miniprot/`. Use the same input and analysis settings to resume a multi-query run. PF reuses the representative assignments, completed miniprot windows, and completed query results. The worker count can change. Pre-clustering runs resume with their original query set. Start a new output directory to apply clustering to those inputs.

Single- and multi-query runs share cached miniprot indexes, even when their query FASTAs or output directories differ. Cache directories end in `w500000-s250000` for the default 500 kb windows and 250 kb step. Each directory contains the window FASTAs, `.mpi` files, and `index.json`. The cache key uses the target FASTA file hash, the miniprot executable hash, scan mode, window size and step, and index options. Use `--index-cache-dir` or set `PSEUDOFINDER_INDEX_CACHE` to share a cache on a filesystem accessible to your jobs. The default is `pseudofinder/miniprot` under `XDG_CACHE_HOME` or `~/.cache`.

The default scans an unmasked genome in 500 kb windows every 250 kb. Each miniprot process uses one thread, and an available worker takes the next window immediately. Results are collected in genome window order to keep model selection reproducible. `threads` limits concurrent windows and GeneWise jobs, and sets the DIAMOND thread count. The windowed scan uses `-p 0.2 -N 200 --outs 0.1`. Set `miniprot_mode="genome"` or `--miniprot-mode genome` to scan the genome in one miniprot invocation. Before locus grouping and annotation filtering, identical miniprot hits are represented by the first hit in scan order. A match requires the same chromosome, strand, CDS coordinates, query and target alignment spans, CIGAR, translated peptide, and disruption events. Raw window alignments and their coordinate manifest are stored in `raw/miniprot_windows/`.

With a GFF3, PF measures gaps between CDS blocks within each coding transcript. If the annotation supplies a `protein_coding` gene biotype, PF limits the estimate to genes with that biotype. Otherwise it uses genes with CDS and no biotype. It deduplicates gaps by chromosome, strand, and coordinates, then passes five times their nearest-rank 99th percentile as miniprot's `-G`. To override this value in bp, use `--max-intron` or the Python argument `max_intron`. With no GFF or eligible introns, the windowed scan uses miniprot's default and the genome scan uses `-I`. The inferred intron count, P99, and effective `-G` are recorded in `evidence.json` and, for multi-query runs, `run.json`. Use a new output directory if the effective setting changes. Existing miniprot indexes can be reused.

The GFF3 filter uses annotated coding CDS. A model is filtered when at least 50% of its CDS overlaps one annotated gene on the same strand, or when its CDS is fully covered by the union of annotated coding CDS on that strand. A complete GFF3 can be supplied directly. Omit it to skip filtering.

DIAMOND scores predicted peptides against the original query. Premature stops and frameshifts become `X`. Below 90% query coverage, GeneWise examines the miniprot locus plus 1 kb on each side. For ordinary refinement, a replacement must pass annotation filtering and overlap at least 50% of the smaller model's CDS. PF ranks eligible models by the harmonic mean of query coverage and CDS fraction (the union of CDS bases divided by the first-to-last CDS span). A tie favors greater query coverage, then the existing model.

If the gaps between CDS blocks make up more than 50% of a surviving miniprot model's span, PF runs GeneWise once on the full locus plus flanks. This trigger takes priority over the other GeneWise triggers and uses the same window with or without a GFF. Change the threshold with `--intron-fraction-threshold`. By default the reconstruction must recover at least half of one input CDS block and have at least half of its CDS inside the candidate span. If a better-supported reconstruction meets the annotation filter, PF records the locus as resolved to known coding CDS. Simple mode reports the reconstructed model and records that decision in `details/models.tsv`. The other report format keeps the models in `evidence.json` and omits the resolved locus from `loci.tsv`.

Miniprot models on the same chromosome and strand join one locus when their shared CDS cover at least 50% of the shorter model's CDS. Linked models can form one locus through intermediate overlaps. A merged locus that survives annotation filtering gets one GeneWise job regardless of query coverage. The GeneWise window spans the surviving models and includes the configured flank on each side (1 kb by default). When the long-intron trigger does not apply, coding-overlap refinement takes priority over merging and clips the flanks at nearby annotated CDS.

A surviving locus also goes to GeneWise when a miniprot model overlaps the CDS of one same-strand coding gene by more than 10% of the model's CDS. This pass uses the unannotated portion of the model as its anchor and clips the flanks at adjacent annotated CDS. It can replace a suspect model with a lower-coverage reconstruction if DIAMOND supports it, it recovers at least half of the unannotated anchor, and it clears the coding-overlap threshold. The default threshold is configurable with `--coding-overlap-threshold`.

Reports from the original positional command and the family and genome modes use a per-query `loci.tsv` for the selected model's CDS fraction, score, GeneWise trigger and anchor, and maximum CDS overlap with a single annotated gene. `predictions.gff3` and `predicted_proteins.faa` contain the selected predictions. `evidence.json` retains run settings, GeneWise inputs, and each model's annotation overlaps, disruption coordinates, query coverage, CDS and intron fractions, and score. The `raw/` directory holds tool outputs. Prediction GFF3 and the locus TSV use one-based inclusive coordinates. The window manifest and JSON use zero-based half-open coordinates.

## Tool conventions

Pass input and output paths, scientific parameters, and compute settings explicitly. Package imports have no analysis side effects. Document the formats, identifiers, coordinate conventions, units, and outputs of each analysis interface when it is introduced. Use English NumPy-style docstrings for shared Python interfaces.
