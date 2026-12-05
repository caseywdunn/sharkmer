# sharkmer - a kmer analysis tool

[![CI](https://github.com/caseywdunn/sharkmer/actions/workflows/ci.yml/badge.svg)](https://github.com/caseywdunn/sharkmer/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19020708.svg)](https://doi.org/10.5281/zenodo.19020708)
[![Bioconda version](https://img.shields.io/conda/vn/bioconda/sharkmer.svg?label=Bioconda)](https://anaconda.org/bioconda/sharkmer)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/sharkmer.svg?label=downloads)](https://anaconda.org/bioconda/sharkmer)

`sharkmer` is a kmer counter and seeded *de Bruijn* graph assembler. `sharkmer` features include:

- *in silico* PCR (sPCR). You supply a FASTQ file of whole-genome shotgun reads and primer pairs, and receive candidate FASTA assemblies between primer binding sites. This is useful for targeted gene recovery from raw genome-skimming data, but does not itself prove a full observed haplotype.
- Incremental kmer counting. This allows you to run kmers on incrementally larger subsets of your data. Applications include assessing the robustness of genome size estimates to sequencing depth.

## Citing

If you use sharkmer in published work, please cite:

> Dunn CW, Church SH (2026) Sharkmer: repurposing PCR primers for targeted genome assembly using in silico PCR. Bioinformatics, btag163. [doi:10.1093/bioinformatics/btag163](https://doi.org/10.1093/bioinformatics/btag163)

*in silico* PCR was first used in:

> Church et al. (2024) Global genomics of the man-o’-war (Physalia) reveals biodiversity at the ocean surface. [doi:10.1101/2024.07.10.602499](https://doi.org/10.1101/2024.07.10.602499)

For incremental kmer counting:

> N Ahuja, X Cao, DT Schultz, N Picciani, A Lord, S Shao, K Jia, DR Burdick, SH D Haddock, Y Li, CW Dunn (2024) Giants among Cnidaria: Large Nuclear Genomes and Rearranged Mitochondrial Genomes in Siphonophores. Genome Biology and Evolution, 16(3). [doi:10.1093/gbe/evae048](https://doi.org/10.1093/gbe/evae048).

## Installation

### With conda

This is the simplest way to install sharkmer.

If you don't have it already, [install miniconda](https://www.anaconda.com/docs/getting-started/miniconda/install).

To install sharkmer into an existing active conda environment:

    conda install -c bioconda -c conda-forge sharkmer

To create a new environment (here called `sharkmer_env`, but you can name it anything you like) and install sharkmer in it:

    conda create -n sharkmer_env -c bioconda -c conda-forge sharkmer

### From the repository

If you don't have them already, [install the rust build tools](https://www.rust-lang.org/tools/install).

Then clone this repository and build sharkmer:

    git clone https://github.com/caseywdunn/sharkmer.git   # Or download and expand the zip file
    cd sharkmer
    cargo build --release

You can then install the built binary into your Cargo bin directory (usually `~/.cargo/bin/`), and later uninstall it:

    cargo install --path .
    cargo uninstall sharkmer

Alternatively, you can copy the compiled executable from `target/release/sharkmer` to a directory already in your `PATH`, or add `target/release/` to your `PATH`.

## Usage

To get full usage information, run

    sharkmer --help

`sharkmer` reads FASTQ input from files (`.fastq` or `.fastq.gz`) or from stdin. Gzip-compressed files are detected and decompressed automatically.

    sharkmer --max-reads 1000000 -s Agalma-elegans -o output/ --pcr-panel cnidaria agalma_*.fastq.gz

Raw reads, including [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) reads, can be streamed directly from [ENA](https://www.ebi.ac.uk/ena/browser/home) by accession using `--ena`, without requiring any additional tools:

    sharkmer --max-reads 1000000 -s Agalma-elegans -o output/ --pcr-panel cnidaria --ena SRR25099394

Uncompressed FASTQ data can also be piped via stdin. For example, to trim adapters and low quality regions with [fastp](https://github.com/OpenGene/fastp) before counting kmers:

    fastp -i agalma_1.fastq.gz -I agalma_2.fastq.gz --stdout | sharkmer --max-reads 1000000 -s Agalma-elegans -o output/ --pcr-panel cnidaria

## *in silico* PCR (sPCR)

Investigators often want to extract small genome regions from genome skimming data, for example to blast a commonly sequenced gene to verify that the sample is the expected species. This task is surprisingly challenging in practice, though. You can map reads to known sequences and then collapse them into a sequence prediction, but this does not always work well across species and can miss variable regions. You can assemble all the reads and then pull out the region of interest, but this is computationally expensive and often the region of interest is not assembled well.

*in silico* PCR (sPCR) is a new alternative approach. You specify a file with raw reads and one or more primer pairs. `sharkmer` outputs candidate FASTA sequences assembled between their binding sites. These candidates are evidence from kmer observations, not a guarantee that a single read or molecule spans a complete haplotype. There are multiple advantages to this approach:

- sPCR directly leverages the decades of work to optimize PCR primers that work well across species and span informative gene regions. These primers tend to bind conserved regions that flank variable informative regions and have minimal off-target binding.
- Because sPCR is primer based, you can use it to obtain the exact same gene regions (co1, 16s, 18s, 28s, etc...) that have been PCR amplified for decades and still remain the most broadly sampled across species in public databases.
- sPCR often doesn't take much data. For small genomes or high copy regions (such as rRNA or mitochondrial genes), you can analyze small (eg one million read) subsets of your data.
- sPCR is fast and has minimum computational requirements. It can be run on a laptop in a couple minutes on a million reads.
- sPCR requires a single tool (sharkmer), not complex workflows with multiple tools.

sPCR is useful when you want specific genes from skimming datasets you have collected for other purposes. But in some cases it may be more cost effective and easier to skim and apply sPCR than to use traditional PCR. With sPCR you sequence once and then pull out as many gene regions as you want, as opposed to PCR where you amplify and sequence each region separately. Kmer counting is shared across primer pairs, but each selected gene still incurs graph construction, search, and optional threading work and can add RAM use.

### *in silico* PCR example

sPCR of nuclear ribosomal RNA genes (eg animal 28s, 18s, ITS) and mitochondrial genes can require less data than single-copy loci because they are often high-copy targets. Their recovery remains sample-, primer-, and locus-specific; whole-genome average depth is not per-target coverage.

We will use the coral *Stenogorgia casta* as an example. With `--ena`, sharkmer downloads the SRA reads directly from ENA — no extra tools needed:

    sharkmer --max-reads 1000000 -s Stenogorgia_casta -o output/ --pcr-panel cnidaria --ena SRR26955578

Alternatively, if you have local FASTQ files (gzipped or uncompressed):

    sharkmer --max-reads 1000000 -s Stenogorgia_casta -o output/ --pcr-panel cnidaria data/SRR26955578_1.fastq.gz data/SRR26955578_2.fastq.gz

The following is an example of specifying custom primer pairs manually with `--pcr-primers`:

    sharkmer \
      --max-reads 1000000 \
      -s Stenogorgia_casta -o output/ \
      --pcr-primers "forward=GRCTGTTTACCAAAAACATA,reverse=AATTCAACATMGAGG,max-length=700,name=16S,min-length=500" \
      --pcr-primers "forward=WAAYCATAAAGATAT,reverse=GGRTGMCCAAAAAACCARA,max-length=800,name=CO1,min-length=600" \
      --pcr-primers "forward=AACCTGGTTGATCCTGCCAGT,reverse=TGATCCTTCTGCAGGTTCACCTAC,max-length=2000,name=18S,min-length=1600" \
      --pcr-primers "forward=CCYYAGTAACGGCGAGT,reverse=SWACAGATGGTAGCTTCG,max-length=3500,name=28S,min-length=2900" \
      --pcr-primers "forward=TACACACCGCCCGTCGCTACTA,reverse=ACTCGCCGTTACTRRGG,max-length=1000,name=ITS,min-length=600" \
      --pcr-primers "forward=GTAGGTGAACCTGCAGAAGGATCA,reverse=ACTCGCCGTTACTRRGG,max-length=1000,name=ITS-v2,min-length=600" \
      --pcr-primers "forward=CGTGAAACCGYTRRAAGGG,reverse=TTGGTCCGTGTTTCAAGACG,max-length=700,name=28S-v2,min-length=300" \
      --ena SRR26955578

The `--pcr-primers` argument takes a string with the format `key1=value1,key2=value2,...`, where the required keys are `forward`, `reverse`, and `name`. Run `sharkmer --help-pcr` for details on all available keys.

The `--max-reads 1000000` argument indicates that the first million reads (individual reads, not read pairs) should be used. It is a practical starting point for high-copy rRNA and mitochondrial markers, not a recovery guarantee; single-copy nuclear genes commonly require more data.

This analysis will generate one fasta file for each primer pair, named `{sample}_{gene}.fasta` (e.g., `Stenogorgia_casta_18S.fasta`). If no product was found, the fasta file is not generated. The fasta file can contain more than one sequence when multiple products are found. A YAML stats file (`{sample}.stats.yaml`) is also produced with run statistics, per-gene PCR results, and bounded diagnostics for each attempted coverage threshold. Threshold diagnostics record connectivity and search-limit observations, repeat-marker cause counts, and eligible or withheld complete candidate counts without serializing graph identifiers. A reached search quota records why enumeration stopped; it does not prove that another valid path exists beyond the quota.

Sharkmer writes compact stats by default. Both `--stats compact` and
`--stats full` report run and target summaries, product IDs and lengths,
warning causes and hashes, and output manifest information. Compact stats
omit detailed threshold and warning-source records and the duplicate copy
of each warning sequence. Use `--stats full` for detailed diagnostics or
scripts that read those fields from v4.0 stats. `stats_mode` identifies the
selected format. FASTA is identical in both modes for the same analysis.

`read_provenance` in the stats groups selected reads by instrument, run,
flowcell, lane, and index when the original Illumina names provide them. It
reports the format observed in the first read from each input that supplied
selected reads. `example_header` holds up to 200 bytes of the first header.
Inputs that start with stripped or unrecognized names contribute to
`n_reads_unrecognized`. Within a recognized input, names that fail to parse
contribute to `n_reads_unparsed`. The summary keeps up to 64 input formats
and 64 groups. Reads in omitted groups contribute to `other` and set `truncated`.
Use `--no-read-provenance` to skip collection and omit the header example.

Both stats modes record each loaded panel in `pcr_panels`. The list includes
its name, version, source, and the SHA-256 of the exact YAML bytes used by
Sharkmer. The path gives the supplied filename or URL for external panels.
The gene count reflects the active primer entries after deprecated entries
are removed. A run that uses only individual primer specifications has an
empty panel list. See the [panel provenance schema](schemas/stats/pcr-panels.json).

Each target's `primer_kmer_evidence` reports `distinct_kmers`, `total_count`,
`max_count`, and `kmers_at_or_above_min_count` for the `forward` and `reverse`
primers, using the target's `min_count`. It counts each k-mer once per primer
across both strands, including matches below the cutoff and matches at all
allowed mismatch levels. The assembly seed limit does not cap these counts.
The summary is omitted when primer evidence is unavailable. Use it to tell
whether Sharkmer found no matching k-mers, found matches only below the
cutoff, or found supported primer matches without a connecting path.

Threshold `length_diagnostics` report observed paths that reached an end
primer below `min_length` or above `max_length`. Each summary gives the
observed count, the shortest and longest paths, and their minimum edge
k-mer counts. A separate count reports paths that reached `max_length`
without reaching an end primer. When that occurs and no in-range path was
observed, a diagnostic search can look up to 256 bases farther, using up to
8,192 traversal states or the configured DFS limit if lower. Search limits
are reported in `long_path_search`. Out-of-range paths appear only in stats.

Each FASTA header names the `sample` and `target`, gives a `sequence_index`,
and reports the emitted base count as `sequence_length`. The target can be a
spacer or a region spanning genes. The index numbers sequences within the
ordinary or warning class; use the full FASTA identifier to join evidence.
Ordinary records retain the `kmer_count_*` measurements, which summarize counts
along the assembly path rather than independent read depth. The internal
ranking score is recorded as `assembly_rank_score` under the target's
`sequence_annotations` in the stats file. It is not a confidence probability.

By default, each target's FASTA includes a bounded selection of sequences
with assembly warnings alongside sequences without warnings. A record with
a warning has `assembly_status=warning` and `assembly_status_causes` naming
one or more reasons. A record without a warning omits these fields. No
warning means that the checks performed did not flag the sequence; it does
not establish biological correctness.

| Warning cause | Meaning |
| --- | --- |
| `homopolymer_length_unresolved` | The length of a run of one repeated base is unresolved. |
| `repeat_structure_unresolved` | Repeated sequence leaves the assembly structure unresolved. |
| `high_coverage_repeat_suspected` | Unusually high k-mer coverage at a connection suggests a repeat. |

Multiple causes are comma-separated. These warnings describe unresolved or
suspected repeats, not proof that a sequence is wrong. The `sequence_length` field
always describes the emitted sequence; biological repeat length may differ.
No `read_support` field is emitted because this output feature does not
perform a per-sequence read-support assessment. Optional `--read-threading`
does not establish the complete sequence or its repeat count.

Use `--no-emit-uncertain` to request only records without assembly warnings,
or filter a FASTA produced by this version while retaining wrapped sequences:

```sh
awk '/^>/ {keep = !/ assembly_status=warning( |$)/} keep' sample_gene.fasta > sample_gene.no_warnings.fasta
```

Stats count all delivered records in `n_products` and report separate
`n_standard_products` (without warnings) and `n_uncertain_products` (with
warnings) counts. These stats names are retained for compatibility. A target
with only warning-bearing hypotheses has status `uncertain` and a normal
output FASTA. Sharkmer emits up to eight distinct warning sequences per target.
It ranks each sequence by the highest minimum edge k-mer count across its
source paths and breaks ties by sequence. The `uncertain_products` field
reports the limit, any sequences withheld by it, sequence hashes, warning
causes, source paths, thresholds, and search limits.
Its `marker_detail=complete` sources retain diagnostic identities and positions;
`summary_only` sources retain cause counts while reporting omitted detail.
Search and retention limits are reported for each target in stats and terminal
summaries. An empty collection does not establish absence; bounded search
does not enumerate every repeat alternative. See
[sequence annotation meanings](dev_docs/SEQUENCE_ANNOTATIONS.md) and the
[sequence retention assessment](dev_docs/SEQUENCE_RETENTION_RESULTS.md).

For developer investigation, the hidden opt-in `--diagnose-withheld-paths` flag
adds bounded current-run withheld sequences and sequence-relative marker
positions to the YAML stats. It selects full stats when `--stats` is omitted.
It shares the default output's collection budget
when uncertainty is emitted. With `--no-emit-uncertain`, it retains the original
diagnostic limits and format. See
[bounded withheld-path diagnostics](dev_docs/WITHHELD_PATH_DIAGNOSTICS.md).

In stats, `n_reads_read` is the number of FASTQ records read and accepted for
counting.
Reads whose sequence holds a character other than uppercase `A`, `C`, `G`, `T`,
or `N` (for example IUPAC ambiguity codes written by upstream processing, or
lowercase soft-masked bases) are skipped: they are never altered, their kmers
are not counted, and they do not count toward `n_reads_read` or `--max-reads`
(with `--max-reads N`, sharkmer reads until N accepted reads). Stats report
`n_reads_skipped_invalid` and, when any were skipped, `invalid_character_counts`
(occurrences of each character in the skipped reads), and sharkmer prints one
warning per run. If more than `--max-invalid-fraction` of the reads examined are
skipped (default 0.01), sharkmer exits with an error, since widespread
non-nucleotide characters suggest that the input is not nucleotide FASTQ or is
corrupted.
`n_subreads_ingested` is a legacy-named count of FASTQ records submitted to
the kmer counter, not N-split segments; `N` breaks kmer windows within a
record. `n_kmers` counts accepted kmer occurrences, not distinct kmer keys.
`peak_memory_bytes` is the allocator heap peak; process RSS is measured
separately by the benchmark harness when available.

See [Memory and temporary storage](#memory-and-temporary-storage) for how to
fit a run to the resources available on your machine or cluster.

Sharkmer also writes `{sample}.manifest.yaml`.
Only a manifest with `status: complete`, a matching stats `run_id`, and valid
SHA-256 receipts identifies a completed output generation. A completed run can
still report failed genes. A failed rerun can leave the previous completed
generation in place; check the command's exit status and `run_id` to identify
which attempt produced the results. Do not infer success by globbing FASTA files
after an interruption: `in_progress`, `publishing`, and `failed` runs are not
complete.

Rerunning the same sample/output directory preserves its completed FASTA and
stats while analyzing the new input. A successful replacement removes verified
owned files from genes no longer selected and migrates historical outputs,
including old schema-1 uncertainty sidecars. Publication failures restore the
previous generation when possible; after interruption, the next run recovers
before processing new input. Modified, unowned, and symlink collisions are
preserved and refused. If recovery cannot finish, keep its hidden recovery
receipt and staging directory, which contain the previous results, and use a
fresh output directory while resolving the conflict. Use a different output
directory when you want to keep both successful generations.

Concurrent runs with the same output identity are serialized. Histograms and
diagnostic DOT files are outside this transaction and its completion or cleanup
guarantees. Argument-validation failures leave previous results untouched.

Reads downloaded via `--ena` are cached (SHA-256 verified) under a shared cache directory so repeated runs on the same accession do not re-download. Use `--cache-dir` to override the location, `--no-cache` to stream directly without touching the cache, or `--clear-cache` to remove verified cached reads.

Sharkmer uses HTTPS for scheme-less ENA file URLs. It retries transient
download failures up to three times per file and resumes an interrupted
stream when the server confirms the file's strong ETag, byte length, and
requested range. `ena_download` in `stats.yaml` reports the protocol, retry
count, and compressed file bytes passed to the FASTQ decoder. The summary
is present when the run downloaded reads.

Cooperating processes sharing a cache are serialized for the lifetime of a run,
including read-threading replay.
`--clear-cache` waits for that lease and removes only verified data/metadata
pairs. It preserves the cache directory, `.sharkmer-cache.lock`, unrelated
files, subdirectories, symlinks, and entries with ambiguous ownership or
modified checksums. Never remove the lock file while a cache is in use.

A malformed or orphaned entry is refused rather than silently overwritten;
use a fresh `--cache-dir` or `--no-cache` when recovery is needed. Forced
interruption can leave such entries or temporary files, so clearing is not a
general directory-cleanup command. Older Sharkmer versions and other programs
that ignore the advisory lock are not protected by this coordination.

You can see all the available built-in PCR panels with:

    sharkmer --list-panels

To export a built-in panel as YAML (for customization or sideloading with `--pcr-panel-file`):

    sharkmer --export-panel cnidaria > octocorallia.yaml

You can then edit the exported YAML to add genes, remove genes, or optimize primer sequences for your study. To run sharkmer with your custom panel, use `--pcr-panel-file`:

    sharkmer --max-reads 1000000 -s Stenogorgia_casta -o output/ --pcr-panel-file octocorallia.yaml --ena SRR26955578

See [PCR.md](PCR.md) for the full panel file schema (versioning, maintainers, changelog, validation block) and the panel development cycle, including how to validate a panel against declared ENA/SRA samples with `scripts/validate_panel.py`. Contributions of new panels and primer additions are welcome — PCR.md describes the expected PR contents.

### Memory and temporary storage

Normal runs use a 12 GiB memory budget and a 64 GiB temporary disk budget
by default. Set `--memory-budget` and `--temp-disk-budget` to fit your
machine or job. Set `--temp-dir` if you want to keep temporary count and replay
files on a different drive. For example:

```bash
sharkmer -s sample --pcr-panel cnidaria \
  --memory-budget 8G --temp-disk-budget 32G \
  --temp-dir /path/to/scratch reads.fastq.gz
```

Use a positive whole number with `M` (MiB) or `G` (GiB). For example,
`1G` equals `1024M`. The options also accept `MiB` and `GiB`, and suffixes
are case-insensitive.

Sharkmer splits the memory budget among its working buffers and leaves headroom
for libraries and threads. Smaller memory budgets may cause exact counts to
spill to disk sooner. On Linux, Sharkmer also applies a virtual address-space
limit and respects stricter inherited limits. The memory budget does not set a
portable peak RAM ceiling.

The disk budget covers Sharkmer's temporary files, including staged output and
recovery copies. Ensure that the temporary and output drives have enough free
space. Increase the relevant budget if a run hits its limit. Sharkmer preserves
any previously completed output on a failed rerun.

The two budget options apply to normal runs (`--chunks 0`). Explicit incremental
counting (`--chunks > 0`) uses its existing separate workflow.

### Optimizing *in silico* PCR (sPCR)

There are a few different strategies to take if you are not getting a sPCR product, or it is working inconsistently.

The things you should try first are:

- Specify a reasonable value for the `--pcr-primers` parameter `max-length`, which is the maximum expected length of the amplified product, based on what is known about the gene. It does not need to be exact. It does need to be longer than the amplified product, but if it is much too long it may result in amplification of spurious products or runs that take too long without finding anything. Keep in mind that if there are introns, the amplified product can be much longer than the coding sequence.

- Optimize your primer sequences. See [PCR.md](PCR.md) for more information about refining primer sequences and developing primer panels. Make some multiple sequence alignments of the desired sequence region from several closely related species, and refine the primer sequences to be more specific to the target region. You can use [degenerate nucleotide symbols](https://en.wikipedia.org/wiki/Nucleic_acid_notation), such as R for A or G, a variable sites in the site where you would like the sequence to bind. Remember that, just as in real PCR, the forward and reverse primers bind opposite strands with their 3' ends pointing toward each other. The reverse primer sequence should be reverse complemented relative to the reference strand. Adding more degeneracy broadens the taxonomic range a primer can hit, but at a cost: each ambiguous base expands the set of primer variants sharkmer must track, which slows runs down and increases the chance of off-target binding that can cause a run to fail on any particular sample. If your work is focused on a single clade, you will usually get better and faster results by building a panel tailored to that clade that uses only the minimum degeneracy needed to span it. 

- Pick new primers that shorten the region you are trying to amplify, i.e. primers that are closer together in the genome sequence. Shorter amplification fragments tend to require fewer reads to assemble.

- Adjust the `--pcr-primers` parameter `trim`. The default is 15. This is the max number of bases to keep at the 3' end of each primer. Primers used for real PCR tend to be longer than what is required for them to be unique within the genome. This is because they are lengthened to increase melting temperature. If you don't get a product, try reducing `trim` to reduce the specificity of the primer. If you are getting too many spurious products, try increasing this value. Modifying `trim` rather than adjusting the primer sequence makes subsequent adjustments easier (since you don't have to look up the primer sequence again) and also makes the provenance of primer sequences clearer.

- Adjust the number of reads. If you are not getting a product, try increasing the number of reads. You can do this with the `--max-reads` argument. Likewise, if you are getting products and want to speed things up, or you are getting many products for a gene, reduce the number of reads.

### Node budget

The *node budget* (`--node-budget-global`) controls how many nodes one gene's graph may grow at a coverage threshold before sharkmer stops extending that attempt. It is applied independently to each gene/threshold, including parallel PCR work; it is not a whole-run RAM or aggregate node cap. It trades sensitivity against runtime:

- **Too low:** sharkmer gives up before it can bridge the full amplicon, so genes that are present in the data are missed.
- **Too high:** when a gene is absent or primers bind off-target, sharkmer explores a large, fruitless graph before stopping, which wastes time.

The optimal value depends on several factors. Primer specificity is the biggest: longer primers with less degeneracy produce fewer off-target seeds and need less budget. Genome size and complexity also matter — larger, more repetitive genomes generate more graph branches per seed.

By default the budget is set dynamically based on the number of bases ingested, scaling linearly from 100,000 nodes (at ~1 M reads) to 500,000 nodes (at ~5 M reads or more). The auto-selected value is logged at the start of each run. You can override it:

```bash
# Raise the budget for a large, complex genome with degenerate primers
sharkmer --node-budget-global 750000 ...

# Lower it for a quick scan with specific primers on a small genome
sharkmer --node-budget-global 50000 ...
```

Sharkmer sets aside a shared graph allowance within `--memory-budget`. Each
target normally gets up to one quarter of that allowance. Sharkmer reduces the node
budget when its graph estimate exceeds the per-target allowance and records
both values in `assembly_node_budget` in `stats.yaml`. If a target still runs
out of graph memory, that target reports a failure while the other targets
continue. Thresholds that hit the node budget report how many nodes each
primer's expansion discovered.

If you find that runs are slow but not producing products, lowering the budget will make them fail faster. If runs succeed for some genes but miss others that you expect to be present, raising the budget (and possibly increasing `--max-reads`) is worth trying.

### Primer expansion limits

Primer ambiguity and mismatch expansion are checked before reads are ingested.
Each primer permits at most 10,000 ambiguity-only variants, 1,000,000 distinct
variants across mismatch levels, 1,000,000 generated mismatch candidates,
and an estimated 4,000,000 simultaneously live variant records. These are
work and allocation-count limits, not a total process RAM budget. Excessive
requests fail with an actionable error rather than allocate an exponential
set. Reduce ambiguity, mismatches, or the retained primer length when a limit
is exceeded. Effective primer trim must be positive and PCR requires k >= 2;
counting-only runs still support k=1.

### Other parameters

If these do not work, then you can try adjusting other parameters.

- Specify a reasonable `--pcr-primers` parameter `min-length`. This value defaults to 0, but raising it can get rid of small spurious products.

- Adjust `--min-kmer-count`. This globally filters the kmer table before sPCR, removing all kmers with counts below this value. It defaults to 2, and should generally be at least 2 to avoid one-off sequencing errors. Raising it to 3 or 4 reduces noise but requires more sequencing data.

- Adjust the per-primer `min-count` parameter in `--pcr-primers`. This sets the minimum kmer count required to extend the de Bruijn graph during sPCR for a specific primer pair. It must be at least as high as `--min-kmer-count` (since lower-count kmers have already been filtered). Raising it for a particular gene can help when that gene tends to produce spurious products. For example, `--pcr-primers "forward=GRCTGTTTACCAAAAACATA,reverse=AATTCAACATMGAGG,max-length=700,name=16S,min-length=500,min-count=4"`

- Adjust the `--pcr-primers` parameter `mismatches`. This defaults to 2. You can try raising it to 3 or 4 if you aren't getting the desired product. This reduces specificity, but this may increase the number of spurious paths that need to be traversed and bog down the run.

At each gene's descending coverage thresholds, standard search stops at the
first threshold that yields a valid product. There is no separate
`--pcr-stopping-criteria` or exhaustive-components option, so this is not an
exhaustive rare-template recovery procedure.

Keep in mind that a reported product requires an assembled kmer path meeting the effective `min-count` threshold along its length. An unobserved physical interval cannot be reconstructed simply by relaxing search limits. Overlapping kmer windows are correlated observations, not independent base coverage. Kmer count, shared-marker coverage, and whole-genome average depth are not direct per-target or per-haplotype coverage measures; in mixtures they also do not establish organism abundance. Single-copy nuclear targets often need substantially more data because local coverage fluctuates and graph branches can remain unresolved.

### Repeat-length uncertainty

Sharkmer attaches assembly warnings to bounded candidate sequences with
unresolved homopolymer length, unresolved repeat structure, or suspected
high-coverage repeats.
They are included in the normal FASTA by default and remain excluded from
standard admission and validation.
A shortened repeat-containing hypothesis is not a resolved complete amplicon.
Per-gene stats retain the reason standard admission failed, including
`repeat length unresolved`. Omitted self-loops and nodes in cyclic graph
components remain conservative path-local uncertainty markers. A retained
high-coverage edge that collides with an existing graph node marks that exact
edge rather than both endpoint nodes, so a separate acyclic route may share an
endpoint without inheriting the collision. Supplying `--read-threading` does not currently
establish repeat copy count. Read-supported repeat reconstruction is planned
for a later release. See [#127](https://github.com/caseywdunn/sharkmer/issues/127)
for the historical hydrozoan 16S motivation; changing k is not a substitute
for detecting uncertain repeat lengths.

### Optional read threading

`--read-threading` replays the selected reads and maps both orientations to
each target graph, including reads from the interior of a target. Invalid
bases break continuity: they cannot create a branch link across a gap.
Repeated visits contribute support once within each read or overlapping mate
pair. This avoids counting the same read evidence twice, but does not
deduplicate distinct FASTQ records into independent molecules. Equally
supported opposite-strand mappings contribute only their common local evidence,
not an arbitrarily chosen branch.

This remains an opt-in heuristic, not proof of a complete haplotype. Paired
long-range links are not yet used in path selection. V4 development builds use
bounded disk replay for normal sPCR, including stdin, without rereading the
original source. Replay needs temporary disk space and can add runtime. Explicit
incremental counting retains its legacy memory-based replay behavior.

### Working with complex samples

Some samples contain multiple similar templates that you want to recover as distinct products rather than collapse into a single consensus: metagenomic samples with several related taxa, heterozygous individuals where allelic variants matter, multi-copy gene families where paralogs differ by a handful of bases, or pooled samples. Multiple emitted products are assembly heuristics, not resolved full haplotypes.

To pull multiple similar products out of a complex sample:

- Lower the per-primer `dedup-edit-threshold`. Sharkmer's final deduplication collapses any two output records within this many edits (Levenshtein distance) of each other; the default is 10, which is appropriate when you expect at most one true product per gene but discards closely related variants. Set it lower (e.g. `dedup-edit-threshold=2` or `dedup-edit-threshold=0`) to retain products that differ by only a few bases. For example:

  ```
  --pcr-primers "forward=...,reverse=...,name=CO1,max-length=800,dedup-edit-threshold=2"
  ```

Lowering the dedup threshold retains more distinct assembled candidates, but cannot establish their full-length phase or copy number.

## Incremental kmer counting

Kmer analyses have become an essential component of many routine genomic analyses ([Manekar and Sathe, 2018](https://doi.org/10.1093/gigascience/giy125)). There are multiple excellent highly optimized stand-alone kmer counters, including [Jellyfish](https://github.com/gmarcais/Jellyfish) ([Marçais and Kingsford, 2011](https://doi.org/10.1093/bioinformatics/btr011)) and [KMC](https://github.com/refresh-bio/KMC) ([Kokot et al., 2017](https://doi.org/10.1093/bioinformatics/btx304)). These tools ingest sequence data, such as raw reads, and generate a variety of intermediate products, including count tables of all observed kmers and histograms of observed kmer counts. A variety of downstream tools are available for specific biological analyses. These include genome size estimation with GenomeScope2.0 ([Ranallo-Benavidez et al., 2020](https://doi.org/10.1038/s41467-020-14998-3)).

Kmer spectra analyses typically focus on a single snapshot of data - the complete set of kmers at the time the analysis is performed. Many questions that motivate kmer spectrum analyses are about what happens as data are added. Rather than performing a single analysis on all the data, one can rarefy the data and look at progressively larger nested subsets of reads. This provides more insight into the data in hand, builds better intuition for what changes as data are added, and allows the investigator to better understand what would happen if more data were added. But reanalyzing nested subsets is computationally expensive, since all the data shared across nested subsets are reanalyzed.

Incremental kmer counting, as implemented in `sharkmer`, allows investigators to efficiently investigate the effects of adding data without needing to re-analyze nested subsets. Instead, the data are broken into exclusive subsets. kmer spectra are calculated once for each, and then incrementally combined. 

### Incremental kmer counting example - genome size estimation

Genome size estimation takes a lot of data (about 50x coverage of the genome), and a large amount of RAM. So this example isn't practical on most laptops, given their disk and RAM limitations, and will require a workstation or cluster.

We will use a *Cordagalma ordinatum* dataset from [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/SRX10340700). With `--ena`, sharkmer downloads the reads directly:

    sharkmer --chunks 10 -o output/ -s Cordagalma-ordinatum --ena SRR23143278

The `--chunks 10` argument specifies breaking the reads into 10 incremental subsets (histograms are only produced when `--chunks` is greater than 0). The `-o` argument specifies the output directory. The `-s` argument specifies a prefix for the output files.

Alternatively, with local files (gzipped or uncompressed):

    sharkmer --chunks 10 -o output/ -s Cordagalma-ordinatum data/SRR23143278_1.fastq.gz data/SRR23143278_2.fastq.gz

The incremental histogram files in this case will be:

    output/Cordagalma-ordinatum.histo # All the incremental histograms, each in their own column. Suitable for analysis with `sharkmer_viewer`.

    output/Cordagalma-ordinatum.final.histo # Just the final histogram with all data. Suitable for analysis with genomescope and other tools.

### Optional Python visualization tools

Optional Python tools for visualizing incremental kmer counting results are available in the [`sharkmer_viewer`](sharkmer_viewer/) folder. See the [sharkmer_viewer readme](sharkmer_viewer/readme.md) for installation and usage instructions.

### Implementation of incremental kmer counting

Here is an overview of how kmer counting works in `sharkmer`:

1. Fastq reads are ingested, split at any `N` bases, and distributed across `n` chunks.
2. Within each chunk, kmers are counted in a hashmap.
3. The hashmaps for the `n` chunks are summed one by one, and a histogram is generated after each chunk of
   counts is added in. This produces `n` histograms, each summarizing more reads than the last.

Incremental kmer counting is used when ingesting reads for other features, including *in silico* PCR.

## Tab completion

`sharkmer` can generate tab-completion scripts for your shell so that flag
names, panel names, and other arguments are completed when you press Tab.

If you installed via **bioconda** (`conda install sharkmer`), completions are
installed automatically — no extra steps needed.

For other installation methods (cargo install, manual build), you need to
generate and install the completion script yourself. First, check which shell
you are using:

```bash
echo $SHELL
```

Then follow the instructions for your shell:

**zsh** (default on macOS, common on Linux):

```bash
# Create the completions directory if it doesn't exist
mkdir -p ~/.zfunc

# Generate the completion script
sharkmer --completions zsh > ~/.zfunc/_sharkmer

# Add to your ~/.zshrc (only needed once):
#   fpath=(~/.zfunc $fpath)
#   autoload -Uz compinit && compinit
```

**bash:**

```bash
# System-wide (may require sudo):
sharkmer --completions bash > /etc/bash_completion.d/sharkmer

# Or per-user:
mkdir -p ~/.local/share/bash-completion/completions
sharkmer --completions bash > ~/.local/share/bash-completion/completions/sharkmer
```

**fish:**

```bash
mkdir -p ~/.config/fish/completions
sharkmer --completions fish > ~/.config/fish/completions/sharkmer.fish
```

After installing, open a new terminal session (or run `source ~/.zshrc` etc.)
for completions to take effect. Completion scripts are a static snapshot of the
available flags, so if you upgrade sharkmer you should regenerate them by
re-running the same command above. Bioconda users don't need to worry about
this — completions are updated automatically with each package upgrade.

## PCR Primer Panels

Primer panels are YAML files that bundle a set of primer pairs for a target
clade (e.g. `cnidaria`, `insecta`, `teleostei`) so they can be run together
with a single `--pcr-panel` flag. Built-in panels ship with sharkmer and can
be listed with `sharkmer --list-panels`; custom panels can be loaded from a
file with `--pcr-panel-file`. See [PCR.md](PCR.md) for the full panel
file schema, validation workflow, and guidance on contributing new panels.

## Development

See [CONTRIBUTING.md](CONTRIBUTING.md) for software development and testing information.

See [PCR.md](PCR.md) for primer, and primer panel, development, testing, and troubleshooting information.
