# Development plan: scalable, reliable sPCR

**Release candidate: v4.2.0. Released baseline: [v4.1.0](https://github.com/caseywdunn/sharkmer/releases/tag/v4.1.0).**

The [v4.1 release plan](https://github.com/caseywdunn/sharkmer/blob/v4.1.0/dev_docs/PLAN.md)
records the archive-scale sPCR changes, checks, and release scope. The
[v4.0 release plan](https://github.com/caseywdunn/sharkmer/blob/v4.0.0/dev_docs/PLAN.md)
records the counting and resource changes. Keep explicit incremental counting
and its histogram workflow through v4.x. Use the
[resource contracts](COUNT_STORE_CONTRACTS.md) and
[sequence annotation conventions](SEQUENCE_ANNOTATIONS.md) for future changes.

## Repository size and benchmark storage

The [public companion repository](https://github.com/caseywdunn/sharkmer-benchmarks)
holds browseable reports and protocols, including the final v4 verification.
Its [historical archive](https://github.com/caseywdunn/sharkmer-benchmarks/releases/tag/legacy-2026-11)
preserves all 1,538 result files at `7bd1ac3` and a benchmark-only Git bundle
covering both historical results directories. The downloaded archives matched
their checksums. The original Git bundle and unpublished result files are
backed up separately in the development workspace.

**History cutover completed 2026-12-02.** A fresh GitHub clone verified all 34
refs and a 33.21 MiB Git pack. The rewrite removed both historical benchmark
result paths and preserved every other file at each ref tip. Use a fresh clone
for new work and transfer unpublished commits from older clones as needed.
The companion holds the original sources for all eight tags. Bioconda 4.0.0
build 1 uses the verified checksum-pinned release asset. The pre-rewrite Git
bundle provides a rollback point. [Original source archives](https://github.com/caseywdunn/sharkmer-benchmarks/releases/tag/original-sources-2026-11) · [Bioconda recipe](https://github.com/bioconda/bioconda-recipes/pull/72053)

## v4.2

- [x] Copy PCR-usable k-mer counts into memory when counting spills to disk
  and the copy fits the count-table budget. The targeted tests preserved
  products with both in-memory copying and disk fallback. [PR #213](https://github.com/caseywdunn/sharkmer/pull/213)
- [x] Skip and report reads with invalid bases. The affected archive
  sample produced identical FASTA after its two invalid reads were removed.
  [PR #215](https://github.com/caseywdunn/sharkmer/pull/215)

### v4.2.0 GitHub release gate

- **Met 2026-12-05.** The pre-release tree at `871e0d1` passed the full
  offline release suite on Bouchet with both counting backends. Four saved
  inputs matched v4.1.0's selected-read digests, count fingerprints, and
  all 154 FASTA records in compact and full stats modes.
  [Linux and macOS CI](https://github.com/caseywdunn/sharkmer/actions/runs/47598188909)
- **Waived by the user for v4.2.0 on 2026-12-05.** Full regression
  benchmarks and biological panel validation campaigns. The release check
  includes the reference audit and panel schema, export, and loader checks.
- **Approved by the user on 2026-12-05.** Publish v4.2.0 on GitHub.

## Later — Archive-scale follow-ups

- [ ] [#199](https://github.com/caseywdunn/sharkmer/issues/199) — Evaluate how
  to reduce off-target warning-only products while preserving reference-backed
  recoveries from the frozen #182 comparison. Use downstream census filtering
  for the v4.1 pilot and full run.
- [ ] [#201](https://github.com/caseywdunn/sharkmer/issues/201) — Parse flowcell
  and lane from MGI/DNBSEQ read names for provenance.

## Later — Read evidence and low-coverage nuclear recovery

- [ ] [#129](https://github.com/caseywdunn/sharkmer/issues/129) — Complete the
  held-out registration and full nine-panel biological evaluation deferred
  from v3.2, before new recovery-policy changes or broad accuracy claims.
  Preserve independent truth, callable targets, negative controls, and explicit
  unavailable/unassessed outcomes; regression success is not a substitute.
  Obtain an independently annotated Agalma ITS source without filling the gap
  with assembled products or misannotated sources. Review gene annotation
  independently of public sequence origin, and add independent same-sample
  truth and read-backed assessment of divergent/repeat regions. Cross-individual
  differences alone do not establish incorrect products.

- [ ] [#146](https://github.com/caseywdunn/sharkmer/issues/146) — Batch primer discovery without combinatorial variant enumeration.
- [ ] [#147](https://github.com/caseywdunn/sharkmer/issues/147) — Build length-bounded target graphs and compact nonbranching paths.
- [ ] [#148](https://github.com/caseywdunn/sharkmer/issues/148) — Use read-spanning branch histories to resolve repeats and constrain paths.
  Integrate bounded quality-preserving replay and positioned histories under
  #145/#116 behind an experimental opt-in path, with feature-off compatibility
  against its frozen baseline. Specify ambiguity-preserving variant-aware
  mapping before reconstructing alternatives. Marginal coverage does not
  justify repairing missing edges or relaxing repeat gates. Admission changes
  require cause-specific positive evidence, repeat/mixture controls, and fresh
  released-baseline high-copy comparisons that retain historical v3.1 identity
  checks.
- [ ] [#149](https://github.com/caseywdunn/sharkmer/issues/149) — Add evidence-based low-coverage nuclear recovery and partial outcomes.
- [ ] [#116](https://github.com/caseywdunn/sharkmer/issues/116) — Stream reads through bounded batches of target graphs; replace the
  old per-gene full-input scan proposal and all-read RAM vector.
- [ ] [#101](https://github.com/caseywdunn/sharkmer/issues/101) — Apply mate orientation and insert-size constraints to paths.
- [ ] [#99](https://github.com/caseywdunn/sharkmer/issues/99) — Use conservative evidence-aware pruning; lack of evidence is not
  automatically evidence of an erroneous edge.
- [ ] [#106](https://github.com/caseywdunn/sharkmer/issues/106) — Add explicit primer alternatives with current CLI/schema semantics
  and selection that does not erase minority alternatives.
- [ ] [#127](https://github.com/caseywdunn/sharkmer/issues/127) — Expose suggested-k guidance without silently switching global k.
- [ ] [#114](https://github.com/caseywdunn/sharkmer/issues/114) — Re-profile the proposed scoring optimization; implement only if
  it remains material after graph changes.

Dependency order: seeding/target graphs and replay → [#116](https://github.com/caseywdunn/sharkmer/issues/116) and [#101](https://github.com/caseywdunn/sharkmer/issues/101) →
linked-path evidence → low-coverage policy and [#99](https://github.com/caseywdunn/sharkmer/issues/99). [#106](https://github.com/caseywdunn/sharkmer/issues/106) and [#127](https://github.com/caseywdunn/sharkmer/issues/127) support
primer usability; [#114](https://github.com/caseywdunn/sharkmer/issues/114) is an optional measured optimization.

Maintain an explicit standard policy and add an opt-in low-coverage policy.
Use per-target/per-haplotype coverage, realistic intron spans, and
paralog/orthology evaluation. Admit singletons only under a specified evidence
model, not by globally relaxing all pruning. Return partial assemblies where
useful, with an explicit distinction from complete amplicons.

Evaluate local multi-k assembly on recruited/replayed reads after single-k
behavior is validated. Smaller k can restore overlap and larger k can resolve
some repeats; neither establishes unobserved bases or unsupported phase.
Keep this experiment separate from the release gate for the proven gains.

### Release gate

- Interior reads and both strands contribute equivalent valid evidence.
- Evidence buffering is independent of total input length, with graph batch
  size and retained links bounded or spilled explicitly.
- Repeat lengths require read/fragment evidence; insufficient linkage yields
  ambiguity rather than a fabricated complete product.
- Publish held-out callable recall and sequence precision across nuclear depth,
  heterozygosity, intron length, and paralog similarity.
- Demonstrate that singleton rescue improves recall without an unreviewed
  increase in false products; physical gaps remain partial/unknown.
- Standard high-copy behavior remains a protected benchmark class.

## Later — Metagenomic diversity

- [ ] [#150](https://github.com/caseywdunn/sharkmer/issues/150) — Preserve rare templates through sPCR seed, threshold, and path search.
- [ ] [#151](https://github.com/caseywdunn/sharkmer/issues/151) — Report supported haplotypes, uncertainty, and defensible target abundance.
- [ ] [#68](https://github.com/caseywdunn/sharkmer/issues/68) — Document downstream classifier/workflow integration using current
  flags and explicit limitations on marker resolution and organism abundance.

Add an explicit diversity policy. Explore plausible components and coverage
levels after a dominant product is found. Preserve exact distinct sequences by
default; optional similarity clustering is separate from assembly.

Use branch histories and mate constraints to preserve supported linkage.
If two distant variants have no distinguishing read/fragment evidence, report
phase blocks or ambiguity instead of enumerating possible combinations as
observed haplotypes. Estimate abundance from discriminating sequence and
compatible reads; do not equate shared marker coverage with organism counts.

### Release gate

- Recover both supported products in the 100:4 mixture with common primer ends.
- Evaluate 1 bp differences, indels, multiple similar templates, >40 seed
  candidates, and >20 genuine products under configured limits.
- Publish precision, rare-template recall, chimera rate, phasing accuracy, and
  abundance error stratified by target coverage and divergence.
- Every product carries evidence/completeness information; truncation is visible.
- No confident organism count or full haplotype is claimed when the marker or
  linkage is uninformative.

## Benchmark matrix and acceptance policy

Keep calibration and held-out evaluation separate. Freeze fixture identities,
truth, and target-specific tolerances before parameter sweeps.

- Existing rRNA/organelle successes, repetitive/AT-rich targets, and known
  failures; compare whole products rather than FASTA counts.
- Nuclear per-target/per-haplotype depths such as 1, 2, 3, 5, 10, 20, and 40x,
  including heterozygosity, introns, paralogs, and absent targets.
- Known metagenomic mixtures spanning abundance ratios and sequence divergence;
  vary absolute minority depth separately from abundance ratio.
- Error-free controls, realistic quality/error profiles, primer mismatches,
  physical gaps, and deliberately unresolvable repeat/phase cases.
- Plain/gzip/multi-member gzip, paired/interleaved/single-end, local/replayed/
  one-shot inputs; multiple k values and 1/2/4/8 threads where supported.
- Small exact-oracle tests, the included fixture, approximately 1M-read common
  workloads, and deep datasets that exceed the in-memory budget.

Record decompression/parsing, emission, table updates, merge/finalization,
seed discovery, graph building, threading, search, total wall time, peak RSS,
allocator heap separately, disk usage, and count-store lookup performance.
Benchmark without graph dumps for ordinary runtime; measure diagnostics
separately. Do not promise a speedup before the relevant measurements exist.

Required correctness gates are absolute. Biological improvements need reviewed
precision/recall thresholds on callable truth sets; sequencing depth alone
cannot guarantee complete recovery. Performance changes require reproducible
end-to-end improvement, not just a faster isolated hash benchmark.

## Design references

These are comparison/design references, not dependencies on their software.

- [Jellyfish: exact parallel counting with a specialized shared table](https://pmc.ncbi.nlm.nih.gov/articles/PMC3051319/).
- [KMC 3: counting and manipulating k-mer statistics](https://academic.oup.com/bioinformatics/article/33/17/2759/3796399).
- [Linked de Bruijn graphs: retaining read-scale connectivity](https://pubmed.ncbi.nlm.nih.gov/29554215/).
- [Bifrost: compacted graph construction and indexing](https://pmc.ncbi.nlm.nih.gov/articles/PMC7499882/).
- [metaSPAdes: local coverage and metagenomic assembly challenges](https://pmc.ncbi.nlm.nih.gov/articles/PMC5411777/).
