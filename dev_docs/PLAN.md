# Development plan: scalable, reliable sPCR

**Active version: 4.1.0-dev. Released baseline: [v4.0.0](https://github.com/caseywdunn/sharkmer/releases/tag/v4.0.0).**

**v4.1 goal:** make archive-scale sPCR runs easier to complete, diagnose,
and review. **Status:** in development. Follow the implementation order below.

Use the [v4.0 release plan](https://github.com/caseywdunn/sharkmer/blob/v4.0.0/dev_docs/PLAN.md)
and [final comparison](https://github.com/caseywdunn/sharkmer-benchmarks/tree/main/benchmarks/benchmark_results/v4-final-integration-20261117)
for the shipped counting and resource gates, historical checkpoints, and
comparison evidence. The [v3.2 release assessment](REVIEW_v3.2.md) records
the earlier biological evidence and deferrals.

Keep explicit incremental counting and its histogram workflow supported
through v4.x. Preserve the standard sPCR baseline as new read-evidence
policies are evaluated. Use the [resource contracts](COUNT_STORE_CONTRACTS.md)
and [sequence annotation conventions](SEQUENCE_ANNOTATIONS.md) for those changes.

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

## v4.1 — Archive-scale sPCR

### Implementation order

Freeze small v4.0.0 fixtures for the reported failures and select baseline
runs from skimaudit before tuning warning
retention or the panel. Keep benchmark output in the companion or external
storage.

1. **Make the node budget fit the memory budget.** Use the existing graph
   reservation estimate to cap effective node limits before counting, and
   report requested and effective limits. Document the current memory split
   and keep bounded seed-expansion summaries where the traversal measures them.
   Gate — reproduce the reported configuration and show that small targets
   finish while a capped target reports node-budget exhaustion. Reject an
   unusable run configuration before counting. **Gate met locally 2026-12-02.**
   The packaged v4.0.0 reproduction aborted at 8 GiB, and the fixed run
   completed with a 475,848-node cap. The mixed-target regression and full
   release checks passed. Linux and macOS CI passed before merging into `dev`.
   [#186](https://github.com/caseywdunn/sharkmer/issues/186)
2. **Record sequencing provenance during ingestion.** Fill `read_provenance`
   from original Illumina names. Check the first header per input to skip
   stripped names cheaply. Bound the header example and the number of groups
   by instrument, run, flowcell, lane, and index. Report unrecognized inputs,
   unparsed reads, and overflow totals. Gate — old and modern names, stripped
   headers, mixed groups, and non-UTF-8 fixtures preserve selected reads,
   counts, and products. Measure the cost on one recognized and one stripped
   input. **Gate met locally 2026-12-02.** Release checks passed. At 300,000
   reads per header profile, selected-read digests, counts, and FASTA matched
   v4.0.0. Median ingestion with provenance enabled was 7.2% slower for
   synthetic Illumina names and 4.5% faster for synthetic stripped names,
   with variable trial times. A 100,000-read replay also preserved the
   selected-read digest for an input containing a non-UTF-8 header.
   Linux and macOS CI passed before merging into `dev`.
   [#181](https://github.com/caseywdunn/sharkmer/issues/181) ·
   [PR #190](https://github.com/caseywdunn/sharkmer/pull/190)
3. **Report primer k-mer evidence.** Reuse primer discovery to summarize
   distinct matching k-mers, their summed and maximum counts, and the number
   passing the minimum count, per primer and direction. State the scope of
   any capped discovery. Gate — exact fixture counts distinguish no match,
   below-threshold matches, and adequate matches without a connecting path.
   **Gate met locally 2026-12-02.** The CLI fixture reproduced all three
   outcomes and reported the expected counts across mismatch levels. The
   100,000-read cnidaria fixture matched the selected-read digest, count
   fingerprint, and both FASTA files from v4.0.0. On a 300,000-read fixture,
   median PCR-stage time was 2.41 s with primer evidence and 2.49 s on the
   preceding `dev` build. Linux and macOS CI passed before merging into `dev`.
   [#183](https://github.com/caseywdunn/sharkmer/issues/183) ·
   [PR #191](https://github.com/caseywdunn/sharkmer/pull/191)
4. **Explain length failures.** Report bounded length and support summaries
   for observed out-of-range paths that reach the end primer. Report a search
   that stops at its length or work limit separately. Gate — short and long
   completions have the correct direction of failure, truncated searches show
   their limit, and near-misses remain diagnostic entries.
   **Gate met locally 2026-12-02.** The CLI fixtures distinguished 160 bp
   and 400 bp completions and an incomplete diagnostic search. The 210 bp
   boundary product matched v4.0.0. A 500,000-read archive control preserved
   the count fingerprint and all 258 standard and warning FASTA records.
   Linux and macOS CI passed before merging into `dev`.
   [#184](https://github.com/caseywdunn/sharkmer/issues/184) ·
   [PR #192](https://github.com/caseywdunn/sharkmer/pull/192)
5. **Reduce low-value warning output.** Use the completion diagnostics from
   #184 to distinguish repeat hypotheses that reach both primers from paths
   clipped at the length ceiling. Select a deterministic per-target cap from
   the frozen comparison, and report how many candidates were withheld and why.
   Retain eligible warning records in the same FASTA, including on targets
   with standard products, and keep `--no-emit-uncertain`. Gate — standard
   controls match v4.0.0, including
   completed products at the length limit. Audit cases emit fewer low-value
   warnings, and changes to reference-supported warning-only recovery are
   reviewed before setting the default cap. Treat missing reference evidence
   as unassessed.
   **Gate met locally 2026-12-02.** The cap of eight reduced warning records
   from 1,460 to 382 in 16 frozen runs. Standard FASTA, selected-read digests,
   and count fingerprints matched v4.0.0. All four assessable lineage-span
   matches and both archived dominant-warning markers were retained. One of
   four unassessed targets had fewer candidates. All manifests validated.
   Linux and macOS CI passed before merging into `dev`.
   [#182](https://github.com/caseywdunn/sharkmer/issues/182) ·
   [PR #194](https://github.com/caseywdunn/sharkmer/pull/194)
6. **Make ENA downloads more reliable.** This can start independently. Default
   scheme-less ENA links to HTTPS. Reuse the HTTP client for bounded retries
   and resume only when the verified compressed-byte offset, range response,
   and source identity agree. Report transferred bytes, retries, and protocol
   in stats.
   Gate — an interrupted test stream produces the same selected reads, counts,
   and products as the clean stream. Range mismatches and exhausted retries
   preserve accepted outputs and leave the interrupted download incomplete.
   **Gate met locally 2026-12-02.** Resume tests preserved exact reads, counts,
   and the fixture product in both streaming and cached runs. Invalid range
   and identity responses stopped the read, and exhausted retries preserved
   a previous verified cache entry. The full release checks passed.
   [#188](https://github.com/caseywdunn/sharkmer/issues/188)
   Follow-up [#198](https://github.com/caseywdunn/sharkmer/issues/198) uses the
   bounded retry budget when a mirror supplies the wrong initial length, an
   invalid resume response, or HTTP 403. Gate — retries preserve selected
   reads, exact counts, and FASTA, and exhausted retries preserve accepted
   output.
   **Gate met locally 2026-12-02.** The direct and cached fixtures preserved
   selected reads, counts, and products after rejected responses. Exhaustion
   preserved the previous verified cache and delivered no rejected bytes.
   The concurrent retest reported three mid-stream drops. Renew the eight-retry
   budget after 4 MiB of compressed progress since the last retry, with jittered
   backoff capped at 30 seconds. Log retry causes, exhaustion, and files that
   cannot be safely resumed. Gate — a progressing stream recovers after using
   more than one retry window. Repeated drops with limited progress stop within
   one window. **Gate met 2026-12-03.** The fixtures passed on both backends.
   At `f32d0cb`, all 12 concurrent HTTPS streams completed and reproduced
   previous selected-read digests and FASTA products.
   [Concurrent retest](https://github.com/caseywdunn/sharkmer/issues/198#issuecomment-7362234206)
7. **Default to compact stats.** Land the new summaries first, then add
   `--stats compact` and `--stats full`. Both keep run and target summaries,
   provenance, product IDs and lengths, warning evidence, and the fields used
   for manifest validation. Full mode retains detailed traces. Mark the mode
   in stats and document optional fields and the migration from v4.0.
   Gate — both modes emit identical FASTA and validate against their own
   manifests. Saved v4.0 fixtures still load, and the paired audit subset
   measures the savings.
   **Gate met locally 2026-12-02.** Full and compact modes had identical
   FASTA, selected-read digests, and count fingerprints in four frozen
   archive runs. Both modes and the saved v4.0 manifests validated. Compact
   stats totaled 315,238 bytes versus 4,526,348 bytes in full mode, a 93% reduction.
   [#185 default decision](https://github.com/caseywdunn/sharkmer/issues/185#issuecomment-7176535353)
8. **Validate and ship the eukaryote panel.** Compare the skimaudit v0.3
   candidate with the v0.2 benchmark after #182–#184 and #186. Test
   representative held-out runs across clades and read depths, track
   target recovery, taxonomic resolution, and run cost, and
   verify primer citations and cross-matches. Document primate sentinel results
   separately from evidence for human identification. Gate — the panel passes
   schema, export, and validation checks, and the representative results pass
   agreed criteria set before tuning. If the gate needs general primer or
   graph changes (#106, #146, or #147), review that dependency before expanding
   v4.1 scope or moving panel delivery to a follow-up.
   **Technical checks passed locally 2026-12-02.** The experimental built-in
   panel passed schema, export, and loader checks and all five declared runs
   completed in the validation harness. It reproduced the custom-panel
   output in four held-out positive controls and recovered both Alu products
   and a reference-supported ATP8 product in the human control.
   [#187](https://github.com/caseywdunn/sharkmer/issues/187)
9. **Identify the panel in the run stats.** Gate — both stats modes identify
   each loaded panel, with the SHA-256 computed from the same bytes used by
   the parser. Check the embedded panel and a file whose bytes change while
   its primers stay the same.
   **Gate met locally 2026-12-03.** The CLI test passed in compact and full
   modes on both counting backends. The URL test matched the checksum of the
   decoded YAML. The embedded eukaryota 0.3.1 YAML matches `f32d0cb`.
   [#207](https://github.com/caseywdunn/sharkmer/issues/207) ·
   [PR #208](https://github.com/caseywdunn/sharkmer/pull/208)

### Release gate

- Run `scripts/release-check` and compare exact counts and standard FASTA
  products against the frozen v4.0.0 controls under the same feasible settings.
  Check warning and failure accounting, both stats modes, and interrupted ENA
  inputs through their normal entry points. **Status:** local checks passed
  2026-12-02 on the integrated candidate. Both count backends passed the
  release suite. Four frozen v4.0.0 controls matched selected-read digests,
  exact counts, and all 27 standard FASTA records. The two stats modes
  produced identical capped warning output and valid manifests. The live
  ENA smoke selected 1,000 reads over HTTPS with two retries.
- Verify that the file-limit regression test preserves its independent
  descriptor census on Linux kernels that hide wait-channel names. Run it
  with both count backends, including on Misha. **Status:** both backends
  passed the targeted test on Bouchet on 2026-12-02. The maintainer accepted
  the fix and requested closure on 2026-12-03. Direct Misha verification was
  waived for this release.
  [#200](https://github.com/caseywdunn/sharkmer/issues/200)
- Review the warning-retention comparison and representative panel evidence.
  The wider nine-panel and low-coverage policy work follows under #129 and the
  later recovery plan below. **Status:** warning comparison reviewed in
  [#182](https://github.com/caseywdunn/sharkmer/issues/182). The held-out
  comparison supports experimental screening. The panel notes and PCR guide
  explain the reference match required to interpret ATP8 after the honey bee
  case. [Panel comparison](https://github.com/caseywdunn/sharkmer/pull/197) ·
  [ATP8 test](https://github.com/caseywdunn/sharkmer/issues/187#issuecomment-7354780890)
- Document compact stats as the default, how to request full diagnostics, and
  which warning outputs and reported limits can change. Obtain user approval
  to release. **Status:** the interface changes are documented in the
  [changelog](../CHANGELOG.md) and [annotation conventions](SEQUENCE_ANNOTATIONS.md).
  The maintainer approved the v4.1.0 release on 2026-12-03. The ongoing archive
  trials are independent of the release. Freeze the built-in eukaryota panel
  at 0.3.1.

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
