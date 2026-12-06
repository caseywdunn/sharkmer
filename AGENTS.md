# Product behavior

The user prefers **simple, inclusive behavior by default**. Out-of-the-box
operation should deliver as much useful sequence information as the bounded
analysis produces, with clear annotations that let users choose what to keep.

- Include standard products and repeat-uncertain hypotheses together in the
  normal per-target output FASTA. Do not require an opt-in flag or a separate
  uncertainty FASTA to obtain those hypotheses.
- Use stable, meaningful FASTA annotations with defined omission semantics.
  Keep ordinary headers simple and related fields recognizable by shared
  prefixes. Make filtering with simple shell commands straightforward,
  and provide an explicit opt-out for users who want only standard products.
- Keep delivery simple while preserving provenance and the distinction between
  an emitted hypothesis and a biologically validated sequence. More emitted
  records do not establish more validated loci, haplotypes, or correct repeats.
- Keep search and retention bounded, and report when those limits are reached.
  Inclusive delivery does not imply exhaustive enumeration.

Apply this preference when making future interface and output decisions.

## Resource scope and maintenance

Keep v4 resource controls focused on Sharkmer-owned data buffers. Use established
libraries for HTTP, URL handling, DNS, TLS and runtime services; allow failures
to propagate rather than implementing per-allocation admission inside them.
Use measured process headroom and existing OS safeguards, without claiming a
portable whole-process RAM bound. Keep fixes for demonstrated failures small.
Preserve accepted outputs and reject incomplete work after errors/interruption.
See [the resource boundary](dev_docs/COUNT_STORE_CONTRACTS.md#v4-resource-boundary).

## Repository size

Keep this production repository small. Store benchmark reports and protocols in
the [benchmark companion](https://github.com/caseywdunn/sharkmer-benchmarks).
Store large outputs, logs, binaries and experiment archives outside Git.
Keep maintained code, documentation and small test fixtures here. Inspect
file sizes before staging and leave ignored analysis artifacts out of commits.

## Development documentation

Start with [the developer index](dev_docs/README.md),
[the active plan](dev_docs/PLAN.md), and
[the architecture overview](dev_docs/OVERVIEW.md).
Use [CONTRIBUTING.md](CONTRIBUTING.md) for builds, checks, and releases.
Historical protocols and results preserve their dated evidence scope.

## Release approval

Get explicit user approval for each release channel and version. Follow the
[GitHub release procedure](CONTRIBUTING.md#github-release) for source releases.
Start the [Bioconda release procedure](CONTRIBUTING.md#bioconda-release)
once the selected GitHub release is published and the user has separately
approved that version for Bioconda.

## Sequence annotations

Follow [semantic conventions for sequence annotations](dev_docs/SEQUENCE_ANNOTATIONS.md)
when designing or changing FASTA annotations and their associated evidence.
It is the canonical home for field meanings, shared prefixes, readable
values, and omission rules. It distinguishes agreed design from current
output and scopes breaking changes to released fields for v4.0.

## Commits

End agent-written commit messages with a `Co-Authored-By` trailer naming the
actual model and version. If the version is unavailable, say `version unknown`
rather than guessing.
