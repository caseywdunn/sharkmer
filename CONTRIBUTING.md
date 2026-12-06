# Contributing

### Installation from a specific branch on the repository

This allows you to test pre-release features.

Install sharkmer from a specific branch on the repo:

    cargo install --git https://github.com/caseywdunn/sharkmer.git --branch dev

Re-run the install command to pull and build the latest changes:

    cargo install --git https://github.com/caseywdunn/sharkmer.git --branch dev --force

To remove sharkmer:

    cargo uninstall sharkmer

## Development

After cloning the repo, install the pre-commit hook:

    ln -sf ../../scripts/pre-commit .git/hooks/pre-commit

This runs the baseline Rust checks before every commit: `cargo fmt --package sharkmer --check`,
format checking for the patched client source,
`cargo clippy -- -D warnings`, and `cargo test --release`. The complete
release check below also covers both backends, Python, panels, and metadata.

Some common rust tasks in development:

    cargo test
    cargo clippy
    cargo clippy --fix
    cargo fmt
    cargo build # Debug
    cargo build --release

### Test data

Integration tests use a 100k-read fixture from ERR571460 (Porites lutea),
stored gzipped at `tests/fixtures/ERR571460_100k_R1.fastq.gz`. No manual
setup is needed — `cargo test` handles it automatically.

## Branching model

### Branches

- `master` — tagged releases only. Never commit directly to master.
- `dev` — active development for the next unreleased version. All feature
  work targets this branch.
- `vN` (e.g. `v2`, `v3`) — release maintenance branches, created from the
  release tag when a major version ships. Used only for patches to released
  versions.
- Issue branches — created from `dev` (or from `vN` for patches), named after
  the issue they address.

### Normal workflow

1. Create an issue branch from `dev` (`git checkout -b issue-NNN dev`)
2. Do the work, ensure it passes quality gates
3. Push the issue branch and open a pull request into `dev`; merge after CI passes
4. Delete the issue branch
5. When the user approves a GitHub release, follow the
   [GitHub release procedure](#github-release), including its maintenance
   branch and return-to-dev steps

Always merge and push completed issue branches to `dev` before starting the
next issue. This keeps `dev` up to date and avoids dependency tangles when
later issue branches need earlier work.

### Patching a released version

If a bug is found in v2.0 while v3.0 is in development on `dev`:

1. Create an issue branch from `v2`
2. Fix the bug
3. Merge to `v2`, tag `v2.0.1`
4. Merge `v2` to `master`
5. Cherry-pick the fix into `dev` so the next version gets it too

### Quality gates

A branch is considered passing when:

- `cargo test --release` passes
- `cargo clippy -- -D warnings` reports no warnings
- `cargo fmt --package sharkmer --check` reports no changes needed
- `rustfmt --edition 2018 --config skip_children=true --check vendor/ureq-2.12.1/src/chunked/decoder.rs vendor/ureq-2.12.1/src/middleware.rs` reports no changes needed

The pinned HTTP client is included under `vendor/ureq-2.12.1` for a bounded
chunk-framing patch. Format the application and the changed client source
explicitly; `cargo fmt --all` would also rewrite untouched upstream files.
Keep the vendored directory in Git/source builds and preserve its license and
origin files. Its patch and audit are described in
[HTTP workspace](dev_docs/HTTP_WORKSPACE.md).

## GitHub release

Get explicit user approval before publishing the selected version on GitHub.
The approval covers the release tag, source archive, checksum, and the branch
updates below. Bioconda publication has a
[separate approval and procedure](#bioconda-release). The user can choose which
published GitHub versions to distribute through Bioconda.

These steps assume all work is complete on `dev`, quality gates pass, and
regression benchmarks have been run.

**v3.2 scope exception approved by the user, 2026-11-08:** follow the retained
[release assessment](dev_docs/REVIEW_v3.2.md#decision-ownership-2026-11-08) and
[final-build results](https://github.com/caseywdunn/sharkmer-benchmarks/blob/main/benchmarks/benchmark_results/v3.2-final-check-20261108/RESULTS.md)
in place of the full benchmark and biological sample campaigns in steps 1–3.
Use the retained release-baseline evidence and focused check of saved sequences,
warning classifications, and the four flagged performance comparisons; keep
the intentional plant-assay change separate. The new held-out dataset and
full nine-panel biological evaluation are deferred, not passed. Quality gates,
reference-provenance checks, and schema/export/loader checks for all built-in
panels and the reference example remain required. Retain the deferred biological
work before further assembly tuning or broad accuracy claims. The general
procedure below continues to apply to other releases.

### 1. Run benchmarks and retain evidence

Before preparing the release, run the full regression benchmark suite on `dev`
and retain the results outside version control:

    conda activate sharkmer-bench
    python benchmarks/run_benchmark.py

Review the results in `benchmarks/benchmark_results/` and compare the structured
per-product YAML records, classifications, and performance fields with prior
runs. There is no separate comparison script. Investigate regressions before
proceeding. Save the report, protocol and evidence index in the
[benchmark companion](https://github.com/caseywdunn/sharkmer-benchmarks).
Archive large outputs outside Git and record the evidence location in the PR.
Archive local evidence before removing its working directory.

### 2. Validate all built-in panels

Run the full panel validation suite to confirm all built-in panels load,
parse, and produce amplicons against their declared validation samples.
On a local machine:

    conda activate sharkmer-bench
    bash scripts/validate_all_panels.sh

On the Bouchet HPC cluster (submits one SLURM job per panel):

    ml Rust GCC
    cargo build --release
    bash scripts/validate_all_panels_slurm.sh

If any panel fails, fix the discrepancy before proceeding. Pass `--no-blast`
to skip BLAST validation if a local BLAST database is unavailable.

### 3. Validate the reference panel

`panels/examples/reference.yaml` is a documentation panel that exercises
every schema v2 feature — multiple primer indices, deprecated entries,
compartment/gene_type/copy_number metadata, and so on. It is not embedded
in the binary but must parse and validate cleanly before every release:

    conda activate sharkmer-bench
    python scripts/validate_panel.py panels/examples/reference.yaml

If the reference panel fails to load or validate, the schema implementation
or documentation is out of sync. Fix the discrepancy before proceeding.

### 4. Check readiness and prepare the release

Confirm that readiness gates in `dev_docs/PLAN.md` are met or explicitly
waived.
Activate the benchmark environment (which supplies Python, PyYAML, jsonschema,
and BLAST+) and use a Rust toolchain with rustfmt and Clippy. Run the same
release check used by CI on pull requests into `master`:

    git fetch origin
    git switch dev
    git merge --ff-only origin/dev
    conda activate sharkmer-bench
    scripts/release-check

The check runs formatting, Clippy and Rust tests with both backends, the full
Python suite, the offline reference audit, all built-in panels and the
reference example (schemas, exports, and loader dry runs), and the pinned
known-answer CLI fixture. It checks Cargo, lockfile, and changelog agreement.
Run the biological campaigns separately as described in steps 1–3. Use
`--offline` when Cargo dependencies are cached and `--only` to select
individual gates for diagnosis. On the cluster, run the full check in a Slurm
allocation.

Prepare a release branch from the checked `dev` (the examples use v3.2.0):

    VERSION=3.2.0
    git switch -c "release-${VERSION}" origin/dev

Set the package version in `Cargo.toml` and `Cargo.lock` to `${VERSION}` without
`-dev`. Rename the changelog's `[Unreleased]` heading to
`[${VERSION}] - YYYY-MM-DD` with the actual release date.
Run `scripts/release-check` again, then commit these changes. Save the release
changelog section for the pull requests and GitHub release:

    awk -v heading="## [${VERSION}] -" 'index($0, heading)==1 {printing=1; next} /^## / && printing {exit} printing {print}' CHANGELOG.md > /tmp/sharkmer-release-notes.md
    git push -u origin "release-${VERSION}"
    gh pr create --base dev --head "release-${VERSION}" --title "Prepare ${VERSION}" --body-file /tmp/sharkmer-release-notes.md
    gh pr checks "release-${VERSION}" --watch
    gh pr merge "release-${VERSION}" --merge

### 5. Merge the release into master

Open the release pull request from `dev`. After CI passes and the user
approves this version for GitHub, merge with a merge commit to preserve the
development history:

    gh pr create --base master --head dev --title "Release ${VERSION}" --body-file /tmp/sharkmer-release-notes.md
    gh pr checks dev --watch
    gh pr merge dev --merge

### 6. Tag the exact released commit

    git fetch origin
    git tag -a "v${VERSION}" origin/master -m "Release ${VERSION}"
    git push origin "v${VERSION}"

### 7. Create the GitHub release

Attach a source archive from the tagged tree and its SHA-256 checksum.

    release_assets=$(mktemp -d)
    source_asset="sharkmer-${VERSION}.tar.gz"
    git archive --format=tar.gz --prefix="sharkmer-${VERSION}/" "v${VERSION}" > "${release_assets}/${source_asset}"
    (cd "${release_assets}" && sha256sum "${source_asset}" > "${source_asset}.sha256")
    gh release create "v${VERSION}" --verify-tag --title "${VERSION}" --notes-file /tmp/sharkmer-release-notes.md \
        "${release_assets}/${source_asset}" "${release_assets}/${source_asset}.sha256"

### 8. Advance the release maintenance branch

For v3.2, fast-forward the existing `v3` branch to the release tag:

    git switch v3
    git merge --ff-only origin/v3
    git merge --ff-only "v${VERSION}"
    git push origin v3

If there is no local `v3`, first use `git switch --track origin/v3`. Create a
new `vN` branch from the tag only when releasing a new major version that has
no maintenance branch. A failed fast-forward requires investigating the branch
history; do not recreate or force-push the existing branch.

### 9. Resume development and verify ancestry

Start from `origin/master` so the next development branch carries the actual
release merge commit:

    git fetch origin
    git switch -c "post-release-${VERSION}" origin/master

Set the next development version in `Cargo.toml` and `Cargo.lock`, add an
empty `[Unreleased]` changelog section, and prune the released section from
`dev_docs/PLAN.md` while preserving its evidence and deferred work. Run
`scripts/release-check`, commit, and return these changes to `dev` through a PR:

    git push -u origin "post-release-${VERSION}"
    gh pr create --base dev --head "post-release-${VERSION}" --title "Start development after ${VERSION}" --body "Preserve release ancestry and start the next development version."
    gh pr checks "post-release-${VERSION}" --watch
    gh pr merge "post-release-${VERSION}" --merge
    git fetch origin
    git merge-base --is-ancestor "v${VERSION}" origin/dev
    gh run list --workflow tag-check.yml --branch "v${VERSION}"

The ancestry check must succeed. Verify that the tag workflow passed. It
requires the tag, Cargo versions, and dated changelog to agree.

## Regression benchmarks

A benchmark suite in `benchmarks/` runs sharkmer against 13 real-world SRA
datasets across 6 of the 9 built-in primer panels. Run after each development
phase or before a release to check for regressions.

Set up the benchmark conda environment (first time only):

    conda init zsh      # or bash — writes conda hooks to your shell rc file
    # Restart your shell (or open a new terminal) for the hooks to take effect.
    # In a fresh shell that has not yet been restarted you can source the hooks
    # directly instead:
    #   source /opt/conda/etc/profile.d/conda.sh
    conda env create -f benchmarks/environment.yaml

Then activate it before running benchmarks:

    conda activate sharkmer-bench

    # Run the full benchmark (builds sharkmer, downloads data if needed, runs all samples)
    python benchmarks/run_benchmark.py

    # Run specific samples only
    python benchmarks/run_benchmark.py --samples Porites_lutea Agalma_elegans

    # Run the included offline counting oracle
    python benchmarks/run_benchmark.py --config benchmarks/known_truth.yaml -k 19 --scope counting-only --no-blast

Per-panel YAML and Markdown results and a commit-labelled combined summary are
written to `benchmarks/benchmark_results/`. Compare the structured per-product
records and performance fields between runs; the repository does not currently
provide an automated cross-run comparator.

Dataset roles, offline known-truth commands, and the registration gate for
future held-out data are defined in `benchmarks/DATASETS.md`. Results record
the executable fingerprint and workspace source observation, effective
command, input and reference checksums, cache protocol, stage timings,
throughput, table capacity, allocator peak, peak RSS when available, and final
run-directory size. Unavailable metrics remain null with an availability
statement.

Sample data is cached in `benchmarks/data/` and downloaded from ENA on first
run. The 1M setting is a requested FASTQ-record cap, not a promise that every
input reaches it; four calibration inputs exhaust earlier. The download streams
and truncates early, so it does not fetch full runs. Configuration (samples,
panels, read counts) is in `benchmarks/benchmark.yaml`.

## Bioconda release

Start only after the user explicitly approves a specific version for
Bioconda and that version is published on GitHub. The chosen tag may be
older than the latest GitHub release. Update the recipe as part of this
task. Follow the [Bioconda contribution workflow](https://bioconda.github.io/contributor/index.html).

The recipe files at the repo root (`meta.yaml` and `build.sh`) are the source
of truth. Make recipe changes in a separate pull request into Sharkmer
`dev`. Copy the recipe to a
[bioconda-recipes](https://github.com/bioconda/bioconda-recipes) checkout for
testing and submission.

Download the archive and its checksum from the approved GitHub release.
Continue only after verification succeeds. Replace the example version below
with the one approved for Bioconda.

    VERSION=4.1.0
    release_assets=$(mktemp -d)
    source_asset="sharkmer-${VERSION}.tar.gz"
    release_url="https://github.com/caseywdunn/sharkmer/releases/download/v${VERSION}"
    curl --fail --location --output "${release_assets}/${source_asset}" "${release_url}/${source_asset}" &&
        curl --fail --location --output "${release_assets}/${source_asset}.sha256" "${release_url}/${source_asset}.sha256" &&
        (cd "${release_assets}" && sha256sum --check "${source_asset}.sha256")

Set the version, source URL, and verified SHA-256 in `meta.yaml`. Set the
build number to zero for a new version.

Before submitting a pull request, test the recipe locally with:

    # first time only
    conda create -n bioconda-test -c conda-forge -c bioconda bioconda-utils

    # each test
    conda activate bioconda-test
    cd bioconda-recipes
    conda build recipes/sharkmer -c conda-forge -c bioconda

Submit the tested recipe for Bioconda review. Record its pull request and
build outcome separately from the GitHub release.
