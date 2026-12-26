# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What is breseq

breseq is a computational pipeline for finding mutations in haploid microbial genomes by comparing short-read sequencing data to a reference sequence. It uses bowtie2 for alignment, samtools for BAM manipulation, and gnuplot for diagnostic plots. The companion tool `gdtools` manipulates Genome Diff (`.gd`) files produced by breseq.

## Build System

breseq uses GNU autotools. **A fresh checkout or worktree has no `configure` script and no
`Makefile` — you MUST run `./bootstrap.sh` then `./configure` before the first `make`, or `make`
fails with "No targets specified and no makefile found".** This bites us repeatedly; do not skip it.

```bash
# REQUIRED first build in any new checkout/worktree (generates configure + Makefile):
./bootstrap.sh                        # regenerates ./configure (also re-run after adding a .cpp source file)
./configure --prefix=$CONDA_PREFIX    # generates Makefile / config.h from configure.ac + *.am

# Normal rebuild (only works AFTER bootstrap + configure have been run once):
make

# Install (rarely wanted — see the warning below):
make install
```

Quick check before building: if `./configure` or `Makefile` is missing (`ls configure Makefile`),
you still need the bootstrap + configure step above.

**`--prefix` is not optional.** It is both where breseq installs *and* where `./configure` looks for
the zlib, miniz and htslib it links against, so it must point at the conda env holding them; it also
becomes the binaries' runtime library search path (`-rpath`), which is what lets a freshly built
`breseq` run without the env activated. A bare `./configure` can appear to work inside an activated
env — conda's compiler-activation scripts export the same paths on their own — but that is precisely
what silently broke CI when conda-forge moved to gcc 15 (`miniz/miniz.h not found at NONE/include`).
Do not rely on it. Note `make install` with this prefix installs into the *shared* conda env, so it
overwrites the `breseq`/`gdtools` every other worktree sees; building and testing in place (`make`,
`make test`) never installs anything.

**Dependencies for building and running tests** (use conda with `dev-environment.yml`):

When working in a worktree, reuse the pre-built conda env in the main repo (`breseq/env`, which is at `../../../env` relative to a worktree). Use `conda run` to invoke commands inside it without activating:
```bash
conda run -p ../../../env ./bootstrap.sh
conda run -p ../../../env sh -c './configure --prefix="$CONDA_PREFIX"'
conda run -p ../../../env make
```
(`conda run -p` sets `CONDA_PREFIX` inside the command it runs, but not in your shell — hence the
`sh -c` wrapper, which keeps the env's absolute path out of the `--prefix` you have to type.)

If that env doesn't exist yet (e.g., fresh clone or working directly in the main repo), create it first as described in `DEVELOPER`:
```bash
conda env create -f dev-environment.yml --prefix=$PWD/env
# then use: conda run -p $PWD/env <command>
```

Runtime dependencies: `bowtie2`, `gnuplot`, optionally `phylip`.

When adding a new `.cpp` source file, re-run `./bootstrap.sh` so autotools picks it up, then
`./configure --prefix=$CONDA_PREFIX && make`.

## Testing

Tests are consistency tests that run breseq/gdtools and compare output `.gd` files against expected results.

```bash
# Run all tests
make test

# Run all tests including long tests
make test-long

# Clean test outputs (always run this between testing cycles to clear stale results)
make clean-tests
```

**CRITICAL — `make test` does NOT re-run tests whose output already exists; it reports STALE results.**
Test runs are gated by per-test done-files (`tests/<name>/test.done`, `test.result`, and Snakemake's
`.snakemake/`). If those are present from a previous run, `make test` skips the test and re-prints its
**cached** PASS/FAIL — it does **not** rebuild `data/annotated.gd` or re-compare it. So after **any**
code change (or `git` operation that changes the binary), running `make test` alone can report "all
passed" even though the affected tests never actually ran against your new build. This has caused real
regressions to be merged. Rules:
- **Always run `make clean-tests` immediately before `make test`** after changing any `src/` file or
  rebuilding — every time, not just "between cycles". For a single test, run
  `./tests/test.sh clean <name>` (or `make clean-tests`) before `./tests/test.sh test <name>`.
  (`./tests/test.sh rebuild <name>` cleans + re-runs on its own; a bare `test` action does not.)
- **Sanity-check the timing.** `tests/print_test_summary.sh` prints a per-test time and an overall
  total. A real full-suite run takes on the order of minutes; if the summary shows a near-zero total
  (e.g. `total time 00:00:01` for 70+ tests), **nothing actually re-ran** — the results are stale.
  Treat a suspiciously fast run as a failed run: `make clean-tests` and run again.
- Do not commit/merge/push based on a `make test` result you did not first force to re-run this way.

**To run a single test, use `tests/test.sh <action> <name>`** — this is the canonical single-test
entry point (streams output live, no Snakemake). **Under `conda run` it must be
`conda run --no-capture-output -p ../../../env ./tests/test.sh ...` with output redirected to a
file**: plain `conda run` buffers the child's output until exit, so breseq's live progress fills the
pipe and the run deadlocks at 0% CPU part-way through (`make test` is unaffected because Snakemake
logs each test to a file). Prefer it over the thin `run.sh`/`rebuild.sh`/
`build.sh` wrappers, which all just dispatch to the same `tests/<name>/testcmd.sh <action>`:

```bash
# Run one test:
./tests/test.sh test lambda_mixed_pop

# Rebuild its expected output after intentional changes (re-runs the test):
./tests/test.sh rebuild lambda_mixed_pop

# Promote a failed run's existing output to be the new expected output (no re-run):
./tests/test.sh build lambda_mixed_pop

# Clean just one test's output:
./tests/test.sh clean lambda_mixed_pop
```

(Use `tests` as the name — e.g. `./tests/test.sh test tests` — to batch every discovered test
serially; `make test` is preferred for the full suite since it runs them in parallel.)

A plain `make`/`make all` writes `tests/test.config` (sets `TESTBINPREFIX`, `BRESEQ_DATA_PATH`) as
part of `all-local`, so running a single test directly (`./tests/test.sh <action> <name>`)
never requires a prior `make test` (but it does require a successful `make` first — see Build System). `make test`/`make test-long` also (re)write it before running
all discovered tests **in parallel** via Snakemake (`tests/Snakefile`), bounded by a total core
budget. The shared test infra (the `do_build`/`do_check`/`do_clean`/... conventions that every
`testcmd.sh` dispatches into) lives in `tests/common.sh`; `Snakefile` only discovers and launches
`testcmd.sh test` for each test, it doesn't change those conventions.

- **Core budget**: control the total number of cores used across all parallel tests with
  `make -j8 test` (auto-detected) or `make test TEST_CORES=16` (explicit override; default: all
  available cores when no `-j` is given). Each test declares how many of those cores *it* uses via
  a `TEST_CORES=N` line near the top of its `testcmd.sh`, set *before* sourcing `common.sh` (see
  `tests/lambda_mixed_pop/testcmd.sh`); tests that don't set it (typically `gdtools`-only tests)
  default to `TEST_CORES=1`. `common.sh` derives `BRESEQ_TEST_THREAD_ARG="-j ${TEST_CORES}"` from
  this, so the same value drives both scheduling and the actual thread count passed to `breseq`.
  **With no budget given, both targets oversubscribe**: `make test` hands Snakemake
  `TEST_OVERSUBSCRIBE` (3) times the machine's cores, because a short breseq run at `-j 4` keeps
  only about 1.5 cores busy (14 s wall, 20 s CPU on lambda) and scheduling by the declared 4 left
  most of the machine idle. That is what brings the short suite to about two minutes on 14 cores.
  `make test-long` uses `TEST_LONG_OVERSUBSCRIBE` (4), which on 14 cores runs all seven long tests
  (`TEST_CORES=7` each) at once; each holds a few GB of memory, so lower it on a machine short of
  RAM. An explicit `-jN` or `TEST_CORES=N` is used as given by both.
- **Adding a case is not adding a run.** Nearly all of the suite's time is breseq pipeline runs
  (the gdtools tests total a few seconds), so before creating a new breseq test, look for an
  existing one whose reads and options the new case can share: a second mutation far enough away
  on the same simulated genome, or another assertion on the same run. Several tests are built this
  way and say so in their `testcmd.sh` (`gene_conversion_1` holds four paralog cases,
  `lambda_pair_distances` the PD and MP controls, `lambda_polymorphism_del_amp` deletions and
  amplifications, `lambda_mixed_pop` the CN and deprecated-flag checks). When one run carries
  several cases, give it a `check.sh` chained after breseq that states what the golden must mean
  for each case, so a rebuild cannot silently drop one. A case needs its own run only when it
  needs different options, a different library, or a frequency the shared mixture cannot give it.
- **Ordering dependent tests**: a test that needs another test's output to exist first (e.g.
  `lambda_mixed_pop_cl_tabulate` reads `data/reference.{bam,fasta,gff3}` generated by
  `lambda_mixed_pop`) declares this with `TEST_DEPENDS=<name>[,<name>...]` next to `TEST_CORES`
  in its `testcmd.sh`. `Snakefile` reads this to add a real dependency edge so the prerequisite
  test finishes successfully first — `common.sh` ignores the variable, and the serial
  `./tests/test.sh <action> tests` runner (and its `run.sh`/`build.sh`/`rebuild.sh` wrappers)
  doesn't need it since their sorted discovery order already happens to run dependencies first.
- **External test data (long tests only)**: a `long`-named test that needs large real-world data
  declares `TEST_DATA=<dataset>[,<dataset>...]` next to `TEST_CORES` in its `testcmd.sh`. Datasets
  are defined in `tests/test_data_manifest.tsv` (`dataset` / `file` / `md5` / `url`, tab-separated)
  and fetched by `tests/fetch_test_data.sh`, which downloads with `curl` to a temp file in the
  destination directory, md5-verifies it, and only then renames it into place — so a failed or
  corrupt download can never leave a plausible-looking file behind. Reference files are used as the
  gzipped `.gbff.gz`/`.fna.gz` that NCBI serves (breseq reads gzipped references transparently), so
  the md5 covers exactly the bytes breseq parses.
  - **A checksum mismatch is a hard failure, never a warning.** It means the remote data drifted, so
    every `expected.gd` built from it is suspect. Recovery: re-query the source for the new md5
    (the manifest header has the exact `curl` commands), update it, `./tests/test.sh rebuild
    <name>`, and *review the resulting diff* — don't just paste in the new checksum.
  - **Cache**: `tests/data/downloads/` (gitignored), or set `BRESEQ_TEST_DATA_DIR` to share one
    cache between worktrees. It lives under `tests/data/` but deliberately outside any test
    directory, because `do_clean` does `rm -Rf <testdir>/data`. Budget roughly 0.5–2 GB per dataset
    *plus* a similar amount of `tests/<name>/data/` output while a long test runs.
  - **`make test` never touches the network.** Long tests aren't discovered without
    `--config long=1`, and `Snakefile` raises a `WorkflowError` if a non-long test declares
    `TEST_DATA`. `Snakefile` parses `TEST_DATA` with the same anchored regex it uses for
    `TEST_CORES`/`TEST_DEPENDS` and makes each dataset a job-graph node, so a dataset shared by
    several long tests downloads once; `common.sh`'s `do_test` runs the same fetch (a stat-only
    no-op when already cached) so `./tests/test.sh test <name>`, which bypasses Snakemake, works too.
  - **Targets**: `make test-data` pre-fetches everything, `make verify-test-data` forces a full
    re-hash of the cache (to detect local corruption — it re-hashes, it does not re-download), and
    `make clean-test-data` deletes it. `make clean-tests` and `make clean` deliberately do **not**
    delete downloads; they only remove `tests/.test_data_stamps/`.
  - When rebuilding a long test's `expected.gd`, do it with `BRESEQ_TEST_DATA_DIR` **unset** so the
    committed file keeps repo-relative paths. (`DIFF_IGNORE` strips `#=COMMAND`/`#=REFSEQ`/
    `#=READSEQ` before comparing, so an absolute path doesn't *break* the test — it just bakes
    someone's home directory into a committed file.) Note `#=MAPPED-BASES`/`#=MAPPED-READS` *are*
    compared, so a bowtie2 version bump fails a long test even with breseq unchanged.
  - `tests/fetch_test_data_1` is an offline self-test of the fetcher (it uses `curl`'s `file://`
    support against small committed files), so the download, checksum-mismatch and failure paths are
    covered by every `make test` run without any network.
  - Beware: test-name matching for "long" is a **substring** check, so a directory named e.g.
    `nonlong_foo` is treated as a long test and skipped by `make test`.
- **Logs**: each test's output is captured to `tests/<test_name>/test.log`; `make clean-tests`
  removes these (along with `test.result`, `test.done`, Snakemake's `.snakemake/` directory, and
  `tests/.test_data_stamps/`). Because the run is parallel, `make test` prints only the summary
  table — the actual error is in that log. **`tests/print_failing_test_logs.sh tests` dumps the log
  of every test whose `test.result` is not `PASS`**, leading with any breseq `FATAL ERROR`/`STACK
  TRACE` banner or `Failed check` diff found anywhere in the file (a plain `tail` often misses them)
  and then the last 300 lines (`$2` or `BRESEQ_TEST_LOG_TAIL` to change that). It reads only
  `test.result`/`test.log`, never re-runs anything, and always exits 0. CI runs it on failure, and
  also attaches every `test.log` as the `test-logs-<os>` artifact — without that, a red run reported
  nothing but `(command exited with non-zero exit code)`, which made a failure that reproduced on
  only one OS undiagnosable.
- **Summary & CI**: after the run, `tests/print_test_summary.sh` prints a PASS/FAIL + timing table
  per test plus an overall total, and exits non-zero if any test failed — `make test`/`make
  test-long` propagate that status, so they're suitable for driving CI (e.g. GitHub Actions).

Test directories prefixed with `_` are skipped. Directories with `long` in their name are only run with `make test-long`.

A test directory whose name ends in `_disabled` is skipped by both `make test` and `make test-long` — it runs *only* when invoked explicitly by name (e.g. `./tests/test.sh test <name>_disabled`, `./tests/test.sh rebuild <name>_disabled`). There is deliberately no `make` target that runs disabled tests in bulk (the serial `all` runners skip them too). Use this to park a temporarily-broken test in the tree without failing CI. `make clean-tests` still cleans disabled dirs' output.

A test directory whose name matches `tests/*-local*/` (e.g. `tests/<name>-local`) is gitignored and understood to be an intentionally untracked, personal/in-progress test — it's still discovered and run normally by `make test`/`make test-long`, since test discovery is filesystem-based (`tests/Snakefile`'s glob over `tests/*/testcmd.sh`, and equivalently `tests/test.sh`) and doesn't care about git tracking status. **The separator is a HYPHEN, not an underscore** — `tests/<name>_local` is tracked like any other directory and will show up as untracked-but-not-ignored in `git status`. The suffixes compose: a `tests/<name>-local_disabled` directory is both untracked (matches `*-local*`) and disabled (ends in `_disabled`), i.e. an uncommitted test that only runs when named explicitly. The matching gitignore patterns for untracked data are `tests/*-local*/` and `tests/data/*-local*/`.

**Creating a new test:**
1. Add data files under `tests/data/` (reuse existing data when possible; don't add large files to git).
2. Create `tests/<test_name>/testcmd.sh` by copying an existing one and editing the `TESTCMD=` and `CURRENT_OUTPUTS`/`EXPECTED_OUTPUTS` lines. If the test runs `breseq` with multiple threads, set `TEST_CORES=N` (matching the `-j` value) before sourcing `common.sh`; otherwise leave it unset (defaults to 1).
3. Run `./tests/<test_name>/testcmd.sh rebuild` to generate `expected.gd`.
4. For a test on large real-world data, name the directory `long_<something>`, add its files to
   `tests/test_data_manifest.tsv` (with checksums taken from the source — see the manifest header),
   and declare `TEST_DATA=<dataset>[,...]` in the `testcmd.sh`. Reference it as
   `${DOWNLOADDIR}/<dataset>/<file>`. It then runs only under `make test-long`.

## Code Architecture

### Two binaries, one library

- `src/breseq/breseq` — the main pipeline binary
- `src/breseq/gdtools` — genome diff manipulation tool
- `src/breseq/libbreseq.la` — static library shared by both

Headers and implementation files both live directly in `src/breseq/`.

Entry points: `breseq_cmdline.cpp` (dispatches breseq subcommands) and `gdtools_cmdline.cpp` (dispatches gdtools subcommands).

### breseq pipeline stages (in order)

The main `breseq` default action runs these stages sequentially, using done-files to skip completed steps on restart:

1. **Read and reference sequence file input** — parse FASTQ/FASTA inputs, convert reference GenBank → FASTA
2. **Read alignment to reference genome** — runs `bowtie2-build` + `bowtie2` (optionally 2-stage: stringent then relaxed)
3. **Preprocessing alignments for candidate junction identification**
4. **Preliminary analysis of coverage distribution** — `coverage_distribution.cpp`
5. **Identifying junction candidates** — `candidate_junctions.cpp`
6. **Re-alignment to junction candidates** — second bowtie2 alignment pass
7. **Resolving best read alignments** — `resolve_alignments.cpp`
8. **Creating BAM files** — samtools sort/index
9. **Tabulating error counts** — `error_count.cpp`
10. **Re-calibrating base error rates** — `error_count.cpp`
11. **Examining read alignment evidence** — `identify_mutations.cpp`
12. **Polymorphism statistics** — `reference_sequence.cpp`
13. **Predicting copy number variation**
14. **Output** — mutation prediction, annotation, HTML report (`output.cpp`)

### Intermediate files and cleanup

Each stage writes a done-file when it completes; on restart, `Settings::do_step()` skips a stage whose
done-file already exists. Large intermediate files (BAMs, per-read sidecars, etc.) are deleted once they
are no longer needed — unless the user passes `-k`/`--keep-intermediates` (`settings.keep_all_intermediates`).

**When you add a new file that only some stages need, register it for cleanup** with
`settings.track_intermediate_file(done_key, file_path)` (`settings.cpp`). The `done_key` is the
**done-file of the last stage that consumes the file** — cleanup happens inside `Settings::done_step(done_key)`,
which deletes every file tracked under that key (respecting `keep_all_intermediates`). A file may be
*written* during an earlier stage than the one it is keyed to; e.g. the candidate-junction split BAMs
(`#.split.bam`) and their paired-mapping sidecars (`#.split_pair_positions.csv`) are written during
preprocessing (stage 3) but keyed to `candidate_junction_done_file_name` because stage 5
(`identify_candidate_junctions`) is the last consumer. The tracking map is serialized into the done-file
and restored on restart, so cleanup still happens even when the producing stage was skipped. Match this
pattern (same `done_key`, same `do_preprocess`/gating guards) whenever you emit a companion file next to
an existing tracked one, so it shares that file's lifecycle instead of leaking.

**Re-running a single pipeline stage for verification** — the trick of "delete a stage's done-file and
re-run breseq so only that stage re-executes" **only works if the original run used `-k`/`--keep-intermediates`**.
Without `-k`, the intermediate files that stage *consumes* have already been deleted by cleanup, so the
re-run crashes (e.g. "Could not open file for reading ..."). Normal test runs (`make test`,
`tests/test.sh`) do **not** pass `-k`, so their output dirs can't be poked this way. To iterate on, say,
the Output/HTML stage: run breseq once with `-k` into a scratch `-o` dir, then (with intermediates kept)
edit an intermediate `.gd` and remove just that stage's done-file to re-render. The last-stage
`data/annotated.gd` may linger even without `-k`, but the upstream files the stage needs will not.

**Also remove the top-level `output/output.done`.** Before any per-stage `do_step` check, breseq
short-circuits the *entire* pipeline if `settings.output_done_file_name` (`output/output.done`) exists
(`breseq_cmdline.cpp` ~line 1437: prints only "ALREADY COMPLETE Output" and returns). So deleting a
mid-pipeline stage's done-file alone does nothing — the run exits immediately. To re-run e.g. stage 08,
remove **both** `output/output.done` and `08_mutation_identification/mutation_identification.done`;
breseq then reports "ALREADY COMPLETE" for stages 01–07 (cached) and re-runs 08 onward.

**Delete only the `*.done` file, never the whole stage directory.** Do NOT `rm -rf` a numbered stage
directory (`0*_.../`) to "reset" a step: some output artifacts are produced once by an early stage and
are not regenerated when a *later* stage re-runs — e.g. the paired-mapping-distance plot
(`evidence/#.pair_distance.svg`) is drawn only in stage 3, so deleting its directory (or the whole
`evidence/` dir) leaves the Output step unable to recreate it, and the `summary.html` link silently
drops. Deleting only the done-file preserves the on-disk intermediates that skipped-but-upstream stages
already wrote.

### Genome Diff (`.gd`) format

The central data structure is `cGenomeDiff` (`genome_diff.h`/`genome_diff.cpp`) containing a list of `cDiffEntry` objects (`genome_diff_entry.h`/`genome_diff_entry.cpp`).

`cDiffEntry` is a string→string map. Entries are tab-delimited in files; columns after the fixed positional fields are `key=value` pairs.

Mutation types (enum `gd_entry_type`): `SNP`, `SUB`, `DEL`, `INS`, `MOB`, `AMP`, `INV`, `CON`, `INT`

Evidence types: `RA` (read alignment), `MC` (missing coverage), `JC` (new junction), `CN` (copy
number), `UN` (unknown), `SC` (soft clipping), `DP` (discordant pair), `MP` (missing pair),
`PD` (pair distance), `LN` (read linkage between RA columns)

`LN` is produced in polymorphism mode by default, and in consensus mode only under `--realign all`
(`--no-linkage` turns it off in either). RA is called one pileup
column at a time, so the predictor refuses to join two *polymorphic* RA columns into one
INS/DEL/SUB (`mutation_predictor.cpp`, `predictRAtoSNPorDELorINSorSUB`) on its own. A `contiguous=1`
LN whose columns all survived as RAs takes those columns over: every haplotype it calls
(`haplotype_predictions`, decided in `write_haplotype_calls` with the same rule as an RA column:
the UPPER frequency bound against the consensus cutoff in polymorphism mode, the LOWER bound in
consensus mode, where only a `consensus` haplotype counts as called and becomes a mutation)
becomes one mutation at that haplotype's fitted frequency, so an A-only lineage and an AC lineage
at one site come out as `INS A` and `INS AC` (flat), never as `INS A` at the summed frequency plus a
nested `INS C` at insert position 2. A `--user-evidence-gd` column is still reported on its own as
well; a haplotype identical to it is not emitted twice. `identify_mutations_pileup` tags every per-read observation with a read
ordinal (assigned at the read's leftmost column, keyed by the htslib record pointer) and keeps each
candidate column's observations until the pileup is a read length past it. **An LN names its
columns by coordinate, never by RA id**: `merge_preserving_duplicates` reassigns every id when the
per-stage evidence files are merged, and `reassign_unique_ids` clears the evidence list of every
non-mutation entry, so an evidence-to-evidence id reference cannot survive the Output stage.

After the pileup, `refine_by_local_realignment` re-scores the reads spanning every linked run and
every polymorphic indel column (every RA column under `--realign all`; nothing under `--realign
none`, the replacement for the deprecated `--no-local-realignment`) against the candidate haplotype
*sequences* (a banded alignment whose emission terms are error-table probabilities, stored
band-only; a read base below `--base-quality-cutoff` is scored as an N, as the column caller skips
it, or a quality-2 tail votes for whatever it spells) and refits the frequency (`realigned=1`,
`pileup_frequency=` keeps the column value; a
single column also gets its major/minor base swapped when the variant overtakes the reference,
without which consensus mode would delete it). It runs in stage 08, not Output, because it needs
the error table whose directory is deleted at the end of the run. **Candidates within
`--linkage-realignment-cluster-distance` (20 bp) are refined together against the cross product of
their haplotypes.** Scored alone, a run's window carries its neighbor's indel as reference and the
reads that have that indel pay for it least against whichever haplotype changes the length the same
way: in `tests/lambda_polymorphism` the 12% T→CA next to the 81% homopolymer A insertion came back at
98% that way. A cluster is capped at 8 members, and when the cross product is cut to 16 joint
haplotypes the all-reference and all-variant tuples are kept first (by index sum alone a five-SNP
clone cluster would lose its true haplotype to the pairs). A fetched read must cover the cluster's
columns untrimmed, plus the base after an inserted column, and nothing more: requiring a base
beyond a SNP on each side dropped three quarters of the reference reads at one 36-bp-library site,
because their right trim covered that base. The two sides of a read split across a junction
(`-M1`/`-M2`, `XJ` tag) are fetched like any read but **pinned at the junction edge**: the edge
breseq wrote with a trim of 0 must start after / end at the haplotype index the breakpoint maps
to (`hap_after`/`hap_at` from `candidate_haplotype_sequence`), so the DP cannot slide or extend a
piece across the breakpoint, while its outer end stays free. Excluding them, as before, starved
every column within a read length of a junction of half its reads. Clusters are fetched serially (one BAM
handle) and scored in parallel on `Settings::pool`, in batches; a cluster's job writes only its own
entries, so results are the same at any `-j`. The step prints its wall time to stderr. Set
`BRESEQ_REALIGN_DEBUG=<first position>` to dump per-read scores for one cluster (this also forces
inline scoring so the dump stays ordered).

`CN`, `DP`, `MP` and `PD` are predicted by **default**; turn each off with
`--no-copy-number-prediction`, `--no-discordant-pair-prediction`, `--no-missing-pair-prediction`,
`--no-pair-distance-prediction`. The old `--predict-*` opt-in flags for these four are DEPRECATED:
still parsed so existing command lines keep working, hidden from help, and inert apart from making a
missing CNery fatal rather than a warning. `SC` remains opt-in via `--predict-soft-clipping`, and
deliberately so: that flag also lowers `--require-match-fraction` from 0.9 to 0.5, which changes
which alignments are accepted genome-wide. Making SC default would have made 0.5 the default too, and
that silently loses real calls -- it drops a 330-bp large substitution in `tests/bull_2` by filling
the substituted region with partial alignments so it no longer reads as missing coverage.
The three pair-based types divide the space by
what is anomalous about a read pair: `DP` fires on pairs that are individually discordant (wrong
orientation, distance past the cutoff, **or mates on two different reference sequences**), `MP` on
reads whose mate did not map anywhere, and `PD` on pairs that are individually unremarkable but
collectively shifted in mapping distance — the deletions and insertions of a few hundred bases the
other two cannot see. Where a PD and a DP describe the same breakpoint the DP is removed, since PD
uses the whole pair population where DP uses only its tail.

`DP` is the only one of the three that is two-sided across sequences: its two sides carry independent
`side_1_seq_id` / `side_2_seq_id`, so a plasmid integration or a translocation between two contigs is
a single DP item. A cross-sequence pair has no within-sequence orientation — `mark_pair_info` writes
`XP:Z:NA` and `TLEN 0` for it — so the DP sliding-window detector gives it an orientation slot of
its own (`kDPnOrientations`, `identify_mutations.h`) rather than one of FR/RF/FF/EV. Do **not** try to
synthesize a letter pair for it by ordering the two mates by reference target id: that would make the
bin depend on the order the `-r` files were given on the command line. `PD` and `MP` are
single-sequence by construction (PD's statistic *is* the insert distribution, which is undefined
across sequences; MP's mate has no alignment at all), and `pd_evidence`/`identify_mutations` gate them
on `mate_reference_target_id() == reference_target_id()` accordingly.

**Pair orientation is computed in mate order, and read geometry comes from strand + mate number.**
`read_pair_orientation()` (`alignment.h`) is the one definition: `FR`/`RF` for opposite-strand pairs
as always, and for same-strand pairs `FF` (mate 1 upstream along the shared strand) or `EV`
(everted, mate 2 upstream — the tandem-duplication signature in a same-strand library). Two strand
letters cannot tell those apart, which is why the mates must be passed in order. A minority
arrangement whose mate order is meaningless in the library is folded when recorded
(`read_pair_orientation_as_recorded`: `EV`→`FF` in an FR/RF library, `RF`→`FR` in a same-strand one)
so that one inversion breakpoint's pairs do not split across two DP slots. DP, MP and PD then ask
`pair_geometry::faces_right(reversed, is_read2)` — which side a read's mate, and any breakpoint the
pair reaches across, lies on — instead of reading direction off strand alone; `BAM_FREAD2` is stamped
on every record of a paired read group, and a mate's number is the complement of the read's. The DP
and MP candidate files record a region's *facing* (`>`/`<`), not its strand. All three types
therefore work on FR, RF and FF libraries. The synthetic pairs `--long-read-pair-distance` cuts from
long reads are **FF** (both pieces keep the long read's strand, mate 1 upstream — the arrangement
they really have); making them FR by reverse-complementing mate 2 was tried first and is lossless for
the pairs themselves, but it inflated RA evidence two- to threefold and perturbed junction calls,
whereas native FF reproduces the unpaired baseline's RA count and accepted junctions exactly.

Note also that `DP` is deliberately absent from `MutationPredictor::ignore_evidence_near_contig_ends`,
which marks RA/MC/JC/SC (and, via their own equivalents, PD/MP) at a contig end. Those types are
ignored there because a sequence end is where their statistic stops being measurable; DP has no such
artifact, and a cross-sequence DP sits at two contig ends *by construction*. Adding DP to that rule
would silently discard every translocation call.

**DP's background has a second null for the library's own insert-size tail** (`dp_insert_tail_null`,
`dp_evidence.cpp`). A pair in the library orientation, on one sequence, whose fragment is merely
longer than the cutoff is discordant, and its mate is always one insert length away. Such pairs can
fake only a deletion-type DP (left side facing right, right side facing left, both regions in the
majority orientation), and a heavy-tailed library has thousands of them. In such a library (a 2x300
MiSeq run with a median insert under 200 and thousands of pairs past the cutoff), chance clusters of
3-4 tail pairs became accepted deletion-type DPs of 75-360 bp, with no coverage change or split read,
each scored `background_e_value` ~1e-11. The edge-weight background fit could not catch them. The
candidate regions are already seeded with `--discordant-pair-seed` (3) reads, so the spectrum had no
weight-1 or weight-2 edges, and the fit fell to its uniform-placement floor, N·(w/G)², which assumes a
chance pair's mates land independently anywhere in the genome.

The second null is a closed form that counts each chance cluster once, at its leftmost pair. For tail
pair i, the others that could join it are the n_i tail pairs on that sequence whose insert is within
w (the seeder window, median + 2.42·MAD) of its own. Each lands in i's window with chance w/L, so the
number that join is Poisson with mean μ_i = n_i·w/L, and

  E(k | D) = Σ over pairs i with |insert_i − D| ≤ w of P(Poisson(μ_i) ≥ k−1)

is the expected number of chance clusters of k or more pairs at fragment size D, the item's seed
median insert. It agreed with randomized placements of the same tail pairs to within about 20%.
- **Repeats:** a read that maps equally well to several copies of a repeat is written at every copy
  (X1 > 1), so each copy carries all the copies' tail pairs, while the null counts each pair once.
  An item's μ_i are therefore multiplied by its redundancy r, the median over its seed pairs of the
  larger mate X1. Without that, a chance cluster in a 4-copy repeat on a multicopy plasmid looks
  thousands of times less likely than it is.
- **Self-inclusion:** a real event's own discordant pairs are tail pairs too, so they sit in its own
  null. This is conservative and matters only for a real event with very few pairs on a small
  sequence. In the short suite it raised the reported e-value of 9 DP items without changing any outcome.
- **How it is applied:** a deletion-type item whose E exceeds `--discordant-pair-background-e-value-cutoff` is
  rejected `DISCORDANT_PAIR_SUPPORT`, and its `background_e_value` is the larger of the two nulls.
- **What it leaves alone:** every other class keeps the fitted background.
- **Why it is size-specific:** a real event whose implied insert lies beyond the tail is not judged
  against the density near the cutoff.
- **The cost:** a real deletion with only a few pairs, inside the dense part of the tail, is rejected.
  In consensus mode such a deletion is still called from MC/JC.

Two things limit where it matters:
- **The tail beyond the cutoff is capped.** When the tail is evenly spread, the cutoff estimator
  (`coverage_distribution.cpp`, HEAVY-TAILED LIBRARIES) moves the cutoff out until only 0.1% of pairs
  lie beyond it, so chance clusters need very deep coverage to be common.
- **The skew test usually rejects them first.** It does so wherever concordant pairs can span a
  breakpoint, so chance clusters survive it only in a library whose mates overlap
  (`expected_concordant_count` ≪ `--discordant-pair-minimum-crossing`), like the short-insert 2x300
  library above.

`tests/dp_insert_tail_background` reproduces that regime on a 12-kb reference. It has fewer than 20
pair-distance regions, so the cutoff stays put. A denser tail there gives the edge-weight fit its
weight-1 and weight-2 edges, and the floor then rises past every chance cluster on its own.

**The tail null is asked about the cluster it models** (`dp_largest_tail_cluster`). E(k | D) counts
chance clusters whose fragment starts lie within w of the leftmost pair's and whose lengths lie within
w of its length. The pairs gathered at a placed breakpoint can spread wider than that, so k is the
largest such cluster among the item's distinct pairs, not all of them.

**A supporting pair must not run through its own breakpoint** (`kDPInnerEdgeSlack`,
`dp_classify_side_read`). Each read of a discordant pair must end within 10 bp of its side's placed
breakpoint. Before this rule, only the two reads' inner gaps were checked, as a sum, so a large gap on
one side hid a read on the other that ran contiguously hundreds of bases past its breakpoint.
- **Why such a read is not support:** its molecule continues through the breakpoint as in the
  reference. A read of a real event that reaches a breakpoint is split there, not contiguous.
- **Where it mattered:** in a multi-library run, one library's ordinary long fragments (past its own,
  shorter cutoff) made a 5-pair deletion-type DP whose reads ran straight through the "deleted"
  interval. Elsewhere, such pairs usually belong to a different breakpoint nearby: one read runs
  through this one and the mate lies well past the other.
- **Slack:** the 10 bp absorb chance matches across the breakpoint's two sides.
- **Effect on the suites:** no mutation call changed. Accepted DPs lost a pair or a few, one DP in
  `jc_is_copy_merge_*` with no call resting on it fell below the support cutoff, and some rejected DPs
  were placed a few hundred bases differently, since placement uses the same classifier.

**Concordant rescue of pairs between near-identical copies** (`rescue_concordant_pair`,
`resolve_alignments.cpp`; `--pair-rescue-max-log10-likelihood-loss`, default 3,
`--pair-rescue-max-extra-edits`, default 3). `classify_pair` only sees each mate's BEST-score
alignments, because `eligible_read_alignments` prunes the rest first. So overlapping mates on two
repeat copies that differ at one base -- one mate with a good call for copy A, the other with a
low-quality call for copy B, usually near its 3' end -- each placed uniquely on a different copy and
became a discordant pair, and enough of them made DPs that long reads showed were not there. When no
best-score combination is concordant, near-best alignments (kept only for this,
`MateResolution::near_best_reference_alignments`) are searched for a concordant combination whose
summed `alignment_log10_likelihood` loss over the two mates is within the limit; a mismatch costs
log10(3(1-e)/e) for its base quality (about 1 at q7, 2.5 at q20, 4 at q35). Rescued pairs get the X4
ambiguous-placement stamp, and stage 07 prints how many there were. The limit is a log10 prior-odds
bound and does NOT scale with read length: bases that read the same on both copies, errors included,
cancel out of the ratio. 3 was chosen on data, and the reason not to raise it is specific: 3 cleared
those spurious DPs (1.5 cleared half) with no call changed in any test, but at 5 and
8 `tests/long_ltee_ara_p3_30k_pe150` gained gene conversions the curated LTEE genome diff does not have
(CON 1421875/233, CON 3903379/314, CON 3903693/923; at 8 the curated single SNP 3903294 became a
1,361-bp CON). Above 3 the rescue starts overruling confident paralog-specific calls, which pulls reads
onto the wrong copy, and the gene-conversion predictor reads their donor alleles as a conversion.
So there is a second, larger limit for COUNTING (`--pair-ambiguity-max-log10-likelihood-loss`,
default 8, with `--pair-ambiguity-max-extra-edits`, default 6): a pair whose concordant alternative
costs more than the rescue limit but no more than this one is left where it is -- nothing moves, so
RA, coverage, JC and MC are untouched -- but is stamped `X4:i:2` (`concordant_alternative_placement`)
and neither DP (seeding, side classification, pair gathering) nor PD (which skips any non-zero X4)
counts it. On the same clone this removed six accepted DPs, each joining copies of a repeat or
paralog (IS, rRNA-operon and prophage regions) and none matched by the curated genome diff, with
every mutation call unchanged. The cost,
accepted knowingly: an event between two DIVERGED repeat copies puts its real pairs inside the
counting margin too, so they stop counting -- `tests/long_ltee_ara_m1_40k_pe36` loses the 46-pair DP
behind its 23,293-bp DEL at 2031703 and `long_ltee_ara_p3_30k_pe150` the two DPs behind CON 1604567
(now reported as SNP 1604632 marked as a possible gene conversion).
Both calls stand on their MC/JC/RA evidence, but a call that rested on such a DP alone would be lost.

**Pair handling is linear, so pairs across a circular origin are lost — FUTURE WORK.** Nothing in
`compute_orientation_and_distance`, `classify_pair` or `mark_pair_info` (`resolve_alignments.cpp`),
PD's gap model (`pd_evidence.cpp`, `identify_mutations.cpp` seed ring) or the stage-3 fit
(`best_pair_orientation_and_distance`, `candidate_junctions.cpp`) knows a sequence is circular. A pair
whose mate CROSSES the origin is junction-best on the origin junction and is never classified (the
paired loop's `else` branch; its `-M1`/`-M2` pieces are written later with no pair fields), and a pair
whose mates STRADDLE it is measured as RF about a sequence length apart. Both are the long fragments
covering a position near the origin, so within one maximum fragment length of it the surviving pairs
look short and PD saw a size shift with no event (on a small, deeply covered plasmid, a -170 bp PD
a few hundred bases from the end). `tests/pd_circular_origin` covers it. For now a PD within `distance_cutoff` of a circular origin is
`ignore=CIRCULAR_CHROMOSOME`, like the origin's JC, DP and MC. A real fix would make those functions
wrap-aware on circular sequences (including the concordant-crossing accumulator, whose gap would
otherwise cover the whole interior), hold an origin-crossing pair until its junction resolves so the
near `-M` piece can carry the pair fields (`write_moved_alignment`; the mate is otherwise already
written by then), and let PD represent a gap that wraps the origin.

**PD next to a repeat is scored against a censored null** (`pd_censoring`, `pd_evidence.cpp`). PD reads
only pairs whose mates were each placed once (no `X1 > 1`, no `X4`). Next to a repeat, a pair with a mate
inside it is not among them, and for a point near the repeat those are the LONG fragments, the ones whose
far mate reaches into the copy. The pairs left look short, and the genome-wide null g(d) reads that as an
insertion.
- **The case:** an accepted −226 bp PD about 230 bp past a 4-copy IS segment, with no change in long
  reads. Its uniquely placed covering pairs averaged about 120 bp shorter than at an ordinary site,
  while the pairs set aside (`X4:i:1`) were longer than average. `tests/pd_repeat_censoring` builds
  the same situation synthetically.
- **The correction:**
  - **Observability:** PD tallies, per position in a candidate's window and per mate role (`pair_geometry::faces_right`), the reads starting there and how many were placed once. A read was placed once when `X1 = 1` and its own placement count `X3` is not above 1.
  - **The factor:** c(d) is the fraction of distance-d pairs covering the column whose two mate positions are both observable.
  - **What it changes:** a candidate where at least `kPDCensoringMinMass` (1%) of the null's covering mass is censored has its score taken from the seed z minus (z under g − z under g·c), recomputed from the same covering pairs. Its size, frequency and counts use the censored likelihood, which also renormalizes the event's density.
  - **What it leaves alone:** every other candidate keeps the exact old path.
- **Why `X3` exists:** `X3` is set by `mark_pair_info` only on the mate that itself had several placements. `X4` is pair-level, stamped on both mates, so near that IS 109 reads starting in unique sequence carried it because of their partner.
- **Correction, not an ignore rule:** PD already ignores a sequence end and a circular origin outright, but ignoring near repeats would also hide real indels next to IS elements. In `tests/pd_repeat_censoring`, a 250-bp deletion 200 bp past a repeat copy is still accepted.
- **What remains:**
  - **The site is corrected, not neutralized.** The corrected z there was −5.8 against −7.4 uncorrected, enough to reject the PD (score 0.1) but not zero. Part of the remainder is a dip in read starts just past the IS end that no placement explains: those reads are absent, not unplaceable, and counting absence as censoring would also count a real deletion's zero-coverage span.
  - **The seed still sees the biased z.** The pileup's seed (`identify_mutations.cpp`) is unchanged, so such sites still seed regions and are corrected only when scored.
  - **Not for synthetic long-read pairs.** `--pair-distance-no-censoring-correction` (expert) turns the correction off for comparison.

`MP` counts only reads whose mate produced **no alignment at all** — not merely reads flagged
`BAM_FMUNMAP`, which also covers mates the aligner placed and breseq then rejected on
`--require-match-fraction` (see `kBreseqMateNeverAlignedBAMTag`). `SC`, `MP` and `PD` are each
decided by a genome-wide `score` (`--soft-clipping-score-cutoff`, `--missing-pair-score-cutoff`,
`--pair-distance-score-cutoff`, all defaulting to 3) computed against a null **fitted to the run**,
not against a fixed cutoff; each reports that null in a gates table in `summary.html`. A fixed
frequency cutoff cannot substitute: it implicitly assumes a zero background, which holds in a
simulation and in nothing else.

A never-aligned mate whose sequence is a **sequencing artifact** is not counted for MP either
(`unaligned_mate_is_sequencing_artifact`, `resolve_alignments.cpp`; such reads are stamped `X9:i:2`
instead of `X9:i:1`, and `mate_never_aligned()` accepts only 1). On two-colour Illumina a read that
runs into a long homopolymer or a strong hairpin fails for the rest of its length -- into poly-G from
dark cycles, often called at HIGH quality, or into a low-quality tail of G/T/A/C runs -- aligns
nowhere, and its mapped mates made MPs with no insertion present (at a 12-bp C run the failed mates
were 55-100% G; at a 20-bp-stem hairpin, 21-49% of their bases were in runs of 5 or more).
`tests/mp_sequencing_artifact_mates` covers it. A mate is an artifact when one base is at least
`--missing-pair-maximum-mate-base-fraction` (0.55) of it or bases in homopolymer runs of 5 or more
are at least `--missing-pair-maximum-mate-run-fraction` (0.20). There is no quality term, because
poly-G is called confidently. Calibrated on 200,000 aligned reads each of a 24%-, ~55%- and 70%-GC
genome: only the AT-rich one has real reads past either cut (about 3% and 1.4%). Since only mates
that aligned nowhere are tested, a false flag costs a genuine novel insertion's MP that share of its
supporting reads, while a missed artifact keeps a false MP -- hence the sensitive cuts. The count set
aside is a row of the MP gates table.

For `SC` the score is not what does most of the work on real data — the **strand** test is
(`--soft-clipping-fisher-strand-p-value-cutoff`, reject `FISHER_STRAND`). The dominant SC false
positive is a dark-cycle poly-G read tail, which is always the read's 3' end and therefore appears
on exactly one strand for a given clip direction, whereas reads clipped at a real breakpoint come
from both. Measured over 29 LTEE clones, 95% of accepted SC calls had every clipped read on one
strand. The tail-consensus test cannot see this at all, because poly-G tails agree with each other
perfectly; the companion `LOW_COMPLEXITY_TAIL` gate
(`--soft-clipping-maximum-tail-homopolymer-fraction`) catches the low-count positions where the
strand test has no power. The SC gates table in `summary.html` reports what fraction of the run's
clip events were one-strand — a value near 100% means the run's clipping is artifact, and it is the
first thing to check when a library predicts implausibly many SC items.

`JC` has a base-quality test, reject reason `LOW_QUALITY_SIDE`. A read that skipped a hairpin during
sequencing picks up again on the far side, so it splits into a clean-looking junction, but the bases
after the jump are called at low quality. Such a read has a **low-quality side**
(`junction_read_has_low_quality_side`, `alignment.h`): the mean base quality on one side of the
breakpoint is under `--junction-side-quality-cutoff` (15) and at least 10 below the other side, over
at least a quarter of the read (up to 20 bases). **Read by read this cannot be told from an ordinary
read whose quality collapsed part-way through**, which old Illumina libraries produce in a few
percent of reads — a cycle-matched expectation, the position of the drop relative to the
breakpoint and a local step at the breakpoint were all measured and none separates them. What
differs is the rate. So `resolve_alignments` applies the same predicate to the first 500,000 reads
of each converted read file at every cut position (`build_low_quality_side_background`), sums that
rate over a junction's own reads to get an expected count, and rejects the junction when the
observed count is improbably high (one-sided binomial,
`--junction-low-quality-side-p-value-cutoff`, 0.001; 0 turns the whole thing off). The rate is
floored at 1% so one flagged read can never reject a junction. A JC line carries
`low_quality_side_read_count` and `low_quality_side_expected_read_count` only when the first is
non-zero. Flagged reads still count toward the junction's frequency; the test is all-or-nothing per
junction. Two kinds of read also **do not seed candidate junctions** (`candidate_junctions.cpp`): one
with a low-quality side, and one whose far piece has no base above `--base-quality-cutoff` at all
(the yellow tail in the alignment view — such a read was never counted for a junction, but could
propose one). The seeding exclusion is per read with no background, so it is stricter than the
junction test: in `tests/long_ltee_ara_m3_38k_se36` it removes eight one-stranded unassigned
junctions of which the junction test alone would reject four. It also un-hides real calls: a
spurious competing candidate had been making one side of a good junction look redundant in
`tests/long_ltee_ara_m1_40k_pe36`, and without it `DEL 547700 8224` is predicted. In the read
alignment view of a junction, flagged reads have a magenta name (`.LQ`).

**The origin junction of every circular sequence is always a candidate** (`candidate_junctions.cpp`,
after the user-junction step). A junction is otherwise seeded only from split alignments. A read is
not split when one alignment already covers nearly all of it, and bowtie2's end-to-end first stage
makes no split alignments for any read it can place. So reads across an origin that resemble
something elsewhere were placed there with a few mismatches, and the origin junction was never
proposed. The results were:
- MCs at both ends, when no candidate was proposed at all.
- DPs from the misplaced reads' mates, for example when one copy of a near-identical inverted repeat
  crosses the origin.
- A wrong junction at the origin, made from the few error-carrying reads that did split, which then
  became a spurious SUB there.

A candidate with exactly the origin junction's sequence (or its reverse complement) is the same
junction on another copy of what flanks the origin, for example on an identical inverted rRNA
operon elsewhere. It is converted into the origin junction rather than left to compete with it.
In the short suite this moved evidence only, in the two `tmv_plasmid_circular_deletion_*` tests,
where the true junction is not the exact join.

**A small mutation on a circular origin gets its frequency from the exact origin junction**
(`assign_origin_junction_frequencies`, `resolve_alignments.cpp`). A base change, insertion or small
deletion at the first or last bases of a circular sequence is a junction that joins the two ends
without being flush to both, or that carries unique read sequence (`predictJCtoINSorSUBorDEL`).
- **Why it had no frequency:** a JC's frequency compares its reads with the reference reads at its
  two sides. Here the reads without the mutation cross the origin too, so they are at neither side:
  they are on the exact origin junction. The junction came out `frequency=NA`,
  `prediction=unknown`, and the predictor lets `unknown` through.
- **What went wrong:** a base that is mixed in the sample at position 1 of a high-copy plasmid
  became a consensus SUB. Applied to the reference, it came back as the opposite SUB.
- **The rule:** all such junctions on one sequence, with that sequence's exact origin junction, are
  the alleles at the origin. A junction's frequency is its reads per register over the sum for the
  set, and its bounds use the set's summed effective depth. Only a junction whose frequency is NA
  is given one, and a rejected one is left alone. With no exact origin junction (every read has the
  mutation) the frequency is 1 and the call is unchanged.
- **The test:** the second sequence of `tests/tied_origin_copy`.
- **What remains:** the evenness test still expects each junction to have the whole sequence's read
  starts. At ordinary depth a half-and-half mixture at the origin gives each of the two junctions
  half of them, both are rejected `COVERAGE_EVENNESS_SKEW`, and the ends show as unknown coverage
  with a DP across the origin. It only works out when depth saturates the registers, as on a
  high-copy plasmid, which is why the test's sequence is at about 1200x.

**Reads that TIE a junction with another place in the reference** (`resolve_alignments.cpp`).

**How routing treats a tie.** A read is routed to a junction only when its best junction alignment
scores strictly better than its best reference alignment (`mapping_quality_difference > 0`). A tie
goes to the reference, and its junction alignments are dropped. That is right for most ties, but not
where the sequence across a junction also occurs elsewhere in the genome, for example an inverted
copy of the region around a circular origin.
- **What goes wrong without handling:** most reads across the junction tie with the copy, so the
  junction keeps only the reads that reach past the copy's extent. Those all start in a narrow band,
  so the evenness test rejects the junction as skewed.
- **The knock-on effects:** the sequence ends then lose coverage (MCs), and the copy shows inflated
  "unique" coverage.
- **Test:** `tests/tied_origin_copy` builds this case synthetically and checks the result.

Three pieces handle it.
- **The expectation (`JunctionTiedRegisters`).** A register (a read start on the junction sequence)
  is TIED when its read-length window occurs exactly, on either strand, anywhere in the reference.
  The check uses the shared k-mer index in `kmer_index.h`, with the reference not wrapped at an
  origin, because bowtie2 cannot place a read across one either.
  - No read can be routed to a tied register except through its mate (below). So the share of tied
    registers matching the share of tied reads left ambiguous is taken out of `max_pos_hash_score`
    (the evenness test) and out of `junction_possible_overlap_registers` (frequency).
  - The JC carries `junction_tied_registers`, `junction_tied_reads_resolved` and
    `junction_tied_reads_ambiguous`.
- **Mates settle ties (`settle_tied_mate`), during routing.** Only ties ELSEWHERE count: a junction
  alignment whose projection onto either side lands on the read's own reference alignment is a
  continuation tie, one place seen twice, and is left alone. For a tie elsewhere, the partner
  decides:
  - concordant only with the junction's projected placement: the read is routed to the junction and
    counted there (`pair_resolved_tie`);
  - concordant only with the reference placement: it stays at the reference;
  - otherwise it is ambiguous.

  Unpaired reads are always ambiguous. Pairs settle most ties when the mate lies beyond the shared
  stretch, which the synthetic pairs cut from long reads usually do.
- **Ambiguous ties wait for the verdict (`HeldTiedRead`).** An ambiguous tied read is not written
  during streaming. Once every junction has been judged it is written with X1 increased by the
  number of its tied junctions that were ACCEPTED, as a second reference copy would be. A read whose
  tied junctions were all rejected is written unchanged.

**FUTURE WORK: bias-correct what a junction is expected to have.** The `COVERAGE_EVENNESS_SKEW`
p-value (`PosHashProbabilityTable`, `resolve_alignments.cpp`) and a JC's `frequency` both compare
the junction's reads against genome-wide expectations: the per-position read-start chance and the
coverage distribution of the whole sequence, and its two sides' read counts. Neither is corrected
for the sequence-dependent coverage biases CNery already models -- GC content and the origin-to-
terminus (ori-ter) gradient -- so a junction in a low-coverage context is judged against too high
an expectation. Seen in a 2x300 MiSeq library: a real tandem-duplication junction in a G-rich
context had 33 reads at 31 distinct registers (no skew at all) and failed the consensus-mode test,
while the same k-mer count gave 83 and 123 reads at its two edges -- a 1.5x swing between two
sequences that should be equally covered. Correcting both the null and the frequency for local GC/ori-ter bias,
from CNery's fitted curves, is the likely fix, but it reaches every junction call and every JC
golden, so it needs its own measured pass across the suites and real datasets.

**FUTURE WORK: report high-quality polymorphisms in consensus mode.** Consensus mode calls a
mutation only from consensus-level evidence. A JC is `prediction=consensus` only when its fitted
frequency reaches `--consensus-frequency-cutoff` (0.80), and `predictJCplusJCtoMOB` needs BOTH
junctions to be consensus. So a well-supported polymorphic event never becomes a mutation there,
and nothing ties its pieces together. The case seen:
- **What happens:** an IS copy inserted in ~40% of cells shows up only as two unrelated rows in
  "Unassigned new junction evidence". Its two JCs run from one unique site, 3 bp apart for the
  target-site duplication, to the two ends of an existing IS copy, with that side redundant.
- **The proposal:** keep consensus mode's output clonal, with no polymorphic mutation in
  `output.gd`. When polymorphism-level evidence passes every test a mutation predictor applies (for
  a MOB: the pairing, the side geometry, the frequency floor), tag it on the evidence instead: for
  example, a field on both JCs naming the element and the site, shown as one row such as "possible
  polymorphic IS insertion, ~40%". The same could apply to other predictors (DEL from MC+JC, AMP,
  INV).
- **Until then:** use `-p` for samples that are not clonal.

**Where an INS or DEL is put, and `no_normalize`** (`normalize_and_annotate_tandem_repeat_mutations`,
`mutation_predictor.cpp`; `cGenomeDiff::normalize_mutations`). An indel goes to its rightmost
equivalent position, in the pipeline (consensus and `-p`) and in `gdtools NORMALIZE`, so that one
indel written several ways is one mutation. MutInt follows the same rules (its
`mutint_import/allele.py`); keep the two in step.
- **`no_normalize=1`** keeps a mutation exactly as it is written, through every step. It is how a
  curator keeps the same indel separate when it happened twice in a phylogeny.
  - It is not part of a mutation's identity (`cDiffEntry::compare` does not look at it). When UNION,
    COMPARE or INTERSECT combine equal mutations, the result is marked if either was
    (`keep_no_normalize`), so the order of the files does not matter.
  - The set commands match on the position as written. Files have to be run through NORMALIZE first.
  - In VCF it is INFO `NO_NORMALIZE=<Genome Diff position>`, the key MutInt uses. Reading it back
    moves the indel to that position, which needs `-r` when the line has it somewhere else.
- **It stops at the next mutation in the same file.** MutInt does not: it uses the reference alone,
  so that an allele has one position in every sample. The difference is deliberate.
- **Polymorphic mutations follow stricter rules** (`shift_right_before`), in `-p` and for any mutation
  with a frequency that is not 0 or 1: they can be alternatives instead of changes to one genome.
  - INS written at one position are alternative alleles: each shifts on its own and none is
    renumbered, because `insert_position=2` would say that both are in the same genome.
  - Any other mutation is a barrier. One that overlapped another as it was written does not move.
- **Pieces of a split insertion** (`insert_position` > 1, and the first piece beside them) do not move.
- **SUB trimming is only in NORMALIZE** (`trim_substitutions`): the bases a SUB replaces with
  themselves are removed, which can leave a SNP, INS or DEL.
- **The tests:** `gdtools_normalize_11` to `_13`, `gdtools_union_no_normalize`,
  `gdtools_vcf_no_normalize`.

**Gene conversions (`CON`) are not called by default; what could be one is marked**
(`predictGeneConversions`, `predict_gene_conversions`, `mark_possible_donors`,
`mutation_predictor.cpp`). Whether a stretch was converted is often not decidable from short
reads, and each rule added to decide it made another case wrong.
- **The switch:** `breseq --predict-gene-conversions` and `gdtools NORMALIZE
  --predict-gene-conversions` (`cGeneConversionOptions::call_conversions`). The old
  `--no-gene-conversion-prediction` and `--no-gene-conversion` are still accepted and do nothing.
- **The mark, with or without the switch:** `possible_donors=`, a comma-separated list of
  `seq_id:position(strand)` or `seq_id:start-end(strand)`. Coordinates are forward-strand, low to
  high, and the strand is the donor's relative to the item. They are the donor bases that
  correspond to the item itself, not a tract: a SNP's base, the new bases of an INS or SUB, the two
  bases on either side of a DEL, the stretch homologous to an MC.
  - **On a SNP/INS/DEL/SUB and its RA evidence:** when, with the mutation applied, at least 50 bp
    around it is identical to another place in the reference. Every such place is listed. The
    search is the one that proposes CONs (`gc_find_donor_hits`), which takes only the best.
  - **On an unassigned MC:** every homologous copy (up to 20 are read) where the reads carry the
    donor's alleles at doubled depth, whether or not that would be enough to call a CON. The depth
    condition matters: without it every ordinary repeat MC is marked, because a column no read
    covers "reads the donor" for free.
  - **Not on what a called CON absorbed.** The CON names its donor.
  - **In the HTML:** marked rows are light blue in the mutation, RA and MC tables, with the first
    few donors in the row's tooltip and a one-line note under the mutation table. The evidence
    page of an RA or MC lists them all, as `coordinate (+)`, `coordinate (–)` or
    `coordinate1–coordinate2 (+)`. Polymorphism green wins when both apply.
  - **Stale marks:** each prediction clears them on mutations and RA first, so `gdtools NORMALIZE`
    on its own output gives the same file. An MC's mark is left alone there: only the pipeline has
    the reads to make it.
- **The tests:** `gene_conversion_1`, `gene_conversion_2` and `gdtools_normalize_5`, `_6`, `_7`,
  `_9` ask for calling. `gdtools_normalize_8` and the third sequence of `tied_origin_copy` check
  the marks at the default. The long tests run at the default, so no long test calls a CON any
  more: the rhs conversion of `long_ltee_ara_m1_40k_pe36` and the ldrD ones of
  `long_ltee_ara_p3_30k_pe150`, cited below, are now a marked MC and four marked SNPs. A change
  to the calling rules has to be checked on those two with `--predict-gene-conversions` by hand.

The rest of this section is what calling does when it is asked for. A CON is proposed two ways:
from called SNP/INS/DEL/SUB mutations that make a stretch of at least 50 bp identical to another
place in the reference, and from an MC whose reads turn out to sit at a donor copy. Each needed a
limit.
- **A tract must explain two mutations, or be confirmed by the reads** (`gc_take_back_unsupported`,
  `cGeneConversionOptions::minimum_mutations`, default 2; `gdtools NORMALIZE --con-minimum-mutations`).
  - **Why one is not enough:** a base change where two copies differ lands on the other copy's base
    one time in three. A deletion between two short direct repeats leaves a junction that reads like
    any third copy of the repeat, and it used to be rewritten as a CON replacing hundreds of bases
    with a shorter "donor".
  - **One mutation still proposes a tract in the pipeline.** Inside a real conversion breseq calls
    nothing, so a single SNP at its edge is often all the RA evidence there is. The proposal stands
    when the reads confirm it (`gc_read_tract`: three donor-reading columns and doubled donor-allele
    depth), and is taken back otherwise, with the original mutation restored.
  - **Support is counted per event:** neighbouring tracts with the same donor in the same ungapped
    frame count together, so a conversion split in two by a mutation of its own inside it stands.
- **Columns within a k-mer (20 bp) of where the homology ends are not read.** An indel between the
  copies shifts the ungapped frame, so every base from there on differs. When that falls in the
  last few bases of a homology window the window still passes, and the shifted bases look like a
  run of donor-reading columns. Five such columns in six bases at the edge of an rRNA copy passed
  for a conversion. (Counting close columns once was tried first and lost a real 3.5-kb rhs
  conversion in `tests/long_ltee_ara_m1_40k_pe36`, whose columns come in tight groups.)
- **What falls short is marked, not dropped:** a mutation whose proposed tract was taken back, and
  an MC with only one or two donor-reading columns, keep their `possible_donors`.
- **A CON made from an MC cites that MC**, whatever its extent. A repeat beside the tract stretches
  the MC's uncertain ends far past it, and the containment rule in
  `attach_gene_conversion_evidence` then left the CON with no evidence at all.
- **Known weak point:** when every donor column is shared with sister copies, the depth test
  expects one average coverage per reference copy. A family at more copies in the sample than in
  the reference, or in a high-coverage region, passes it without a conversion.

**A deletion between repeats needs the sequence between them to be without reads**
(`predictMCplusJCtoDEL` case (2), `mc_shows_no_loss`). Case (2) makes a DEL (`between=<repeat>`)
from an MC whose two ends lie in different copies of one annotated repeat, with no junction and
no pairs behind it, so the MC is all the evidence.
- **How an MC over-reaches:** it is seeded by a few bases with no reads and then grows for as long
  as UNIQUE coverage stays low. In a repeated element that is the whole element: two IS copies with
  a stretch between them that is itself repeated elsewhere have no uniquely placed read from one
  IS to the other, with every copy present.
- **What seeds it:** one base of that copy that the reads do not carry, a small error in the
  reference or a gene conversion. It leaves a V-shaped dip one read wide. `position_coverage::sum()`
  rounds unique and redundant depth separately, so a redundancy-weighted depth under 0.5 (a couple
  of reads placed at many copies) counts as zero and seeds.
- **What was called wrongly:** an MC with 57 such bases in a 3.7-kb element (1.5%) became a
  3-kb DEL, though raw reads showed no deletion junction for any copy and single-copy depth at
  every copy's outer boundaries.
- **The rule:** at least a tenth of the MC must have no reads at all, unique or redundant.
  Otherwise case (2) does not fire. `identify_mutations` counts those bases into
  `zero_coverage_length` on each MC (with the same rounded total that seeds an MC), and
  `predictMCplusJCtoDEL` reads the count and removes it from every MC in the diff, so it is never
  in the output. The name has no leading underscore because such fields are dropped when the
  stage-08 evidence file is written, and the count has to survive to the Output stage. An MC
  without the count (a Genome Diff from an older run) is treated as before.
- **What happens to the MC then:** it stays unassigned and goes on to the gene conversion step,
  which marks it with the copies whose bases the reads carry there (`possible_donors`), or calls
  a CON when that is asked for.
- **What is lost:** a real loss of one copy of such an element is not called. Nothing in the reads
  says which copy is gone.
- **The test:** the third sequence of `tests/tied_origin_copy`, three copies of an IS / middle / IS
  element where the sample has the other copies' bases at four positions of the first. No DEL is
  made and the MC is marked with the other two copies as possible donors.
  - **The bases are scattered on purpose.** Fifteen consecutive differing bases put a 50-bp window
    under the 80% identity the gene conversion step asks of a donor (`gc_block_extent`), so it finds
    no homology across them and the MC is not marked.
  - **It has three copies on purpose.** With two, every read over those bases is placed uniquely at
    the other copy and its depth doubles there. With fifteen consecutive bases copy number called an
    AMP between that copy's IS copies from that one tile. That false call is not addressed.

**MC at the end of a linear sequence is usually the coverage taper, and is ignored as
`SEQUENCE_END`.** No read runs past the end of a linear molecule, so depth falls off over about one
fragment length of it, and the last few bases may have no reads at all. Those seed an MC (seed cutoff
0), and it then propagates inward through the whole taper until unique depth passes the propagation
cutoff (half the average). Two rules in `mutation_predictor.cpp` tag such an MC
`ignore=SEQUENCE_END`, which keeps it out of the MC→DEL predictors:
- **`ignore_missing_coverage_at_linear_end_repeat`:** the end is one copy of a repeat, and the MC
  is nearly all redundant range.
- **`ignore_missing_coverage_taper_at_linear_end`:** the general case. `identify_mutations` writes
  `sequence_end_zero_coverage_length` on every MC that touches a sequence end: the number of its
  bases with zero TOTAL depth (unique + redundant/X1, so repeat-only coverage counts), when they are
  one run against that end, and the MC's length otherwise. The MC is ignored when its sequence is
  linear, it touches one end only, and that count is at most half the average read length, never
  fewer than 25. The average is over the reads breseq aligns: after trimming, and the 200-bp pieces
  of split long reads.
  - **Why half a read length:** Illumina libraries often lack the last tens of bases of a real
    molecule end, even where long reads run to the last base.
  - **Why the average, not the longest read:** a long-read file also holds unsplit reads up to the
    split trigger (1000 bp), which would set the limit by a few outliers.
  - **The MC's length does not matter.** A long-read taper runs about one ORIGINAL read length, so
    a correct end can give an MC kilobases long with only a base or two uncovered. A partly lost end
    (low but non-zero depth over kilobases) is ignored too; a whole loss has no reads and stays
    called.
  - **Terminal repeats:** at a short terminal repeat, total depth (counting redundant reads) can
    reach zero only in the last few bases while unique depth stays low across the whole repeat. The
    repeat MC then has no redundant range, so the repeat rule does not apply and this rule does. The
    redundant range was deliberately left as it is: widening it to "unique below the cutoff but
    redundant reads present" would change MC ranges at every repeat in every golden.

A real loss at an end has no reads over nearly its whole length and stays called:
`jc_is_copy_merge_1` (AP025630 1-1384 and 80011-81244, more than 1,000 zero-depth bases each) and
`lambda_mixed_pop_bad_contigs` (contigs no read maps to) check it. With pre-aligned SAM input there is
no read-length summary, so the rule does nothing.

**CN below 1 in the same taper is ignored too** (`ignore_copy_number_taper_at_linear_end`).
CNery gives the end tiles of a linear sequence CN 0 because depth there is low, though not zero. A
CN item gets `ignore=SEQUENCE_END` when all of these hold:
- its sequence is linear and its copy number is below 1;
- it is the outermost CN item at exactly one end (`sequence_end=start` or `end`);
- it is no longer than twice the largest per-file average ORIGINAL read length (before long reads
  are split), rounded up to a whole tile;
- no MC touching that end is still called.

Ignored CN items are dropped from the list the AMP/DEL predictors use. Typical end tapers are a few
hundred bases with 2x301 Illumina reads and several kilobases with HiFi reads; the short-suite tests
`dp_insert_tail_background`, `pd_repeat_censoring` and `gene_conversion_2` each have one.

How the CN items meet a sequence end (`CNEvidence::ingest_csv_for_seq_id`):
- **Repeat windows at an end belong to no item.** CNery leaves repeat windows (`is_redundant`) out
  of its decode, so its first segment starts at the first non-repeat window. But it stretches the
  last segment over any trailing repeat windows, to the end of the last full window. breseq trims
  that back to the last non-repeat window, and the trimmed windows show in `redundant_after`. Repeat
  windows BETWEEN non-repeat windows stay inside items.
- **Nothing past the last complete window.** CNery drops the trailing partial window, so no item
  covers the leftover bases at the end.
- **`sequence_end=start|end|both`** marks the items made from the first and last segments. Only
  there are the CN 1 segments, which are never written, still known.

**A sequence whose coverage fit failed is called missing as a whole, unless uniquely placed reads show
it is present** (`unfit_target_support`, `identify_mutations.cpp`).
- **The path:** a sequence's coverage is fit from the preliminary unique-only histogram
  (`error_count.cpp`), which counts a position only when NO read over it is redundant. When that leaves
  too little, `fit_coverage_distribution` sets the propagation cutoff to −1 ("the reference sequence
  itself is deleted"), and `add_missing_coverage_for_unfit_target` emits MC 1..length, which becomes a
  DEL.
- **Where it went wrong:** that is right for a sequence no read maps to, and wrong for one whose reads
  are nearly all shared with another copy of it in the reference. A plasmid present both integrated
  into the chromosome and free at high copy came out as a DEL of the whole plasmid record. Only the
  free record has its attachment site contiguously (the integrated copy is the plasmid opened there),
  so hundreds of reads span that site uniquely, but redundant reads overlap every position, so not one
  position entered the histogram.
- **The rule:** before the pileup, each unfit sequence is scanned once. It is *supported*, and not
  called missing, when at some position the uniquely placed reads are more than half of all the reads
  there AND more than the propagation cutoff of the longest sequence whose fit succeeded (the depth MC
  itself treats as missing; 3 when nothing was fit).
- **Why that bar and not a fixed small count:** in `lambda_mixed_pop_bad_contigs`, 5 stray reads place
  uniquely on REL606-5, a contig the sample lacks, against lambda's cutoff of 26.
- **What it does not change:** a contig no read maps to, or one covered only by reads shared with other
  copies, keeps its MC and DEL. The CN for a supported sequence can still read `copy_number=0`, which is
  CNery's own call and makes no DEL without an MC.
- **The test:** `lambda_mixed_pop_bad_contigs` carries an 80-bp record across its sample's lambda deletion
  junction (`lambda_deletion_junction.fna`): its fit fails, it must not be called missing, and REL606-5
  must stay called. The cost, accepted: that run no longer calls the lambda DEL 21738 or its JC, since
  the junction reads align to the record.

Validation/annotation types: `CURA`, `FPOS`, `PHYL`, `TSEQ`, `PFLP`, `RFLP`, `PFGE`, `NOTE`, `MASK`

### Key modules

- `settings.h/cpp` — `Settings` class holds all configuration; `cReadFiles` manages input read files; static `Settings::pool` is the thread pool
- `reference_sequence.h/cpp` — `cReferenceSequences`/`cAnnotatedSequence` hold parsed reference genome data
- `output.h/cpp` — generates HTML output and handles zip (uses bundled miniz for `.zip` output)
- `alignment_output.h/cpp` — renders HTML alignment views (used by `BAM2ALN` subcommand)
- `coverage_distribution.h/cpp` — coverage analysis
- `mutation_predictor.h/cpp` — final mutation prediction logic
- `original_coordinates.h/cpp` — `cOriginalCoordinateMap`, the applied→original coordinate block map
  behind `breseq --apply-check` and `gdtools APPLY --coordinate-map`. It is a member of
  `cAnnotatedSequence` and is updated inside the **three** sequence-editing primitives
  (`replace_sequence_1`, `insert_sequence_1`, `invert_sequence_1`), so every mutation type in
  `apply_to_sequences` is covered without per-type code; do not edit `m_fasta_sequence` any other
  way. It is inactive (a no-op) until `start_original_coordinate_tracking()` is called on the copy
  the mutations are applied to. Under `--apply-check`, stage 1 applies the GD, writes the applied
  reference as `data/reference.{fasta,gff3}` and the map as `data/original_coordinates.tsv`; the
  Output stage re-reads the map (`read_original_coordinates`) and
  `cGenomeDiff::annotate_original_coordinates` adds `original_<key>` (+ `_offset` inside inserted
  sequence) for each positional key of each entry type. The HTML helper `html_coordinate()` wraps a
  position cell in a toggle-able span **only when the entry has that `original_*` field**, and the
  toggle control/JS is emitted inline by `breseq_coordinate_toggle_string()` rather than in
  `header_style_string()`, so runs without `--apply-check` produce byte-identical HTML (the
  `gdtools_compare_*` tests byte-compare expected.html).
- `anyoption.h/cpp` — command-line option parsing (custom library)

### Plotting

All statistics and plotting are native C++; no R dependency remains. Diagnostic plots (coverage distribution, coverage overview, error rates, JC precision/sensitivity) are drawn by writing a gnuplot script to a temp file and invoking `gnuplot` as a subprocess via the `run_gnuplot_script()` helper in `common.h`.

## Performance

A round of speed work in November 2026 (`371e9e8d`..`d93d0665`) cut total wall time by 40-54% on
three *E. coli* libraries at `-j 8`, with every golden unchanged. Read this before optimizing further.

**Ground rules.** A performance change must leave the short and long goldens byte-identical and give
the same output at any `-j`. A change that moves a golden is a results change and is handled
separately (the one exception so far was a real bug, `f741c44d`: `bam_file::read_alignments`
returned the last record of a file twice). Measure with `tests/benchmark_stage_times.py` on an
**idle** machine, alternating the old and new binary over three rounds; stage times from a shared
machine are not comparable. Do not rebuild while a benchmark or test run is using the binary.

**Where the time is now** (seconds; 36 bp SE / 2x101 / 2x150 against REL606, medians of 3):

| Stage | Before | After |
|---|---|---|
| Read and reference input | 27 / 12 / 11 | 11 / 8 / 10 |
| Read alignment (bowtie2) | 72 / 25 / 30 | 71 / 24 / 29 |
| Preprocessing alignments | 54 / 42 / 43 | 22 / 16 / 18 |
| Re-alignment to junction candidates | 22 / 8 / 10 | 22 / 9 / 10 |
| Resolving best read alignments | 62 / 48 / 44 | 35 / 24 / 25 |
| Tabulating error counts | 14 / 18 / 18 | 2 / 3 / 2 |
| Examining read alignment evidence | 54 / 69 / 70 | 4 / 7 / 8 |
| Copy number (CNery; part not hidden behind the pair stages) | 29 / 32 / 54 | 28 / 21 / 44 |
| Output | 5 / 15 / 17 | 5 / 7 / 14 |
| **Total** | 354 / 301 / 328 | 211 / 139 / 183 |

bowtie2 and CNery are now the two largest stages and neither is breseq's own code.

**What was done, and the machinery it left behind:**
- **Evidence pileup** (`identify_mutations.cpp`): a fast path for columns where every read matches
  the reference; a per-cell cache of read-base likelihoods; a bound that skips the allele fit when
  no variant can reach the score cutoff (`print_column_counts()` reports how many columns took each
  path); and the pileup itself run in chunks of the reference on `Settings::pool`.
- **Chunked pileups** (`error_count.cpp`, `identify_mutations.cpp`, `pileup_base`): chunk length is
  `max(kMinimumPileupChunkLength, total/(threads*8)+1)`, one worker object per pool thread. An item
  belongs to the chunk it starts in; a worker warms up before its chunk and runs on past the end
  until idle (`stop_pileup()`). Both print "Piled up N chunks of the reference on T threads", and
  `tests/lambda_mixed_pop/testcmd.sh` requires that line so the short suite exercises chunking.
- **BAM I/O**: an htslib thread pool on breseq's readers and writers (`set_bam_io_threads`),
  intermediates written at compression level 1 (`kIntermediateBAMWriteMode`), `-@` on the
  `samtools view` in the bowtie2 pipe.
- **Writer threads** (`AsyncAlignmentWriter`, `alignment.h`): the resolved reference alignments and
  the pooled best alignments are written on a thread of their own. `counted_ptr` counts are not
  atomic, so `push()` TAKES the list and the caller must hold no other copy of its records.
- **FASTQ input** (`fastq.cpp`): one quality converter per file instead of per read; one reader
  thread per input file.
- **Overlapped stages** (`breseq_cmdline.cpp`): CNery starts when the evidence stage ends and runs
  behind the DP/MP/PD stages; the bowtie2 index, faidx index and trims are built while the reads are
  converted. Each is a `std::future` collected at the stage that used to do the work, so a restarted
  run falls back to doing it there.
- **`SYSTEM()` no longer calls `system()`** (`system_without_global_lock`, `common.h`). Apple's libc
  holds a process-wide lock for the whole of a `system()` call, so a command from a second thread
  did not start until the first thread's had exited. Never call `system()` directly.
- **Output**: the DP evidence plots are drawn on the pool (three gnuplot runs per DP item).
- **Flushes**: a file with a row per position, feature or pair must end rows with `'\n'`, not
  `endl`. One `endl` in the pair-distance histogram (3.8 million rows) cost 5 s.

**Traps met on the way:**
- A stage that shows 0 s after a change has probably moved its time elsewhere: read the WHOLE stage
  table. Backgrounded CNery showed 0 s while the main thread sat blocked in the next stage.
- Timing a stage: run once with `-k`, delete `output/output.done` plus that stage's done-file, and
  pipe stderr through a timestamper. The macOS `sample` profiler hung on breseq; temporary chrono
  timers worked.
- Skipping junction re-alignment for reads that match the reference perfectly is NOT
  results-neutral: junction alignments feed read weighting.
- DP, MP and PD already hide behind CNery, so parallelizing them gains nothing; after the evidence
  stage the critical path is CNery, then Output.

**gdtools** (December 2026). What made subcommands slow was mostly work repeated per mutation, not
sorting or annotation. When adding to this code:
- **Looking things up in a loop:** `find_by_id()`, `in_evidence_list()` and `remove()` each go through
  the whole list. For many ids use `index_by_id()`, to erase many entries use `remove_entries_if()`,
  and to test many mutations against DEL/UN/MC use `cContainingIntervals` (all in `genome_diff.cpp`).
- **`ASSERT` builds its message even when the check passes.** In a loop, test first and call
  `ERROR`. The macro was left as it is because some messages use `operator[]`, which adds a field.
- **`cAnnotatedSequence::replace_sequence_1` rebuilds the feature lists only if a feature changed.**
  A new branch there that edits a feature must set `features_changed`.
- **Checking a change:** compare old and new binaries byte for byte on real files, not only the
  goldens. APPLY over a set of curated clones covers AMP, INV, CON, `within` and `before` together.

**Not done, in rough order of promise:**
1. Collapse duplicate or near-identical junction candidates before re-alignment (changes results;
   the re-alignment and resolve stages scale with the candidate count).
2. A bowtie2 option study (`-i`, `-k`, `-D`/`-R`, `-L`): adopt a setting only if no call changes on
   the short and long suites; bowtie2 seeds tie-breaking from read names, so compare identical
   inputs. `bowtie2-build --threads` for large references is untested for index identity.
3. Fewer rejected RA items in consensus mode, by a frequency bound next to the score bound (smaller
   GD files are welcome; polymorphism mode may need to be an exception).
4. Output on 2x150 is still 14 s and has not been broken down; the remaining serial part of the DP
   plots is the read gathering on one BAM handle.
5. Start CNery before local realignment, as soon as the coverage table is joined.
6. The pair-distance histogram is dense to the largest distance seen; writing only what the plot
   shows would need a check of who else reads it.

## Output Structure

breseq writes to `-o <output_dir>` (default: current directory):
- `output/index.html` — main HTML report
- `output/annotated.gd` — final Genome Diff with mutations
- `data/reference.bam` — read alignments
- `data/reference.fasta` — reference sequences

## gdtools Subcommands

`VALIDATE`, `APPLY`, `ANNOTATE`/`COMPARE`, `MUTATIONS`, `CHECK`, `NORMALIZE`, `SUBTRACT`, `INTERSECT`, `UNION`/`MERGE`, `FILTER`/`REMOVE`, `MASK`, `NOT-EVIDENCE`, `GD2VCF`, `VCF2GD`, `GD2GVF`, `GD2CIRCOS`, `MUMMER2MASK`, `COUNT`, `PHYLOGENY`

## Claude Code Workflow Rules

- **Always ask before committing, merging, or pushing** — never do these automatically.
- **Do not write to `NEWS`.** It is kept empty (autotools only needs the file to exist). Describe a change in its commit message, not in `NEWS`.
- **Work in the current worktree** — all edits and builds happen here. Do not modify files in the main repository except:
  1. When running inside a git worktree, use the shared conda env at `../../../env` (i.e., `breseq/env` in the main repo) via `conda run -p ../../../env <command>`. If that env is absent, fall back to creating one locally as described in `DEVELOPER`.
  2. When explicitly told to, you may merge changes back to the `master` branch in the main repo.
- **To land a worktree branch on `master`, push it into the repo from the worktree** — a session running
  in a worktree is refused any git command that redirects at the shared checkout (`git -C
  /Users/jbarrick/src/breseq ...`, `--git-dir`, `cd` into it), and that refusal applies to `!`-prefixed
  commands too, so `git -C <main repo> merge <branch>` is not available. This is:

  ```bash
  git push . HEAD:master          # from the worktree root, no -C
  ```

  It moves the `master` ref *and* updates the main checkout's working files in one step, because the
  repo sets `receive.denyCurrentBranch = updateInstead` (in the shared `.git/config`; note
  `extensions.worktreeConfig` is on, so never set this with `--worktree` or the main checkout won't see
  it). Without that setting the push is refused outright, which is the safe default — the dangerous
  values are `warn`/`ignore`, which move the ref while leaving the main checkout's files stale so every
  merged change shows up there as an uncommitted deletion.

  Two limits: it only fast-forwards, so a branch that has diverged still needs a real `git merge` run
  from a shell in the main checkout; and it refuses (`Working directory has unstaged changes`) if the
  main checkout is dirty, leaving the ref untouched. Both failures are safe — nothing moves.
- **NEVER edit files under `/Users/jbarrick/src/breseq/src/...` when working in a worktree — that is the MAIN repo, not your worktree.** This mistake has happened repeatedly and is silent: the edit "succeeds," but you built and tested the *unmodified* worktree copy, so nothing changes and the diff hides in the main repo. Concrete rules to prevent it:
  - Your worktree root is the `Primary working directory` in the environment block (e.g. `.../breseq/.claude/worktrees/<name>/`). **Every file you Read, Edit, or Write must have that worktree root as a prefix.** A path that starts with `/Users/jbarrick/src/breseq/src/` or `/Users/jbarrick/src/breseq/tests/` (i.e. the repo root *without* the `.claude/worktrees/<name>/` segment) is the wrong copy — do not edit it.
  - **Explore/Plan/general-purpose subagents report absolute paths in the MAIN repo** (they resolve symlinks / run from the repo root). Treat every `file:line` a subagent returns as main-repo-relative and **translate it to the worktree path before editing** — strip the `/Users/jbarrick/src/breseq/` prefix and re-root it under your worktree directory. The line numbers still apply; only the path prefix changes.
  - Before your first Edit in a session, sanity-check with `git rev-parse --show-toplevel` (or confirm the path against the `Primary working directory`) so you know which tree you're touching.
  - If you discover edits landed in the main repo, re-apply them under the worktree, then get them
    reverted in the main repo. A worktree session cannot do that itself — `git -C
    /Users/jbarrick/src/breseq checkout -- <files>` is refused by the same isolation guard described
    above, `!`-prefixed included — so name the files and ask for `git checkout -- <files>` to be run
    from a shell in the main checkout.
- **Run `make test` as part of the development cycle** — run the full test suite before considering a feature or fix complete.
- **Run tests from the worktree root** — `./tests/test.sh <action> <name>` (single test) and `make test` (full suite) must be invoked from the top of the worktree (not from a subdirectory). `make` auto-generates this worktree's `tests/test.config` as part of `all-local` and points `TESTBINPREFIX` at this worktree's `src/breseq` — you don't create or edit it by hand. (It also exports `BRESEQ_DATA_PATH=./src/share/breseq`, but that export is redundant for in-tree runs: a binary built at `src/breseq/` already finds its data at the sibling `src/share/breseq/` on its own — see the next bullet — so `BRESEQ_DATA_PATH` only actually matters if the executable is moved away from that sibling.)
- **A freshly built `breseq`/`gdtools` runs standalone with no env vars needed** — the runtime data files (`breseq_icon.png`, `jszip.min.js`, etc.) live in `src/share/breseq/`, a sibling of `src/breseq/` where the binaries are built, matching the relative `bin/`↔`share/<pkg>/` layout autotools already computes between `--bindir`/`--datadir`. `BRESEQ_DATA_PATH` is only needed to override this (e.g. a relocated/custom install).

## Distribution

```bash
# Source archive
make distcheck

# macOS universal binary
./binarydist.sh
```

**Conda prerelease builds** (`breseq-prerelease`, plus `cnery-prerelease`) are not built by this
repo's CI. They come from the separate channel repo `barricklab/conda` (local checkout
`~/src/breseq-dev-conda-channel`, published at `https://barricklab.github.io/conda/`). Its
`build-and-publish.yml` workflow builds breseq's GitHub `master` for linux-64, linux-aarch64,
osx-arm64 and osx-64.
- **When it runs:** daily at 7:13 UTC, and only when `master` has a commit newer than
  `state/last-published-commit.json`.
- **To publish a fix right away,** push it to `origin/master` first (the build checks out GitHub,
  not this machine), then:

  ```bash
  gh workflow run build-and-publish.yml -R barricklab/conda   # add -f force=true to rebuild with no new commit
  gh run list -R barricklab/conda -w build-and-publish.yml -L 1
  gh run watch <run-id> -R barricklab/conda --exit-status
  ```

- **The version** is a PEP440 dev version from `git describe`, e.g. `0.40.1.dev536+g4c9661d9`. Give
  it to whoever installs the build (e.g. brefito's prerelease env) so they can confirm they have the
  fix.
