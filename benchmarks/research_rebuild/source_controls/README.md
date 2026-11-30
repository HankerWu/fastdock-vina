# Independent source rebuilds of the three fixed controls

Build the official, parent and stable controls sequentially, two concurrent compilation processes within one engine. The official source archive is matched to the original upstream commit object, root tree, `src` tree and license by the existing verifier. The parent and stable source trees are checked against exact in-repository Git objects before archiving each build context. All checks use the unmodified source and existing registered build harness. The new executables are kept outside the repository; each source receipt and full build log is retained. Corresponding independent candidate builds are recorded in the [native experiment](../native/build.json).

The scientific check uses all returned modes on the prespecified FOLR1 4LRH nominal task, seed 410017. For each source, execute its freshly compiled ELF and its independently authenticated archived ELF with identical prepared files and options from the archived experiment. Verify the latter exactly reproduces its stored full PDBQT. Compare the new build with that output byte for byte, then separately parse score and atom-serial coordinate deltas for every matched rank. These are coordinates of the same predicted mode across builds; chemical symmetries and crystal fits do not enter this build-level identity test. The substrate here is one fixed search task and seed.

Three new ELF hashes differ from their archived counterparts. The new ELF files link Boost statically, while archived files depend on libboost_thread, libboost_filesystem and libboost_program_options 1.83 at runtime. The version and advanced-help output agree for each matched pair. On this test every source produced nine modes and all three rebuilt pools matched the source-matched original PDBQT files byte for byte. Across 27 rank comparisons the largest atom-coordinate shift was 0.000 Å and the largest reported score difference was 0.000 kcal/mol. Official and parent shared pool SHA256 ce80b323dc85…, while stable returned 9268dcd85a73…. The workflows preserve both identities. Independent first smoke runs for the official and parent builds also reproduce their complete pools. [Source and ELF identities](summary.csv) · [Per-mode measurements](models.csv) · [Build inputs](build_inputs.json)

From a clean branch checkout run the following. The Boost prefix uses 1.83.0 and contains `include/boost` and the static archives in `lib`. Package origins are recorded in the [candidate build receipt](../native/build.json). Restore the archived binaries with the Diverse100 [reproduction guide](../../diverse100/REPRODUCE.md); supply its engine-to-executable mapping as `$archived_binaries`.

```bash
repo_dir=$(pwd)
study_dir="$repo_dir/benchmarks/research_rebuild/source_controls"
work_dir=$(mktemp -d)
python "$repo_dir/benchmarks/cumulative/source/verify.py"
python "$repo_dir/benchmarks/diverse100/build_versions.py" "$work_dir/build" official parent stable --repo "$repo_dir" --boost "$boost_prefix" --jobs 2
python "$repo_dir/benchmarks/research_rebuild/native/archive.py" unpack "$work_dir/experiment"
python "$study_dir/verify.py" --build "$work_dir/build" --archived "$archived_binaries" --repo "$repo_dir" --boost "$boost_prefix" --experiment "$work_dir/experiment" --out "$work_dir/check"
cmp "$study_dir/models.csv" "$work_dir/check/models.csv"
```
