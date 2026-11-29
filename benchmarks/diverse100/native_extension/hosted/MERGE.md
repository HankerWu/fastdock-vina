# Merge native-default Actions artifacts and replay the scientific report

Start from a checkout that contains the producing Git commits and the original Diverse100 scientific dependencies, including RDKit, NumPy, Pandas and SciPy. Supply a sealed native-only local checkpoint containing the original 132 native jobs, the current released increment, and both signed schedules. The local checkpoint may also contain later sealed jobs. The merge reads these inputs and writes a new report directory only after all checks complete. It does not enqueue jobs.

~~~bash
D=benchmarks/diverse100
H=$D/native_extension/hosted
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/restore_panel.py" /tmp/merge-inputs
python "$D/archive_runs.py" restore /tmp/merge-native "$D/structural/raw/native"
python "$D/archive_runs.py" restore /tmp/merge-native "$D/native_extension/raw"

# Pass archive paths from the Git checkout, or unpacked artifact directories.
python "$H/merge.py" --local /tmp/merge-native --data /tmp/merge-inputs \
  --out /tmp/merge-result --hosted-commit "$PRODUCING_SHA" "$ARTIFACT_DIR"/*.zip
~~~

Repeat `--hosted-commit` for each trusted producing SHA. To merge multiple Actions runs, pass all their artifacts together. An artifact may be an unmodified downloaded ZIP, a directory containing smoke.json and its coordinate archive, or the path of a split-ZIP manifest. The manifest contains `archive_sha256` and an ordered `parts` list with `file`, `size`, `sha256` for each sibling file. ZIP or joined-ZIP hashes are captured in the report. The original compact archives should stay in the results repository. There is no need to commit thousands of unpacked job directories. Use `--keep-blobs` only if a persistent, content-addressed expanded copy of the selected and repeated raw logs and PDBQTs is required. Every imported receipt is retained in receipts.jsonl.gz with its originating host and phase.

The tool reconstructs all 3,542 keys from the frozen manifest, source/ELF registry, input hashes, default CLI, 900 s timeout, protocol and two pinned plans. It inspects the original stock archives in Git at each **producing** SHA to validate the shard's pre-existing keys. Later local additions are independent observations. A declared shard must match its one-in-32 schedule exactly, including added, existing and pending sets/counts. Every receipt and coordinate pool must match its signed recipe and every stored payload digest. The 11 smoke results on each VM are independently compared to the stock pool hashes. The request marker at the producing SHA is retained. A manual dispatch can select a mode independently of the request marker. Artifact source verification presumes the trusted originating Actions download; an input JSON cannot itself authenticate GitHub.

## Reading the output

* **Coverage and provenance**. summary.json counts scheduled cells, observed first attempts, pending cells, duplicates and conflicts. inventory.csv.gz lists all planned cells with their selected attempt, while denominators.csv.gz counts each status per seed, engine, category and task type. attempts.csv.gz and ranks.csv.gz retain each attempt and its modes including cross-machine repeats. Smoke/diagnostic runs never fill missing scientific cells.
* **Pose accuracy**. Native coordinates are evaluated with the same symmetry map, receptor frame, best-of-published-pool definition and severe/clash definitions as native_extension/replay.py. accuracy_summary.csv.gz distinguishes per-engine observed support from a common all-engine attempted set, each with sample-, target- and category-equal weighting. Missing cells remain pending. A failed attempt has no continuous RMSD and contributes zero to near-pose success. paired.csv.gz gives engine contrasts on shared tasks, target-equal differences and fixed-seed 2,000-draw target-bootstrap intervals. all_engine_common_k.csv.gz compares all eleven engines at the smallest published K for that task and seed. A failed complete cell makes K zero. quantiles.csv.gz reports continuous error distributions on the supported consensus calls.
* **Discordance**. First attempts prioritize the original local receipt, including failures. Hosted-only duplicates use a documented deterministic order by run/attempt/VM identity. matrix_duplicates.csv.gz lists status/pool differences against the selected record and both Top-1/Oracle RMSDs. If a receipt has disagreeing status or pool bytes, three separate accuracy views are generated: first attempt, concordant-only (eligible for joint interpretation) and replacement with the first discordant alternative. The alternative is a deterministic sensitivity check, not a bound over all alternatives. If every pair agrees, the first-attempt view is also the consensus and the sensitivity contrast is zero. If no matrix overlap exists, cross-host sensitivity outside the smoke fixture is unmeasured.
* **Ligand geometry**. For each distinct selection view, the merge writes the full original receipt JSONL and links its `pose` path to the independently checked `pose_sha256` blob in temporary storage. It calls the unmodified check_pose_geometry.py to emit geometry_VIEW/posthoc_geometry.csv, flagged_poses.csv.gz and unevaluable.csv; selected_receipts.jsonl.gz preserves all signed fields. These tables track attempts, completions, unmapped poses, evaluable top modes, stereo-eligible and distance-eligible denominators, bond distortion, graph-distant clashes and inversions. The main inventory retains failed, timed-out, empty and pending cells.
* **Costs**. CPU, wall, peak RSS and host attribution live in attempts.csv.gz and in the signed raw receipts. host_frontiers.csv.gz calculates three accuracy-cost frontiers separately within each measured VM instance and each compatible hardware/software cohort, and separately for matrix and smoke. A cohort requires identical provider, CPU model and flags, kernel, architecture, libc, image and recorded library hashes when available. Local and Actions costs always remain separate. A point uses target-equal mean Top-1 and cost on identical successful tasks across all eleven engines. If a shard has zero such tasks, it reports the empty denominator instead of inferring a frontier. A pooled cohort of similar VMs does not establish physical-core exclusivity or convert cross-machine timings.

An explicit `--allow-local-diagnostic` can verify a locally generated smoke/zero-minute shard from the same checkpoint in the absence of new hosted matrix jobs. Its provenance remains `local_smoke`. The two actual Actions control archives from ae4d3633 and 451bd498 were separately replayed against their original Git stock; all 22 checks agreed. They are controls for one CYP3A4 fixture.

The integration check used a sealed 552-cell local snapshot, with 549 successes, three failed original attempts and 2,990 pending cells. The merged local per-cell errors, costs and all 22 per-engine/seed geometry rows agreed with the original replay (4,257 evaluable published poses). Both real hosted smoke VMs passed 11/11 on the same control. A genuine local zero-minute shard exercise checked 111 assigned cells that had 17 pre-existing keys, zero new jobs and 94 pending. This check did not yet include a returned hosted scientific delta or a discordant raw pool.

The exact downloaded Actions ZIPs and their public artifact IDs, producing commits, byte sizes, original SHA-256 digests, and bounded Git fragments are recorded under downloads/. Pass downloads/*/archive.json directly to merge.py. To recover all original payloads into one directory per artifact, run the following from the repository root.

~~~sh
H=benchmarks/diverse100/native_extension/hosted
python "$H/archive_download.py" extract --index "$H/downloads/index.json" --out /tmp/native-actions
~~~

## Cross-budget tables, opposite directions and recovery

`inventory.csv.gz.primary_attempt` joins one-to-one to `attempts.csv.gz.attempt` for each attempted scientific cell. The `phase` column distinguishes stock matrix jobs, smoke controls and the separately registered `--local-retries` cache. Retry keys must match a registered failed stock cell on its original host, with the original source, ELF, inputs, signed options and timeout. The three repeat measurements are listed in `local_retries.csv.gz`. They never replace the first exit in the scientific tables. To export the verified primary job directory for downstream count adjudication, pass `--keep-selected-cache` and use the resulting `stock/` as an input to the observer. This expanded directory is excluded from published scientific tables.

The pair table includes both signs of every contrast, counts of tasks with a lower, tied or higher value, and paired target-equal intervals. `budget_effects.csv.gz` reuses the registered four-arm difference of engine differences on identical native and nominal task support. `seed_budget_effects.csv.gz` compares budget effects across the two registered seeds on common tasks. `matched_budget_summary.csv.gz` breaks down each budget by sample, target and biochemical category. `budget_common_k.csv.gz` truncates each published pool to its counterpart's available K for the same engine, task and seed. These are accuracy analyses. Per-machine and per-compatible-cohort process timings are in `host_usage.csv.gz`, `host_paired_costs.csv.gz` and `host_frontiers.csv.gz`. The first includes failures and reports the sum of per-process wall times; elapsed duration of the concurrent workflow is a separate quantity. The second reports pair-matched successful tasks, target-equal means, ratios and 2,000-draw target-bootstrap intervals. Equivalent-specification VMs in a cohort ran independently.

To produce the final publication from the frozen repository, restore local and retry caches separately, then pass the original 34 Actions manifests. Add `--require-complete` to require all 3,542 first attempts plus all 32 completed shards of a single run with zero pending claims.

~~~bash
D=benchmarks/diverse100
H=$D/native_extension/hosted
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$D/restore_panel.py" /tmp/merge-inputs
python "$D/archive_runs.py" restore /tmp/merge-local "$D/structural/raw/native"
python "$D/archive_runs.py" restore /tmp/merge-local "$D/native_extension/raw"
python "$D/archive_runs.py" restore /tmp/merge-retries "$D/native_extension/retries/raw"
python "$H/merge.py" --local /tmp/merge-local --data /tmp/merge-inputs \
  --local-retries /tmp/merge-retries --out /tmp/verified-matrix --require-complete \
  --hosted-commit ae4d3633b7b53bf2df50e42e295c830cded3ffdb \
  --hosted-commit 451bd498aec10d55ad6885386fc3044d7c7c49ce "$H"/downloads/*/archive.json
python "$H/science_archive.py" verify /tmp/verified-matrix "$H/science"
~~~

The final command checks the inventory and every reconstructed byte, with the full-file SHA-256 and the ordered fragments for large raw-receipt or rank tables in `science/manifest.json`. To recover expanded analysis tables without recomputing coordinates, use `python "$H/science_archive.py" restore /tmp/expanded-tables "$H/science"` with a new destination.

The `failed` contrast in paired.csv.gz counts an unsuccessful first attempt as 1 and a success as 0. `failure_fraction` uses the same weights as the corresponding accuracy_summary row. A failed first attempt has no value in the continuous pose error contrast. Quantiles carry their own selection-view label.
