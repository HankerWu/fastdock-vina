# Historical target audit

The comparison snapshot predates this panel. The audit scans paths and UTF-8 plaintext blobs in the complete tracked benchmarks and docs trees at 2df3bd8bd78c81937a7a45ef9fbb1cfeeb7d47d6. It searches gene symbols, accession numbers, curated aliases and historical PDB IDs linked by the full available PDBe mapping to a roster accession. No age or resolution cutoff is applied to those mappings. The accession-level snapshot holds 15,153 human accession–PDB associations. O00519 (FAAH) has no mapping response in this snapshot. A chain or domain mapping establishes association with an accession. Contextual review is needed to decide whether the experiment concerned the target.

The 135-member candidate roster includes 55 human historical exposures, six previously screened human targets, two nonhuman homolog exposures, two incidental term matches and 70 with no positive token evidence. The full audit resolved human galectin-3 (1KJL), glucocorticoid receptor (1M2Z) and PDE5A (1UDT) despite omissions on a shortlist/symbol-only scan. The contextual decisions distinguish a TTR ligand called VCP-6 and NQO1 induction in a KEAP1 paper. Prior DHFR 5SD5 is microbial. The 1IEP entry used by the historical cutoff example contains mouse ABL1 P00520 on both deposited chains.

The scan does not inspect binary archive contents, papers outside the repository, detached unpublished branches, unpublished experiments or every historical synonym. Negative entries remain provisional. For a holdout claim, use the family, sequence, pocket and scaffold analysis together with the recorded exposure. The evidence table retains up to three contextual snippets per target, term and match type and the number of distinct matching files. From the repository root, run the following command and compare classified.json and evidence.tsv against the saved outputs.

```bash
python benchmarks/diverse100/exposure/audit.py --out /tmp/diverse100-exposure-check
```
