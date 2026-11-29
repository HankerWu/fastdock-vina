# Additional site-matched nuclear receptor assays

The two nuclear receptor inputs finished structural preparation after the
first assay freeze. Apply its graph, stereo, conformer, minimum-series-size,
scoring, denominator, search-budget and seed rules unchanged to these
additional two assays, registered before either nuclear receptor assay search.
The same new_panel/panel.py reads this directory's sites.json.

* PPARG CHEMBL1004952 measures displacement of tritiated rosiglitazone. Use
  the centroid of the same ligand BRL in the deposited [PPARγ ligand-binding
  domain 9V8H](https://www.rcsb.org/structure/9V8H). The structural construct
  also contained a co-bound peptide; the frozen preparation retains chain A.
* ESR2 CHEMBL3591298 measures binding to the human estrogen receptor β
  ligand-binding domain by competitive fluorometry. Use the estradiol pocket
  of [3OLL](https://www.rcsb.org/structure/3OLL), a phosphorylated structural
  construct. Preserve ligand identity exclusions and minimum four unique,
  stereo-defined molecules per series. The assay does not establish matching
  phosphorylation of its construct.

The PPARG series uses the neutral carboxylic-acid representation as deposited
in ChEMBL; aqueous carboxylate populations and protein-coupled protonation are
unmodeled. Append this panel as a separate freeze and report its assay-specific
results; both panels share no experimental concentration labels.
