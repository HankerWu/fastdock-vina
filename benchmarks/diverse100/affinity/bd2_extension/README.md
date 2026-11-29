# BRD4 BD2 competition Ki with a domain-matched receiver

Twelve ChEMBL 37 compounds in CHEMBL3089621 have exact Ki values of 340–24,600 nM. Earlier Diverse100 curation had labels but lacked the matching BD2 receiver. All 12 passed the existing graph, stereochemistry, uniqueness and preparation requirements. 6VIX chain A covers human BRD4 residues 352–457 with pyrrolopyridone QYV in the acetyl-lysine pocket. The protocol used independently embedded assay ligands and the same dry protein. This additional series belongs to an exposed target. The source neutral representation of the sulfonic acid at pH 7.4 is a modeling limitation.

The primary paper reports a one-site competitive fluorescence anisotropy assay in PBS at pH 7.4 and 25 °C for one hour with 80 nM fluorescent probe and 0.25–1 µM bromodomain. Ki was estimated from inhibition by a corrected competitive-binding equation. The paper calls the probe FITC-labeled MS417 in the Methods. ChEMBL describes the tracer as fluorescein-labeled MS574. Preserve both source descriptions. [Original study](https://doi.org/10.1021/jm401334s) · [6VIX](https://www.rcsb.org/structure/6VIX) · [ChEMBL assay](https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL3089621)

All 264 native searches completed (12 compounds × 11 configurations × 2 seeds). There are 66 unordered chemical pairs, including 37 separated by at least threefold. The signed empirical and experimental score gaps are in basic/pairs.csv and history/pairs.csv. Relative to its immediate parent, accepted-point BFGS moved from 29 to 16 correct directions. This reverses the registered prediction on this series. The three previously published assays retain their original denominators.

|Engine|Correct ≥3× / 37|Spearman|Kendall τ-b|All-pair gap MAE (kcal/mol)|
|---|---:|---:|---:|---:|
|official|27|0.266|0.242|0.917|
|parent|27|0.266|0.242|0.917|
|stable|30|0.434|0.364|0.913|
|bfgs|16|0.119|0.121|1.240|
|bfgs_pre|29|0.301|0.242|0.876|
|blind|20|-0.112|-0.061|1.002|
|de|18|-0.252|-0.121|1.009|
|early|27|0.266|0.242|0.917|
|scout|27|0.231|0.152|0.900|
|smooth|21|0.147|0.091|1.036|
|smooth_off|27|0.266|0.242|0.917|

~~~sh
D=benchmarks/diverse100
P="$D/affinity/bd2_extension"
python "$P/replay.py"
python "$P/receiver.py" "$CACHE" "$STRUCTURES"
mkdir -p "$DATA"
tar -xJf "$P/inputs.tar.xz" -C "$DATA"
for arm in basic history; do
  opt=()
  if [ "$arm" = history ]; then opt=(--history); fi
  python "$D/archive_runs.py" restore "$WORK/$arm" "$P/$arm/raw"
  python "$D/affinity/new_panel/panel.py" run --panel "$P" --data "$DATA" --bins "$BINS" --out "$WORK/$arm" "${opt[@]}"
done
~~~
