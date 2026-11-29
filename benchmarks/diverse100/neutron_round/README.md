# Neutron-informed CA2 water and charge control

Human CA2 with acetazolamide bound (4G0C, crystallization at pH 9) and ligand-unbound zinc-containing CA2 (3TMJ, pH 7.8) supply two experimental receivers. Both neutron or joint X-ray/neutron models have 2.00 Å reported resolution. The bound inhibitor has one deuterium on the sulfonamide nitrogen N1 and one on acetamide N4. The prepared ligand carries formal charge −1 at N1, with 13 matched heavy atoms and two symmetry permutations. The starting coordinates come from its chemical graph. The measured holo N1–Zn distance is 2.382 Å. The projected reference gives 2.294 Å in the unbound receiver. Sixty-five pocket Cα atoms align at 0.090 Å RMSD. The unbound-receiver ligand reference is projected from 4G0C. [Neutron study](https://doi.org/10.1021/ja3068098) · [4G0C](https://www.rcsb.org/structure/4G0C) · [3TMJ](https://www.rcsb.org/structure/3TMJ)

The wet holo model retains five of seven near-site waters and the unbound model twelve of twelve, each with explicit oxygen and two fixed experimental H/D positions. In 3TMJ, water oxygens A900, A901 and A1169 lie 0.482, 0.287 and 0.840 Å from projected ligand heavy atoms. The closest retained holo water sits 3.048 Å from the observed inhibitor. The rigid unbound waters directly occupy space needed by the ligand. Protein hydrogens are template-prepared. The empirical Vina score omits solvent exchange and a quantum description of metal coordination.

88/88 attempts succeeded, returning 784 poses. Holding unbound waters fixed increased mean Top-1 RMSD for all 11 configurations after averaging the two seeds within each configuration. Several engines share identical trajectories. The experimental scope is one inhibitor and one protein. Distances below are in Å.

|Engine|Holo dry Top-1|Holo wet Top-1|Unbound dry Top-1|Unbound wet Top-1|Holo wet N1–Zn|Unbound wet N1–Zn|
|---|---:|---:|---:|---:|---:|---:|
|bfgs|4.583|5.005|5.584|7.536|7.882|9.408|
|bfgs_pre|5.579|4.243|5.669|6.443|6.566|10.476|
|blind|5.680|1.758|5.441|11.371|2.741|11.505|
|de|5.662|1.750|3.787|11.357|2.755|11.461|
|early|5.579|4.243|5.669|6.443|6.566|10.476|
|official|5.579|4.243|5.669|6.443|6.566|10.476|
|parent|5.579|4.243|5.669|6.443|6.566|10.476|
|scout|5.520|1.197|5.807|7.028|2.456|9.310|
|smooth|5.601|2.919|4.846|6.449|2.485|10.428|
|smooth_off|5.579|4.243|5.669|6.443|6.566|10.476|
|stable|5.569|2.934|4.342|10.843|2.498|10.650|

~~~sh
D=benchmarks/diverse100
P="$D/neutron_round"
mkdir -p "$DATA"
tar -xJf "$P/inputs.tar.xz" -C "$DATA"
python "$D/archive_runs.py" restore "$WORK" "$P/raw"
python "$P/experiment.py" evaluate --data "$DATA" --jobs "$WORK" --results "$REPLAY"
diff -r "$REPLAY" "$P/results"
python "$P/prepare_inputs.py" "$CACHE" "$NEW_DATA"
python "$P/experiment.py" run --data "$NEW_DATA" --jobs "$NEW_WORK" --bins "$BINS"
~~~
