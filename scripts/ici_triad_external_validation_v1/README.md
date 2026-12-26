# Reproduction
Use a new private working directory with feature_contract.json from the dated inventory and the versions in environment.txt. Limit BLAS and OpenMP to one thread. No patient data belong in Git.

1. Run search.py and power.py 27 15 separately, redirect stdout to geo_search.tsv and power_simulation.tsv. GEO changes over time.
2. Run cache.py with the whole ESCC h5ad, IMCISION metadata gzip and intact per-sample count gzip in that order. Check input_manifest.tsv and QC counts. The optional 314only fourth argument resumes after the other cache succeeds.
3. After protocol freeze run ../ici_triad_followup/triad.py with the original run directory, redirect stdout to repro and record the actual exit code in repro.exit.
4. Run analyze.py with the h5ad and metadata gzip. Require exit zero and complete. Inspect summary TSVs before exporting. The script is specific to the frozen 27+15 design. Clinical cells are suppressed for very small groups. CM09 edges came separately from cluster/assemble/each_edge.tsv filtered on CM09.
5. Run figures.py and check.py each with the published inventory directory. Program and lineage indices 0, 1, 2 refer to Tex, Tph, myeloid. Index 3 is ISG. Edge indices 1, 2, 3 denote Tex–Tph, Tex–myeloid, Tph–myeloid.

Server invocation used Python 3.10 with SciPy. Search and simulation used local Python. Plotting needs matplotlib and pandas. Freeze hashes are relative to the repository root.
