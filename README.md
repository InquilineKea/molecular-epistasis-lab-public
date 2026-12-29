# Molecular Epistasis Lab — public edition

A browser-local educational and experimental workbench derived from version 19 of the private original. It deliberately contains no personal genome, genotype associations, phase records, personal AlphaGenome predictions, or original HealthData links.

- Public experimental reference: 3,072 FAS exon 6 reporter genotypes (GSE111316) and 13,889 sequence-matched COMPASS two-factor faces (GSE307247; 102 genes, up to five cell lines). Exact published sources and processing provenance are in the dataset JSONs. FAS calibrated PSI can exceed 100; reporter splicing is not endogenous isoform abundance.
- Designer: 106 complete example grids (102 COMPASS reporter faces, 3 FAS subcubes, one synthetic four-factor grid); regular fractional designs, foldover, rank/aliasing, D-optimal, random, benchmark, local CSV/JSON import, exact Walsh/conditional contrasts.
- Spatial/splice lab: a separate explicitly synthetic locus and user-local complete homologous-coordinate tensor import (up to 7 factors), per-position conditional and averaged Walsh terms, pair matrix, higher-order contrasts, optional schematic coordinates and junction edges. It is not a substitute for the private personal genome browser or the original dense archive.
- No uploads, backend, external API usage, or telemetry. Reload clears imported data. Publication does not expose the private Site or its history.

Run locally: `python3 -m http.server 8000 --directory docs`. Public reference data source transformation script is provided; original source spreadsheets are linked in the public data metadata and not redistributed.

## Blind cross-gene benchmark (COMPASS)
Open [the benchmark dashboard](https://inquilinekea.github.io/molecular-epistasis-lab-public/benchmark.html). All model fitting uses the public COMPASS reporter data, not personal genotypes. The original GEO file is SHA-256 checked and all retained 161-nt constructs are checked against the literal WT sequences. The manifest groups genes linked through identical sequence, source rows, WT identity, transcript/event ID, or overlapping genomic windows. The observed data yield 102 independent groups. Exactly identical inserts with multiple source IDs would halt preprocessing until a replicate-aggregation rule is supplied.

Reproduce locally (Python 3 + NumPy; no API key):
```sh
curl -fL -o compass.csv.gz https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307247/suppl/GSE307247_Processed_PSIs_All_Cells_with_SI.csv.gz
OPENBLAS_NUM_THREADS=1 python3 benchmark/run.py compass.csv.gz
OPENBLAS_NUM_THREADS=1 python3 benchmark/fas.py
python3 benchmark/test.py
```
- Outer leave-one-group-out; five-fold grouped inner CV selects ridge strength by group-macro MAE. No held-out test labels in features or zero-shot fits.
- Frozen population pair-ridge model plus fixed-prior local ridge correction. Balanced random, D-optimal and residual-guided querying; five nested seed prefixes at budgets 0,1,2,4,8,16. Shared source row × cell never queried twice. Main J metric uses entirely unseen faces; partial J substitutes actual revealed edges and predicts unrevealed edges. All query identities recorded.
- Group-level error and 10,000 paired bootstrap replicates, including comparisons restricted to common unseen targets. No across-gene generalization claim for the separate FAS binary subcube stress test.
- QC eligibility depends on original pooled read support; read depth and baseline measured PSI are audit strata only. The benchmark is an offline harness, not a web security boundary: public truths are inspectable. No claim of causal endogenous biology or adaptive superiority.

## Genetic-background and cellular-context topology

[Context topology lab](https://inquilinekea.github.io/molecular-epistasis-lab-public/context.html): scan all 65 possible FAS allele pairs against exact deposited background quartets. The background graph connects contexts differing at one other site; its edge is the exact eight-corner third finite difference in J. Compare opposite-sign boundaries, connected components, directional sign epistasis, and two-site slices. The COMPASS mode compares identical sequence-verified allele pairs across 2–5 eligible cell lines, with adjustable pooled-read screening and a matched-denominator transition matrix. Unmeasured cell lines are never imputed.

An explicit corner perturbation budget ε gives worst-case J uncertainty ±4ε and single-edit contrast uncertainty ±2ε. These are deterministic tolerance bounds, not inferred confidence intervals; reporter data are not endogenous physiology or fitness. FAS quality excludes calibrated overshoots and SD≥10 by default. No private data or external calls. Run `node benchmark/context-test.mjs` for the analytical and archived-data checks.

## Complete mixed-level higher-order spectrum

[Open measured FAS landscape](https://inquilinekea.github.io/molecular-epistasis-lab-public/landscape.html). An exact orthogonal tensor-product ANOVA spans all 3,072 reporter genotypes, one three-level site and ten two-level sites. Binary contrasts and normalized three-level Helmert contrasts are grouped by distinct factor support. Parseval checks the full variance accounting; selectable truncation shows in-sample reconstruction error, not validation. The raw landscape has 57.32% order-one variance, 23.28% pure pair variance and 19.40% order-three or higher variance; order-two truncation has RMSE 11.47 calibrated PSI points. The 49/51 pair is the largest by pure pair variance (9.01% total). The raw experiment includes 888 calibrated values outside [0,100] and 2,278 reported SD≥10/missing observations; retaining them preserves balance but prevents overinterpreting higher orders. Clipping and log-odds transforms are expressly sensitivity analyses; alternative first-site biallelic subsets remain complete. Selected pairs expose actual allele names and exact averaged four-corner J, and ranked factor sets can be downloaded.

Run `node benchmark/landscape-test.mjs` for exact orthogonality, inversion, additive model, Parseval, monotone truncation residual, all three scales and both biallelic subsets; browser test `node benchmark/landscape-browser-test.mjs` with local HTTP and Chrome CDP (BASE_URL/CDP_PORT configurable).

## Measured mutation paths

[Mutation path explorer](https://inquilinekea.github.io/molecular-epistasis-lab-public/paths.html) computes the DAG of all shortest edit orders between any two deposited FAS reporter constructs, including reversions and direct changes between alternate alleles. Dynamic programming counts n! orders (up to 39,916,800), QC-eligible paths, observed monotonic paths, robust monotonic paths, and an edgewise necessary possible upper bound under ±epsilon corner perturbations. It calculates minimum/maximum total directed response setback, path-weighted intermediate ranges, and exact adjacent-pair J. Default illustrative selection: 5,040 orders, 734 QC-eligible, one strictly increasing path. The result depends on chosen endpoints, quality gate, direction and threshold; no fitness or historical evolution is inferred. `node benchmark/paths-test.mjs` brute-force checks 15 cases and fixed full-grid regressions.

## Exact held-out background interaction portability

[Open interaction portability](https://inquilinekea.github.io/molecular-epistasis-lab-public/portability.html). For each of the 65 exact allele pairs in the public FAS reporter archive, leave one entire disjoint quartet out and compare its measured J against the additive null, mean of other backgrounds, and average J in the nearest Hamming shell. Strict observed QC (all four PSI within 0–100 and SD below 10) is optional; counts, MAE/RMSE, sign margin and exact test corners remain visible. This is internal leave-one-out, not an independent biological validation or a confidence interval. Run `node benchmark/portability-test.mjs`.
