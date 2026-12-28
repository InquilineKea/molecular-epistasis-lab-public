# Molecular Epistasis Lab — public edition

A browser-local educational and experimental workbench derived from version 19 of the private original. It deliberately contains no personal genome, genotype associations, phase records, personal AlphaGenome predictions, or original HealthData links.

- Public experimental reference: 3,072 FAS exon 6 reporter genotypes (GSE111316) and 13,889 sequence-matched COMPASS two-factor faces (GSE307247; 102 genes, up to five cell lines). Exact published sources and processing provenance are in the dataset JSONs. FAS calibrated PSI can exceed 100; reporter splicing is not endogenous isoform abundance.
- Designer: 106 complete example grids (102 COMPASS reporter faces, 3 FAS subcubes, one synthetic four-factor grid); regular fractional designs, foldover, rank/aliasing, D-optimal, random, benchmark, local CSV/JSON import, exact Walsh/conditional contrasts.
- Spatial/splice lab: a separate explicitly synthetic locus and user-local complete homologous-coordinate tensor import (up to 7 factors), per-position conditional and averaged Walsh terms, pair matrix, higher-order contrasts, optional schematic coordinates and junction edges. It is not a substitute for the private personal genome browser or the original dense archive.
- No uploads, backend, external API usage, or telemetry. Reload clears imported data. Publication does not expose the private Site or its history.

Run locally: `python3 -m http.server 8000 --directory docs`. Public reference data source transformation script is provided; original source spreadsheets are linked in the public data metadata and not redistributed.
