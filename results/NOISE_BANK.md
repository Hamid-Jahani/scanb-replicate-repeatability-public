# SCAN-B technical difference vectors

The `noise` stage exports `noise_bank.parquet`. Each row is a QC-passing tumor pair and carries the GEO primary identifier. Each gene column contains the later profile minus the earlier profile on the deposited log2(FPKM + 0.1) scale. Gene columns follow the development panel order. Source profiles, inferred run order, and pair categories are recorded in `tables/pair_qc.csv`. The simulator uses the complete shared expression universe internally.
