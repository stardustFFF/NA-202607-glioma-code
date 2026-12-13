# Environment and package versions

Versions below are **as stated in the manuscript's Code availability statement
and Materials and Methods**. They are the citation of record for this package.

| component | version | used in |
|---|---|---|
| R | 4.5.2 | 01, 02, 03, 05 |
| Seurat | 5.5.1 | 03 (cultured-series scRNA-seq) |
| Harmony | 2.0.5 | 03 |
| InferCNV | 1.26.0 | 03 |
| Monocle3 | 1.4.26 | 03 |
| velocyto | 0.17.17 | 03 |
| scVelo | 0.3.3 | 03 |
| Scanpy | 1.10.4 | 03 |
| scVelo | 0.3.4 | 04 (tumor-derived scRNA-seq) |
| Scanpy | 1.11.5 | 04 |
| UCell | 2.14.0 | 04 |
| PAGA | (Scanpy implementation) | 04 |

DESeq2 1.32.0, clusterProfiler 4.0.0, ReactomePA 1.40.0 and fgsea 1.36.2 are
used in module 02, and the survival packages (`survival`, `survminer`) in
module 05; these are the versions cited in the Materials and Methods. WGCNA 1.74
(soft-thresholding power 11) also appears there: the network was built by the
sequencing provider, so no network-construction code is included in this
package (see `02_bulk_rnaseq/00_MODULE_README.md`).
