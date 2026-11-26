# UIP-LADC-analysis
Analysis code for *Fibrotic stromal remodeling and NKX2-1-associated divergence in lung adenocarcinoma with usual interstitial pneumonia*.

We used spatial transcriptomics to examine how fibroblast states differ between lung adenocarcinoma (LADC) and paired tumor-free regions of usual interstitial pneumonia (UIP), and how the spatial organization of tumor and immune cells varies with TTF-1 status.

## Spatial transcriptomic datasets

| Platform | Specimens | Analysis |
| --- | --- | --- |
| Visium CytAssist | Tumor sections from 4 patients with UIP-associated LADC | Identified spatial expression domains and analyzed pathways in tumor-enriched regions. Cell-type proportions were estimated by robust cell type decomposition (RCTD) using matched Xenium data as the reference. |
| Xenium  Lung Panel | Tumor sections from the same 4 patients | Identified and mapped tumor, stromal and immune cell populations at single-cell resolution and provided the reference for Visium deconvolution. |
| Xenium 5K panel | Paired tumor and histologically tumor-free UIP regions from 8 patients | Compared fibroblast states across paired regions, inferred cell–cell communication with CellChat and examined transcriptional trajectories with Monocle 3. |
