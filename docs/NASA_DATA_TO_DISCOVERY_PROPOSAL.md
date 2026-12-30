# NASA Data to Discovery Proposal Draft — Astronaut Precision Health Track

> **Eligibility Notice:** Cash prizes (`$380,000 USD`, due `2027-02-23`) require a qualifying **U.S. citizen / permanent resident (18+)** lead author / Team Captain. This draft prepares the reproducible analytical framework for collaboration with an eligible U.S. captain.

**Title:** Leave-One-Mission-Out Harmonization of Longitudinal Astronaut Immune & Epigenetic Signatures (`OSD-903` & `OSD-943`)

## Single-Track Scientific Focus
Rather than pooling incompatible plant and human species, this proposal targets **Track 1: Astronaut Precision Health** using live-verified NASA OSDR human longitudinal datasets:
- **`OSD-903`** — Longitudinal astronaut immune response (`RNA-Seq`)
- **`OSD-943`** — Paired longitudinal astronaut epigenetic profiling (`DNA methylation` microarray)

## Methodology & Sensitivity Checks
1. **Within-Mission Differential Modeling:** Estimate per-subject pre/in/post-flight log2 fold changes and sampling variances.
2. **Cross-Modal Random-Effects Meta-Analysis:** Pool independent human missions via numerically scaled DerSimonian-Laird estimator (`osdr_discovery/meta_analysis.py`) with 95% confidence intervals and `I²` heterogeneity quantification.
3. **Multiple-Testing & Robustness:** Full float64 Benjamini-Hochberg FDR (`q <= 0.05`, no rounding truncation) plus leave-one-mission-out sensitivity analysis.
