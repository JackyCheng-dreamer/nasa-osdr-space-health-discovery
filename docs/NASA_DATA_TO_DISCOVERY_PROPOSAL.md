# NASA Data to Discovery Proposal Draft ($380,000 USD · Due 2027-02-23)
**Title:** Cross-Mission Random-Effects Harmonization of Spaceflight Oxidative-Stress & Root-Zone Microgravity Transcriptomics on NASA OSDR

## Core Hypothesis
Single-mission spaceflight multi-omics studies suffer from small sample sizes (`n=3–6` replicates) and mission-specific batch confounding. By pooling harmonized log-fold-change contrasts across independent NASA OSDR missions via **DerSimonian-Laird random-effects meta-analysis** with **Benjamini-Hochberg FDR control (`q <= 0.05`)**, we isolate high-heterogeneity-robust biomarkers shared across both **astronaut immune/oxidative-stress cohorts** and **space-crop microgravity adaptation studies**.

## Reproducibility
- Pure-stdlib REST query client (`osdr_discovery/osdr_client.py`) targeting `osdr.nasa.gov`.
- Statistically verified inverse-variance random-effects estimator & BH-FDR adjuster (`tests/test_osdr_meta.py`).
