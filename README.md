# NASA OSDR Astronaut Health Cross-Mission Meta-Analysis Pipeline

> **IMPORTANT ELIGIBILITY NOTE (NASA Tournament Lab × DrivenData *Data to Discovery*):**
> While international researchers may participate and contribute open science code, **cash awards (`$380,000 USD` pool) are strictly limited to U.S. citizens / permanent residents (18+) or teams led by a U.S. citizen / permanent resident as lead manuscript author.** Treat this repository as open-science tooling unless paired with an eligible U.S. Team Captain before `2027-02-23`.

- Queries live `osdr.nasa.gov` public metadata endpoints (`OSD-903`, `OSD-943`, etc.; lowercase `organism` fixed).
- Implements numerically scaled, cancellation-free DerSimonian-Laird random-effects pooling (`ci_low_95`, `ci_high_95`, `tau²`, `I²`, `z`, `p`), leave-one-out sensitivity (`leave_one_out_meta`), and full-precision Benjamini-Hochberg FDR (`q`-values).

## Quick Start Tests
```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest discover -s tests -v
```
