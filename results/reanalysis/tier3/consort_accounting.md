# CONSORT-style accounting

- Locked ssGSEA / master table: **n = 294**
- Exclude PFS_time ≤ 0: **n = 13** (sampleIds: TCGA-EK-A3GM-01, TCGA-LP-A4AV-01, TCGA-ZJ-A8QO-01, TCGA-ZJ-AAX8-01, TCGA-ZJ-AAXB-01, TCGA-ZJ-AAXD-01, TCGA-ZJ-AAXF-01, TCGA-ZJ-AAXI-01, TCGA-ZJ-AAXJ-01, TCGA-ZJ-AAXN-01, TCGA-ZJ-AAXT-01, TCGA-ZJ-AB0H-01, TCGA-ZJ-AB0I-01)
- Analytic PFS set: **n = 281** (events = 68)
  - RT+: **n = 168** (events = 48)
  - RT−: **n = 74** (events = 17)
  - RT unknown/missing: **n = 39**

Patient flow: **294 → 281 analytic → RT+ 168 / RT− 74** (one RT− sample has PFS_time≤0 and is excluded from the RT− analytic stratum).
