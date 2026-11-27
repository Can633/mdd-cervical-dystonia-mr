# Input data sources

Every genome-wide association dataset used in this study, with the route by which it can be obtained. No dataset is redistributed in this repository.

## Primary analysis

| Role | Trait and dataset | Ancestry / genome build | Sample size | Access |
| :--- | :--- | :--- | :--- | :--- |
| Exposure | Major depressive disorder, PGC MDD 2025, European subset (`pgc-mdd2025_no23andMe_eur`) | European, GRCh37 | 412,305 cases / 1,588,397 controls (2,000,702 nominal) | Psychiatric Genomics Consortium, results download page: https://pgc.unc.edu/for-researchers/download-results/ ; cited as Adams et al., *Cell* 188:640–652.e9 (2025) |
| Outcome | Cervical dystonia / spasmodic torticollis, FinnGen release R13 endpoint `G6_SPASMODIC_TORTICOLLIS` | European (Finnish), GRCh38 | 1,185 cases / 499,001 controls | FinnGen results portal https://r13.risteys.finngen.fi/ ; access policy https://www.finngen.fi/en/access_results |
| Exposure (replication) | Major depressive disorder, `ieu-b-102` (Howard et al. 2019; PGC + UK Biobank, 23andMe excluded) | European, GRCh37 | 170,756 cases / 329,443 controls | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ieu-b-102/ |
| Exposure (reverse MR) | Isolated dystonia, Laabs et al. 2024, accession `GCST90428086` | European | 4,303 cases / 2,362 controls (2,537 analysed) | GWAS Catalog https://www.ebi.ac.uk/gwas/studies/GCST90428086 (CC0) |
| Outcome (reverse MR) | Major depressive disorder, PGC MDD 2025 (same file as above) | European | 412,305 / 1,588,397 | as above |

## Covariates for multivariable MR

| Role | Trait | Dataset ID | Sample size | Access |
| :--- | :--- | :--- | :--- | :--- |
| Main | Insomnia ("Sleeplessness / insomnia", UK Biobank field 1200) | `ukb-b-3957` | 462,341 | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ukb-b-3957/ |
| Main | Neuroticism (Loh et al. 2018) | `ebi-a-GCST90029028` | 393,411 | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ebi-a-GCST90029028/ |
| Main | Back pain (UK Biobank field 6159) | `ukb-b-9838` | 118,471 cases / 343,386 controls | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ukb-b-9838/ |
| Substitute | Headache | `ukb-b-12181` | 93,308 cases | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ukb-b-12181/ |
| Substitute | Neck or shoulder pain | `ukb-b-18596` | 106,521 cases | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ukb-b-18596/ |
| Substitute | Insomnia (Neale laboratory release) | `ukb-a-13` | 462,341 | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ukb-a-13/ |
| Substitute | Neuroticism (Luciano et al. 2017) | `ebi-a-GCST005232` | 348,219 | OpenGWAS https://gwas.mrcieu.ac.uk/datasets/ebi-a-GCST005232/ |

The three pain phenotypes are UK Biobank self-report items of differing anatomical scope. Because none is a dedicated chronic-pain instrument, all three were analysed and reported rather than selecting one post hoc; the manuscript reports the range of estimates across them.

## Reference panels and annotation resources

| Resource | Use | Access |
| :--- | :--- | :--- |
| 1000 Genomes Phase 3, European samples | LD clumping (r² < 0.001 within 10,000 kb), LOGODetect input coordinates | https://www.internationalgenome.org/ |
| HapMap3 SNPs and LD scores | LD score regression (rG, h², cross-trait intercept) | https://github.com/bulik/ldsc |
| Baseline LD v2.2 | LD score regression baseline model | https://data.broadinstitute.org/alkesgroup/LDSCORE/ |
| Berisa–Pickrell blocks (204 blocks, European) | Partitioning for the local genetic correlation scan | Berisa T, Pickrell JK, *Am J Hum Genet* 98:229–242 (2016) |

## Software

| Tool | Role | Source |
| :--- | :--- | :--- |
| R 4.5.3 | analysis environment | https://www.r-project.org/ |
| TwoSampleMR 0.7.13 | harmonisation, IVW, MR-Egger, weighted median, weighted mode, Steiger | https://github.com/MRCIEU/TwoSampleMR |
| MRPRESSO 1.0 | MR-PRESSO outlier test | https://github.com/rondolab/MR-PRESSO |
| RadialMR 1.2.5 | radial MR outlier detection | https://github.com/WSpiller/RadialMR |
| MR-RAPS | robust adjusted profile score | Zhao et al., *Ann Stat* 48:1742–1769 (2020) |
| LDSC (Python) | genetic correlation, heritability, intercepts | https://github.com/bulik/ldsc |
| LOGODetect | local genetic correlation | Guo et al., *Nat Commun* 12:2033 (2021); vendored implementation in `code/05_ldsc_genetic_correlation/LOGODetect_local.R` |
| MiXeR | bivariate causal mixture model | Frei et al., *Nat Commun* 10:2417 (2019) |
| CAUSE | causal model comparison | Morrison et al., *Nat Genet* 52:740–747 (2020) |
| OpenGWAS API | retrieval of UK Biobank and consortium summary statistics | https://gwas.mrcieu.ac.uk/ ; Elsworth et al., bioRxiv 2020.08.10.244293 |

Exact versions as executed are recorded in `logs/` and in `code/00_environment/README.md`.

## Sample overlap, stated explicitly

FinnGen contributes to the PGC MDD 2025 meta-analysis, so the discovery exposure and the outcome GWAS share participants. This is handled in the manuscript in three ways: the bivariate LDSC cross-trait intercept was left unconstrained and is reported; the replication uses `ieu-b-102`, which excludes FinnGen; and the number of overlap-driven concordant case pairs is bounded using the published prevalence of depression among patients with cervical dystonia (35.2%) applied to 1,185 cases, giving ≈415 individuals, or 0.1% of the PGC case count.