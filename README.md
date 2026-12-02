# Population Structure Analysis of 1000 Genomes Phase 3 (Chromosome 22)

![PLINK](https://img.shields.io/badge/PLINK-1.9-blue)
![fastmixture](https://img.shields.io/badge/fastmixture-1.3.0-green)
![R](https://img.shields.io/badge/R-4.x-276DC3?logo=r)
![License](https://img.shields.io/badge/License-MIT-yellow)

A reproducible pipeline that goes from raw 1000 Genomes Phase 3 genotypes to quality control, principal component analysis (PCA), ancestry inference and runs-of-homozygosity (ROH) detection. It is a demonstration project built on public data, using chromosome 22 only, so that the whole workflow runs on a laptop in under two hours.

> **Scope note.** All results use a single chromosome (97,216 SNPs after QC; 8,317 after LD pruning). They show that the workflow works and reproduces the expected broad structure of human genetic variation. They are not a substitute for a genome-wide analysis, and I make no population-genetic claims beyond what is stated below.

---

## Pipeline overview

| Step | Script | Tool | Output |
|---|---|---|---|
| 1. Download and convert | `scripts/01_download_data.sh` | wget, PLINK 1.9 | Biallelic SNPs in PLINK binary format |
| 2. QC and LD pruning | `scripts/02_qc_filtering.sh` | PLINK 1.9 | QC set (97,216 SNPs), pruned set (8,317 SNPs) |
| 3. PCA | `scripts/03_pca_analysis.R` | PLINK, R (ggplot2) | `results/figures/01_pca_analysis.png` |
| 4. Ancestry inference | `scripts/04_fastmixture.sh` | fastmixture v1.3.0 | K = 2-7, 3 seeds each, `.Q` files |
| 4b. CV summary | `scripts/04b_cv_summary.sh` | bash | `results/admixture/cv_errors.csv` |
| 4c. Ancestry plots | `scripts/04c_plot_admixture.R` | R | `03_admixture_barplot.png`, `04_admixture_cv.png` |
| 5. ROH | `scripts/05_roh_analysis.R` | PLINK `--homozyg`, R | `02_roh_analysis.png`, summary CSV |

Full parameters and rationale are in [`docs/methods.md`](docs/methods.md).

---

## Results

### 1. Principal component analysis

![PCA](results/figures/01_pca_analysis.png)

PC1 separates African (AFR) from non-African populations, and PC2 separates East Asian (EAS) from European (EUR), with South Asian (SAS) individuals in between. American (AMR) individuals are spread along the lines connecting the other groups, as expected for admixed populations. PC3 and PC4 separate SAS from the rest.

Percentages on the axes are relative to the top 10 PCs that PLINK reports, not to total genetic variance, so they overstate the true variance explained.

### 2. Ancestry inference (fastmixture)

![Ancestry proportions](results/figures/03_admixture_barplot.png)

![Cross-validation error](results/figures/04_admixture_cv.png)

Cross-validation error falls steeply up to K = 5 (0.490 at K = 2, 0.4696 at K = 3, 0.4639 at K = 4, 0.4589 at K = 5) and then flattens (0.4582 at K = 6, 0.4576 at K = 7). There is no clear minimum, so K = 5 is best described as an elbow, which matches the five continental groups. At K = 5, AFR, EAS, EUR and SAS each map largely onto one component, while AMR individuals carry mixtures of several. Splits at K = 6 and 7 are not clearly interpretable with this amount of data.

Three seeds per K gave nearly identical CV errors (differences below 0.0001). Component colours are arbitrary and change between values of K. fastmixture warned of "few SNPs per mini-batch", which is a consequence of using one chromosome.

### 3. Runs of homozygosity

![ROH](results/figures/02_roh_analysis.png)

PLINK detected 397 ROH of at least 500 kb in the 2,504 individuals. Most individuals carry none, so results are shown as the proportion of carriers and as segment counts rather than as smoothed distributions.

| Superpopulation | Individuals | % with at least one ROH | Mean segments per individual | Mean F<sub>ROH</sub> |
|---|---|---|---|---|
| AFR | 661 | 7.9 | 0.1 | 0.0016 |
| AMR | 347 | 21.9 | 0.3 | 0.0050 |
| EAS | 504 | 14.7 | 0.2 | 0.0033 |
| EUR | 503 | 17.3 | 0.2 | 0.0036 |
| SAS | 489 | 10.8 | 0.1 | 0.0027 |

AFR is lowest and the other groups are higher, which is in the direction usually reported for global comparisons. With 397 segments from one chromosome and no statistical testing, this is a demonstration of the method and not a finding. F<sub>ROH</sub> is calculated relative to the SNP-covered span of chromosome 22.

---

## Reproducing the analysis

### Requirements
- Linux, macOS, or Windows with WSL2 (the pipeline was run on Ubuntu under WSL2)
- PLINK 1.9
- fastmixture v1.3.0 (`pip install fastmixture`)
- R 4.x with `ggplot2`, `dplyr`, `tidyr`, `RColorBrewer`, `cowplot`, `scales`

A conda environment for the command-line tools is provided:

```bash
conda env create -f environment.yml
conda activate popgen
```

R packages are installed separately:

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "RColorBrewer", "cowplot", "scales"))
```

### Run

```bash
bash scripts/01_download_data.sh          # about 200 MB download
bash scripts/02_qc_filtering.sh
Rscript scripts/03_pca_analysis.R
bash scripts/04_fastmixture.sh            # about 30-60 min for 18 runs
bash scripts/04b_cv_summary.sh
Rscript scripts/04c_plot_admixture.R
Rscript scripts/05_roh_analysis.R
```

Run all commands from the repository root. Raw data are not tracked in Git; the download script retrieves them.

---

## Repository structure

```
.
├── README.md
├── LICENSE
├── environment.yml
├── data/                      # downloaded data (not tracked)
├── scripts/                   # pipeline scripts (see table above)
├── results/
│   ├── figures/               # PCA, ancestry, CV and ROH figures
│   ├── admixture/             # Q matrices and CV error table
│   └── roh_summary_by_superpopulation.csv
└── docs/
    └── methods.md             # detailed methods, parameters, references
```

---

## Notes and limitations

- **One chromosome only.** Chromosome 22 holds roughly 1.5% of the genome. Structure is clear at the continental scale but noisier than in genome-wide studies.
- **ADMIXTURE was tried first.** ADMIXTURE 1.3.0 crashed with a segmentation fault on my system (Ubuntu on WSL2), including in a conda build and with single-threaded settings. I used fastmixture instead, which estimates ancestry with a similar model.
- **No Hardy-Weinberg filter.** HWE filtering was left out on purpose: pooling several populations violates Hardy-Weinberg expectations and an HWE filter removed many ancestry-informative SNPs in an early test run.
- **ROH detection is not hapROH.** ROH here are called by PLINK from hard genotype calls in high-coverage modern genomes. hapROH (Ringbauer et al. 2021) uses a different, haplotype-based model designed for low-coverage ancient DNA. The biological concept of ROH is shared.

---

## Relation to my research

My MSc work at Seoul National University is on pedigree reconstruction from ancient human DNA. That work is unpublished and is not part of this repository. This project is a separate, public-data demonstration of population-genomic workflows and does not implement the ancient-DNA tools used there.

---

## Citation of tools and data

- 1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526, 68-74.
- Chang CC et al. (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience* 4, 7.
- Santander CG, Refoyo Martinez A, Meisner J (2024). Faster model-based estimation of ancestry proportions. *Peer Community Journal* 4, e115. https://doi.org/10.24072/pcjournal.503

## Author

**Niharika Joshi**, MSc Biological Sciences, Seoul National University
[LinkedIn](https://linkedin.com/in/niharika-joshi-003a48194) · joshiniharika243@gmail.com

## License

MIT. See [LICENSE](LICENSE).
