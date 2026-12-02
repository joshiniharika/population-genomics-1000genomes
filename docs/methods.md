# Methods

All analyses were run on Ubuntu under WSL2 (Windows) with PLINK v1.9, fastmixture v1.3.0 and R 4.x.

## 1. Data

**1000 Genomes Project Phase 3** (1000 Genomes Project Consortium, 2015): 2,504 individuals from 26 populations in 5 superpopulations (AFR, AMR, EAS, EUR, SAS). Chromosome 22 genotypes (VCF) and the sample panel file were downloaded from the project's FTP release `20130502`.

The VCF was converted to PLINK binary format, keeping only biallelic SNPs (`--biallelic-only strict`, `--snps-only just-acgt`). Indels and multiallelic sites were removed because they produced duplicate variant IDs when IDs were assigned. After this step: 1,055,454 SNPs, 2,504 individuals.

## 2. Quality control

Applied with PLINK 1.9 (`02_qc_filtering.sh`):

| Filter | Threshold |
|---|---|
| Minor allele frequency | > 0.05 |
| Per-SNP missingness | < 0.05 |
| Per-individual missingness | < 0.10 |

Result: 97,216 SNPs, 2,504 individuals.

**Hardy-Weinberg filter not applied.** An initial run with a HWE filter (p > 1e-6) left 59,795 SNPs. Because the samples pool five continental groups with different allele frequencies, the pooled data deviate from Hardy-Weinberg expectations (Wahlund effect), and the filter removed many ancestry-informative SNPs. It was dropped, which raised the post-QC count to 97,216.

**LD pruning** (for PCA and ancestry inference only): `--indep-pairwise 50 10 0.2` (window of 50 SNPs, step of 10 SNPs, r² threshold 0.2). Result: 8,317 SNPs. ROH detection uses the unpruned QC set, since pruning removes SNPs from the regions where ROH are called.

## 3. Principal component analysis

PLINK `--pca 10` on the LD-pruned set. Plots were made in R with ggplot2. PLINK reports only the top 10 eigenvalues, so the percentages shown on the axes are fractions of the variance among those 10 PCs, not of total genetic variance.

## 4. Ancestry inference

**Software:** fastmixture v1.3.0 (Santander, Refoyo Martinez and Meisner, 2024), run on the LD-pruned set (8,317 SNPs).

- K = 2 to 7
- 3 random seeds per K (1, 2, 3), as recommended by the authors
- 5-fold cross-validation (`--cv 5`)
- 4 threads

The cross-validation error was collected from the run logs into `results/admixture/cv_errors.csv`. Mean CV errors by K: K = 2, 0.4902; K = 3, 0.4696; K = 4, 0.4639; K = 5, 0.4589; K = 6, 0.4582; K = 7, 0.4576. The error decreases monotonically and flattens after K = 5, so K = 5 is interpreted as an elbow, not an optimum. Bar plots use seed 1 for each K.

fastmixture warned of few SNPs per mini-batch because of the small SNP set.

**ADMIXTURE.** ADMIXTURE v1.3.0 (Alexander et al., 2009) was tried first. It reported the data dimensions (2504 x 8317) and then crashed with a segmentation fault. The crash persisted with a single thread, without cross-validation, when run from the Linux filesystem instead of the Windows mount, with address-space randomisation disabled, with an unlimited stack, and with the Bioconda build. No ADMIXTURE results are reported.

## 5. Runs of homozygosity

PLINK `--homozyg` on the QC set (97,216 SNPs, unpruned):

| Parameter | Value |
|---|---|
| `--homozyg-window-snp` | 50 |
| `--homozyg-snp` | 50 |
| `--homozyg-kb` | 500 |
| `--homozyg-gap` | 1000 |
| `--homozyg-density` | 50 |
| `--homozyg-het` | 1 |

Result: 397 ROH. Most individuals carry no ROH on chromosome 22, so results are summarised as the proportion of individuals with at least one ROH, the mean number of segments per individual, and F<sub>ROH</sub> (total ROH length divided by the SNP-covered span of chromosome 22). No statistical tests were performed.

**Relation to hapROH.** The ROH here come from hard genotype calls in high-coverage modern genomes. hapROH (Ringbauer, Novembre and Steinruecken, 2021) uses a haplotype-based copying model with a reference panel and is designed for low-coverage ancient DNA. The biological concept (long homozygous stretches from parental relatedness) is the same, but the methods are different.

## 6. Limitations

- Chromosome 22 contains roughly 1.5% of the genome. Continental structure is recovered, but finer structure, and any claim about specific populations, would need genome-wide data.
- ROH counts are very sparse at this scale; differences between groups are descriptive.
- Ancestry components beyond K = 5 are not interpreted.

## References

- 1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526, 68-74.
- Alexander DH, Novembre J, Lange K (2009). Fast model-based estimation of ancestry in unrelated individuals. *Genome Research* 19, 1655-1664.
- Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience* 4, 7.
- Ringbauer H, Novembre J, Steinruecken M (2021). Parental relatedness through time revealed by runs of homozygosity in ancient DNA. *Nature Communications* 12, 5425. https://doi.org/10.1038/s41467-021-25289-w
- Santander CG, Refoyo Martinez A, Meisner J (2024). Faster model-based estimation of ancestry proportions. *Peer Community Journal* 4, e115. https://doi.org/10.24072/pcjournal.503
