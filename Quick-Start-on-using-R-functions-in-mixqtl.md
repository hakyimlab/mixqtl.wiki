# Overview

On this page, we introduce the usage of `mixqtl` as an R package. It takes about 10 minutes to go through the materials. The code takes less than 5 minutes to run. 

## Installation

To install `mixqtl` as R package, please go to [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool#software-installation).

## Sample data

Throughout this tutorial, we rely on sample data mentioned [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool#sample-data).
It includes:

1. Phased genotype data (individual x variant). `geuvadis_22_hap1.txt.gz` and `geuvadis_22_hap2.txt.gz` in the sample data. Two files correspond to the haplotype of the two chromosomes. We provide a Python script to convert phased vcf into this format as described [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool#haplotype-genotype).

2. Gene-level total read count (individual x gene). `expression_count.txt.gz` in the sample data.

3. Gene-level allele-specific read count (individual x gene). This is phased as well. And the phase should match the phased genotype. `geuvadis.asc.h1.tsv.gz` and `geuvadis.asc.h2.tsv.gz` in the sample data. The order should match the phased genotype.

4. Covariates (individual x covariate). `geuvadis.covariate.txt.gz` in the sample data.

5. Library size (individual x 1). `geuvadis.library_size.tsv.gz` in the sample data.

6. Annotations of gene and variants which provide the meta information of the genes and variants. Each row is a gene or variant indexed by gene or variant identifier. Variant annotation and gene annotation are `geuvadis_22_variant_annotation.txt.gz` and `gencode.v12.txt.gz` respectively in the sample data.

# Main functionalities

As an R package, `mixqtl` provides you a suite of tools for cis-QTL analysis with RNA-seq data.
It ships you with three main functions which process one gene at a time:

* `mixqtl`: mapping QTL, *i.e.* to perform variant/gene association by scanning through all variants in cis-window of the gene. Report the variant-level association statistics. 
* `mixfine`: fine-mapping, *i.e* to perform Bayesian multiple regression ([reference](https://www.biorxiv.org/content/10.1101/501114v2)) regressing expression observations (total and allele-specific counts) against all variants in cis-window simultaneously. Report the posterior inclusion probability at variant level and cluster level (a group of variants).
* `mixpred`: building prediction model, *i.e.* to build linear predictor of expression level (in the scale of `log (total count / library size)`) via the elastic net ([reference](https://www.jstatsoft.org/article/view/v033i01)).

As a quick start, we walk you through how to use `mixqtl`, `mixfine`, and `mixpred` in `R` console.

# Quick start 

Open R console (by typing R in terminal or open RStudio).

## Load sample data

To load the data of one gene from the sample data, we provide an R function.  

```{R}
# in R console
> source('https://gist.githubusercontent.com/liangyy/eae953bfd8af2bab89e18fa870bbabd7/raw/a4739882718301138a2e7def1de696e2bc38bad2/load_mixqtl_data_bundle.R')
> data_bundle = load_mixqtl_data_bundle(data_dir = 'path-to-sample-data')
```
This command loads one gene (`ENSG00000198951.6` by default) in the sample data provided into R (variable named `data_bundle`).  
The total counts, allele-specific counts, and library size are in `data_bundle$count_df`.
The genotypes are in `data_bundle$haplotype1` and `data_bundle$haplotype2`.
The covariate matrix is in `data_bundle$covariate_df`.

```{R}
# counts in data.frame
> head(data_bundle$count_df, 3)
    indiv asc1 asc2      trc lib_size
1 HG00096  332  327 1656.000 47565993
2 HG00097  583  630 3030.000 76248825
3 HG00099  329  315 1545.574 37123128

# genotypes
> head(data_bundle$haplotype1[, 1:3], 3)
        snp_22_42456874 snp_22_42457550 indel:1D_22_42457798
HG00096               0               0                    0
HG00097               0               0                    0
HG00099               0               0                    0
> head(data_bundle$haplotype2[, 1:3], 3)
        snp_22_42456874 snp_22_42457550 indel:1D_22_42457798
HG00096               0               0                    0
HG00097               0               0                    0
HG00099               0               0                    0

# covariates
> head(data_bundle$covariate_df[, 1:3], 3)
           ID     HG00096    HG00097
1      Gender  1.00000000  2.0000000
2 peerFactor1  0.04636630  0.0466205
3 peerFactor2 -0.00468634 -0.0312386
```

**Notice that** we expect that the counts' data.frame and genotypes have the same number of rows (corresponding to individuals) and the ordering should be the same.

## Regressing out covariates

```{R}
> covariate_offset = mixqtl::regress_against_covariate(
  trc = data_bundle$count_df$trc,
  lib_size = data_bundle$count_df$lib_size,
  covariates = data_bundle$covariate_df
)
> head(covariate_offset, 3)
             [,1]
HG00096 -6.011112
HG00097 -5.952849
HG00099 -5.885006
```

To account for covariates, we regress out the effect of covariates to `log(total count / 2 / library size)`.
The returned variable `covariate_offset` contains the estimated effect of covariates for each individual.   
 

## Running mixQTL

```{R}
> output_mixqtl = mixqtl::mixqtl(
  geno1 = data_bundle$haplotype1, 
  geno2 = data_bundle$haplotype2,
  y1 = data_bundle$count_df$asc1,
  y2 = data_bundle$count_df$asc2,
  ytotal = data_bundle$count_df$trc,
  lib_size = data_bundle$count_df$lib_size,
  cov_offset = covariate_offset
)
> head(output_mixqtl, 3)
   pval.trc   stat.trc stat_type.trc     bhat.trc     se.trc  pval.asc   stat.asc stat_type.asc
1 0.7737135  0.2875209         z-val  0.009712545 0.03378031 0.7449171 -0.3253487         z-val
2 0.4267319  0.7947964         z-val  0.039456923 0.04964406 0.6684621 -0.4282596         z-val
3 0.5648641 -0.5756318         z-val -0.036786929 0.06390705 0.8329231 -0.2109540         z-val
      bhat.asc     se.asc pval.meta  stat.meta    bhat.meta    se.meta method.meta
1 -0.005375388 0.01652193 0.8682058 -0.1659380 -0.002462819 0.01484181        meta
2 -0.006298123 0.01470632 0.8533296 -0.1848718 -0.002606808 0.01410062        meta
3 -0.005557280 0.02634356 0.6785732 -0.4144109 -0.010093158 0.02435544        meta
```
It returns the association statistics of mixQTL along with the subproblem ascQTL (with suffix `asc`) and trcQTL (with suffix `trc`).
The ordering of rows in the same of the ordering variants in the input haplotypes.

* Columns with prefix `bhat` shows the estimated effect size (in log aFC scale between effect allele and non-effect allele).
* Columns with prefix `se` shows the standard error of `bhat`.
* Columns with prefix `stat` shows the value of test statistic.
* Columns with prefix `stat_type` shows the type of test statistic (with number of observation >= 15, we treat test statistic as z-score (`z-val`); otherwise, we treat it as t-value (`t-val`).
* Columns with prefix `pval` shows the association p-value.
* Columns `method.meta` shows how the results of mixQTL (columns with suffix `meta`) are obtained. `meta` means via meta-analysis. `asc` or `trc` means the result is obtained from ascQTL or trcQTL. 

## Running mixFine

```{R}
> output_mixfine = mixqtl::mixfine(
  geno1 = data_bundle$haplotype1, 
  geno2 = data_bundle$haplotype2,
  y1 = data_bundle$count_df$asc1,
  y2 = data_bundle$count_df$asc2,
  ytotal = data_bundle$count_df$trc,
  lib_size = data_bundle$count_df$lib_size,
  cov_offset = covariate_offset
)
> head(summary(output_mixfine)$vars, 3)
   variable variable_prob cs
64       64     0.6507294  1
71       71     0.3491084  1
28       28     0.2615278  2
> head(summary(output_mixfine)$cs, 3)
  cs cs_log10bf cs_avg_r2 cs_min_r2       variable
1  1     0.0000 0.9953482 0.9907073          64,71
2  2    68.5348 0.9923761 0.9821885 28,30,32,33,57
```

MixFine runs `susieR::susie` internally and it redirects the `susieR::susie` output as the returned variable. 
We can use `summary(output_mixfine)$vars` to extract the variant-level posterior inclusion probability.
And use `summary(output_mixfine)$cs` to extract the cluster-leve; posterior inclusion probability. 
For more details, you can consult `susieR` [documentation](https://stephenslab.github.io/susieR/).
Notice that the variant is labeled by index in the output, which follows the order in `data_bundle$haplotype1` and `data_bundle$haplotype2`.

*Note* that the prediction performance could be different from the ones shown below due to the randomness introduced by the internal cross-validation scheme.

## mixPred

```{R}
> output_mixpred = mixqtl::mixpred(
  geno1 = data_bundle$haplotype1, 
  geno2 = data_bundle$haplotype2,
  y1 = data_bundle$count_df$asc1,
  y2 = data_bundle$count_df$asc2,
  ytotal = data_bundle$count_df$trc,
  lib_size = data_bundle$count_df$lib_size,
  cov_offset = covariate_offset
)
> head(output_mixpred$beta, 3)
            s33 snp_22_42456874 snp_22_42457550 
              0               0               0 
```
In its returns, `output_mixpred$beta` is the weights of the prediction model where the first entry is intercept and the subsequent ones are the weights for the variants.
It also returns the model fitting details on the regularization path in `output_mixpred$fit`. 

So, as an example, the in-sample prediction performance (by Pearson's correlation) can be calculated as follow.
Removing observations with the total count equal to zero. 

```{R}
> y_predict = (data_bundle$haplotype1 + data_bundle$haplotype2) %*% output_mixpred$beta[-1]
> y_observe = data_bundle$count_df %>% mutate(y = log(trc / lib_size / 2)) %>% pull(y)
> cor(
  y_predict[!is.infinite(y_observe)],
  y_observe[!is.infinite(y_observe)]
)
[1] 0.319416
```

# Further information

For more details on using `mixqtl` as an R package, please consult the documentation (in R console).

* Calculate effect of covariate: `?mixqtl::regress_against_covariate`
* Running mixQTL: `?mixqtl::mixqtl`
* Runing mixFine: `?mixqtl::mixfine`
* Running mixPred: `?mixqtl::mixpred`


