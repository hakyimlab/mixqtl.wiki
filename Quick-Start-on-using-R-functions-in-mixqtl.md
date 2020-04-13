# Overview

On this page, we introduce the usage of `mixqtl` as an R package.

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
> source('https://gist.githubusercontent.com/liangyy/eae953bfd8af2bab89e18fa870bbabd7/raw/3aa7cf58deb4acc01fa10f9484e5ea74a9e8b908/load_mixqtl_data_bundle.R')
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
        snp_22_42418736 snp_22_42418910 snp_22_42418914
HG00096               0               1               0
HG00097               0               1               0
HG00099               0               0               0
> head(data_bundle$haplotype2[, 1:3], 3)
        snp_22_42418736 snp_22_42418910 snp_22_42418914
HG00096               0               0               0
HG00097               0               1               0
HG00099               0               1               0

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
      pval.trc stat.trc stat_type.trc  bhat.trc     se.trc  pval.asc   stat.asc stat_type.asc
1 2.839551e-01 1.071477         z-val 0.1394529 0.13015015 0.8214546  0.2256745         z-val
2 7.190817e-08 5.386337         z-val 0.1022400 0.01898136 0.6158954 -0.5016760         z-val
3 1.017457e-01 1.636449         z-val 0.1112652 0.06799188 0.2699676  1.1031373         z-val
      bhat.asc      se.asc pval.meta stat.meta   bhat.meta     se.meta method.meta
1  0.010723536 0.047517704 0.5622805 0.5794575 0.025864558 0.044635819        meta
2 -0.003160502 0.006299886 0.2222487 1.2205704 0.007297992 0.005979166        meta
3  0.019886582 0.018027296 0.1373613 1.4856894 0.025888456 0.017425213        meta
```
It returns the association statistics of mixQTL along with the subproblem ascQTL (with suffix `asc`) and trcQTL (with suffix `trc`).

* Columns with prefix `bhat` shows the estimated effect size (in log aFC scale between effect allele and non-effect allele).
* Columns with prefix `se` shows the standard error of `bhat`.
* Columns with prefix `stat` shows the value of test statistic.
* Columns with prefix `stat_type` shows the type of test statistic (with number of observation >= 15, we treat test statistic as z-score (`z-val`); otherwise, we treat it as t-value (`t-val`).
* Columns with prefix `pval` shows the association p-value.
* Columns `method.meta` shows how the results of mixQTL (columns with suffix `meta`) are obtained. `meta` means via meta-analysis. `asc` or `trc` means the result is obtained from ascQTL or trcQTL. 

## Running mixFine

```{R}
output_mixfine = mixqtl::mixfine(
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
56        56    0.88110780  1
120      120    0.09601557  1
8          8    0.01756189 -1
> head(summary(output_mixfine)$cs, 3)
  cs cs_log10bf cs_avg_r2 cs_min_r2 variable
1  1   48.06057 0.9892381 0.9785344   56,120
```

MixFine runs `susieR::susie` internally and it redirects the `susieR::susie` output as the returned variable. 
We can use `summary(output_mixfine)$vars` to extract the variant-level posterior inclusion probability.
And use `summary(output_mixfine)$cs` to extract the cluster-leve; posterior inclusion probability. 
For more details, you can consult `susieR` [documentation](https://stephenslab.github.io/susieR/).
Notice that the variant is labeled by index in the output, which follows the order in `data_bundle$haplotype1` and `data_bundle$haplotype2`.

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
            s13 snp_22_42418736 snp_22_42418910 
    0.341178470     0.000000000     0.002937765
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
[1] 0.3231905
```

# Further information

For more details on using `mixqtl` as an R package, please consult the documentation (in R console).

* Calculate effect of covariate: `?mixqtl::regress_against_covariate`
* Running mixQTL: `?mixqtl::mixqtl`
* Runing mixFine: `?mixqtl::mixfine`
* Running mixPred: `?mixqtl::mixpred`


