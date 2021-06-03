# Introduction

`mixQTL` is a method to compute eQTL associations,
integrating both total read counts and allele-specific counts to achieve more power.

Here, we show how to run `mixQTL` from the command line.

## Implementation options

We provide two implementations.

First, an **R**-based implementation that is simpler to deploy and run from the command line.
This is robust and can run on any modern pc with enough RAM (typically 20gb for the process).
This implementation is available [here](https://github.com/hakyimlab/mixqtl).
This tutorial is concerned with this implementation.

A computationally efficient GPU-based implementation can be found in the official tensorQTL repo [here](https://github.com/broadinstitute/tensorqtl).


# Software installation.

We rely on the `R` implementation available [here](https://github.com/hakyimlab/mixqtl).
This is an `R` package meant to be installed with `devtools`.
The software repository also contains an `R` script for convenience.

## Prerequisites

The R implementation depends on other R packages. At the time of this writing:
```bash
dplyr   0.8.0
tensorA 0.36
glmnet  3.0.2
susieR  0.9.0
```

The command-line implementation additionally depends on the following packages:
```bash
reader     1.3.1
data.table 1.12
argparse   2.0.2
```

A working environment with the appropriate software can be generated with conda.
The full installation process takes about 15 minutes. 
In a UNIX terminal with

```bash
conda create -n mixqtl -c r r
conda activate mixqtl
conda install -y r-essentials
conda install -y -c conda-forge r-devtools
conda install -c r r-data.table
conda install -c conda-forge r-fansi
```

Then, run `R` and install thefollowing:
```R
devtools::install_github("stephenslab/susieR@0.9.0")
remotes::install_github("trevorld/r-argparse")
install.packages("glmnet")
```

### Issues with Mac OS and Conda

Some users reported that the above installation instructions had issues when installing elastic net.
An alternative is to generate a conda environment as in the following from the command line::

```bash
conda create -n mixqtl -c r r
conda activate mixqtl
conda install r-essentials
conda install -c conda-forge r-devtools
conda install -c r r-data.table
conda install -c conda-forge r-fansi
conda install -c conda-forge r-expm # required by susieR and failed to be installed automatically
conda install -c conda-forge r-glmnet
```

Then run in R
```R
devtools::install_github("stephenslab/susieR@0.9.0")
remotes::install_github("trevorld/r-argparse")
```

## mixQTL installation

In a UNIX terminal with git, run the following:

```
git clone git@github.com:hakyimlab/mixqtl.git
cd mixqtl/

# install a modified version of emma R package
R CMD INSTALL third_party/emma_1.1.2.1.tar.gz

#start R
R
#and within R:
devtools::install_local()
```

The above commands download `mixQTL` code and install the associated R package.
We do this way instead of installing with `devtools` from github,
so that we can use the repository's scripts.

## R session info

The final environment built as in the previous section looks like the following:

```R
> sessionInfo()
R version 3.6.1 (2019-07-05)
Platform: x86_64-conda_cos6-linux-gnu (64-bit)
Running under: Red Hat Enterprise Linux ComputeNode release 6.7 (Santiago)

Matrix products: default
BLAS/LAPACK: /home/abarbeira3/.conda/envs/mixqtl/lib/R/lib/libRblas.so

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
 [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
 [9] LC_ADDRESS=C               LC_TELEPHONE=C
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base

other attached packages:
[1] mixqtl_0.1.1      data.table_1.12.2 argparse_2.0.2-2  readr_1.3.1
[5] dplyr_0.8.0.1

loaded via a namespace (and not attached):
 [1] Rcpp_1.0.1       magrittr_1.5     hms_0.4.2        tidyselect_0.2.5
 [5] lattice_0.20-38  R6_2.4.0         rlang_0.4.5      foreach_1.4.4
 [9] susieR_0.9.0     grid_3.6.1       glmnet_3.0-2     iterators_1.0.10
[13] assertthat_0.2.1 tibble_2.1.1     crayon_1.3.4     Matrix_1.2-17
[17] tensorA_0.36.1   purrr_0.3.2      codetools_0.2-16 shape_1.4.4
[21] glue_1.3.1       compiler_3.6.1   pillar_1.3.1     jsonlite_1.6
[25] pkgconfig_2.0.2
```

# Sample data

We have released a sample data set to test this code on.
You can find it in a [Zenodo repository](https://zenodo.org/record/3749838#.XpR9pZROm00),
with the following [direct download link](https://zenodo.org/record/3749838/files/sample_data.tar?download=1).

YOu should download this to your computing environment and untar it.
```bash
tar -xvpf sample_data.tar
```

Running `tree sample_data` will show you the following:
```bash
sample_data
|-- expression_count.txt.gz
|-- gencode.v12.txt.gz
|-- geuvadis.asc.h1.tsv.gz
|-- geuvadis.asc.h2.tsv.gz
|-- geuvadis.covariate.txt.gz
|-- geuvadis.library_size.tsv.gz
|-- geuvadis_22_hap1.txt.gz
|-- geuvadis_22_hap2.txt.gz
`-- geuvadis_22_variant_annotation.txt.gz
```

This data uses genotypes from chromosome 22 on the GEUVADIS study, and its observed total read counts.
The allele-specific counts are simulated.
It contains data for about 460 individuals.

## Data formats

All of the files are gzipped text files, containing tabular data.
Only files in these formats are supported at the command line tool.
In a real application, the user can choose between formatting their data into this format,
or implementing their own R script that loads their data and calls the underlying `mixqtl`function.

In the following, we denote by `N` the sample size in the study, and `G` the number of genes. 

**expression count**: the total read count file looks like the following:

`zcat sample_data/expression_count.txt.gz | head | cut -f1-3`

```
gene_list         HG00096      HG00097      ...
ENSG00000257527.1 20	       30.000002
ENSG00000151503.7 2798.000056  5320.000144
ENSG00000254681.2 1747.486713  8757.582199
ENSG00000228477.1 7636.555176  10225.760742
...
```
i.e. it is a table where the first column `gene_list` contains a unique id for the gene,
and each column is an individual with a unique ID. 
Each row is the expression of a gene across individuals in the study.
This same format applies to to the allele-specific count files (`geuvadis.asc.h1.tsv.gz` and `geuvadis.asc.h2.tsv.gz`).
It is assumed that no data is missing. 
A file with total read count, and two files with allele-specific counts, must be provided.


**covariate file**:

`zcat sample_data/geuvadis.covariate.txt.gz | head | cut -f1-3`:

```bash
ID          NA06984    NA06989     ...
Gender      1          2
peerFactor1 0.0460818  0.0465525
peerFactor2 0.0289072  -0.0439053
peerFactor3 0.0422907  -0.00657513
...

```

*Note*: if you'd like to use PEER factors as covariates (to identify hidden confounders in expression data), we suggest performing PEER analysis on the matrix with `log (total count / library size)` as entry where the zero counts are imputed (*e.g.* via `impute::impute.knn` in `R`).

**gene annotation file**: a gene annotation file is necessary mostly for specifying each gene's coordinates.
```bash
gene_id           gene_name    gene_type  chromosome start end   strand
ENSG00000223972.4 DDX11L1      pseudogene 1          11869 14412 +
ENSG00000227232.3 WASH7P       pseudogene 1          14363 29806 +
ENSG00000243485.1 MIR1302-11   antisense  1          29554 31109 -
...
```

The `gene_type` column is currently ignored.

**library size**: a table containing the library size for each individual:

`zcat sample_data/geuvadis.library_size.tsv.gz | head | cut -f1,2`

```bash
indiv	lib_size
HG00096	47565992.575106
HG00097	76248825.436949
HG00099	37123127.648802
HG00100	42715905.904475
```

**variant annotation**: a table containing coordinates and unique id for each variant.
`zcat sample_data/geuvadis_22_variant_annotation.txt.gz | head`:

```
variant         chromosome position non_effect_allele effect_allele
snp_22_16050408 22         16050408 T                 C
snp_22_16050612 22         16050612 C                 G
snp_22_16050678 22         16050678 C                 T
... 
```
Allele information is currenty being ignored.

**haplotypes genotypes**: One file per haplotype is required. Each file must contain a table
specifying, in one column per individual, and one row per variant, the count of alternate/effect allele
at that haplotype.
```bash
variant         HG00105 HG00107	HG00115 ...
snp_22_16050408 NA      0       1
snp_22_16050612 1       NA      0
snp_22_16050678 0       1       1
snp_22_16050984 0       0       0
...
```
The first column lists a unique variant id, all of the others are individuals.
Data can be missing (marjed with `NA`). 
All `NA` will be replaced with a value of `0.5` for the sake of computation.
If this behavior is undesired, the user must impute missing data according to their application's needs.

The sample data contains only variants from chromosome 22.
A user can have data from all autosomes in the haplotype files, or just one chromosome.
The script will run for every gene with available variant data, and skip the rest.
We typically ran `mixqtl` by chromosome, so that we can parallelize the jobs in an HPC cluster accordingly.

### haplotype genotype

We provide a python-based script to convert from vcf genotypes to this script's supported format in this repository,
[parse_vcf.py](https://github.com/hakyimlab/mixqtl/blob/master/scripts/parse_vcf.py). 
It depends on python 3, `cyvcf2`, and can be run like so:
```bash
wget https://www.ebi.ac.uk/arrayexpress/files/E-GEUV-1/GEUVADIS.chr22.PH1PH2_465.IMPFRQFILT_BIALLELIC_PH.annotv2.genotypes.vcf.gz

python [path-to-mixqtl-repository]/scripts/parse_vcf.py \
-vcf GEUVADIS.chr22.PH1PH2_465.IMPFRQFILT_BIALLELIC_PH.annotv2.genotypes.vcf.gz \
-output_prefix converted/geuvadis_
```

This will take any vcf, and generate the appropriate haplotype genotype files,
one file per chromosome.

# Running mixQTL with sample data

In the following, assume that:
- `DATA` is an environment variable pointing to the unpacked sample data. e.g. `export DATA=home/you/mixqtl/sample_data`.
- `MIXQTL` is an environment variable pointing to the local copy of the repository, such as `export MIXQTL=/home/you/mixqtl/mixqtl`.

You can run `mixqtl` from the command line like so:

```bash
Rscript $MIXQTL/scripts/run_mixqtl.R \
-library_size $DATA/geuvadis.library_size.tsv.gz \
-variant_annotation $DATA/geuvadis_22_variant_annotation.txt.gz \
-window 1000000 \
-haplotype_1 $DATA/geuvadis_22_hap1.txt.gz \
-haplotype_2 $DATA/geuvadis_22_hap2.txt.gz \
-covariates $DATA/geuvadis.covariate.txt.gz \
-expression_annotation $DATA/gencode.v12.txt.gz \
-expression_total_count $DATA/expression_count.txt.gz \
-expression_count_1 $DATA/geuvadis.asc.h1.tsv.gz \
-expression_count_2 $DATA/geuvadis.asc.h2.tsv.gz \
-output mixqtl.txt.gz
```

This takes about 10gb of ram, and 1 hour in a 3Mhz processor.

The output is a gzipped text file with tabular data 
(this scripts only outputs gzipped results, even if the user supplies a file name with different extension).
For every gene, it contains all results for variants in the cis-window `[transcription start site -window, transcription end site + window]`.

Columns are:
- **gene**: gene ID (in our sample data, Ensembl ID)
- **gene_name**: gene name (in our sample data, HUGO name). Extracted from expression annotation file.
- **variant**: id of the variant.
- **pval.trc**: p-value of QTL association between variant and total read count.
- **stat.trc**:  association score (either `z-val` or `t-stat`, see next column) between variant and total read count.
- **stat_type.trc**:  type of statistic used for the variant's effect size to trc, either `z-val` or `t-stat`.
- **bhat.trc**: effect size of variant on total read count.
- **se.trc**: standard error of effect size in trc
- **pval.asc**: p-value of QTL association between variant and allele-specific count.
- **stat.asc**: association score (either `z-val` or `t-stat`, see next column) between variant and allele-specific count.
- **stat_type.asc**: type of statistic used for the variant's effect size to allele-specific count, either `z-val` or `t-stat`
- **bhat.asc**: effect size of variant on allele-specific count
- **se.asc**: standard error of previous effect size
- **pval.meta**: meta-analysis p-value of trcQTL and ascQTL.
- **stat.meta**: association score of meta-analysis
- **bhat.meta**: effect size of meta-analysis
- **se.meta**: standard error of previous effect size
- **method.meta**: type of meta-analysis. It can be `trc `asc` or `meta`.
    - `trc`: the `asc`association was missing or non-computable, so `trc` results are reported as metaanalysis result.
    - `asc`: the `trc`association was missing or non-computable, so `asc` results are reported as metaanalysis result.
    - `meta`: `trc` and `asc` are available and were meta-analyszed to produce an overall association.

## command line argument specification

- **-output**: path where results will be saved to. If within a subfolder, subfolder must exist.
- **-trc_cutoff**: (type="integer", default=20), observations (individual-variant pairs) below this threshold will be discarded. 
- **-asc_cutoff**: (type="integer", default=5), observations (individual-variant pairs) below this threshold will be discarded.
- **-weight_cap**: (type="double", default=100), `min(weight_cap, floor(sample_size / 10))` will be used as a proportionality factor `WC`, 
so that when performing harmonic sum of allele-specific counts from each haplotype, weights are capped at `min(weight)*WC` 
- **-asc_cap**: (type="integer", default=5000), allele-specific count observations higher than this cap will be dropped
- **-window**: (type="integer", default=1000000), allows definition of cis-window for a gene as `[transcription start size - window, transcription start size + window]`
- **-library_size**: path to file with library size
- **-variant_annotation**: path to variant annotation file
- **-haplotype_1**: path to genotypes of haplotype 1
- **-haplotype_2**: path to genotypes of haplotype 2
- **-covariates**: path to covariate data
- **-expression_annotation**: path to annotation of expression entries (genes)
- **-expression_total_count**: path to file with total read count
- **-expression_count_1**: path to file with counts of allele-specific expression from haplotype 1 
- **-expression_count_2**: path to file with counts of allele-specific expression from haplotype 2


# Conclusions

In this article we describe how to run mixQTL on example data.
We explain the formats necessary for  an application, and explain the command line interface.

For technical users with GPU-enabled computation, a separate tensorQTL implementation is available.



