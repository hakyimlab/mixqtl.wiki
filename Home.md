Welcome to the `mixqtl` wiki!

mixQTL, mixFine, and mixPred form a suite of methods that perform cis-QTL, fine-mapping, and prediction of gene expression traits integrating total read count and allele-specific expression. They leverage a log-linear modeling of read counts to accelerate the calculation.

There are three main R functions that perform the necessary calculations: `mixqtl`, `mixfine`, and `mixpred`. 

Here we provide a command line tool that takes phased genotypes, total, and allele specific read countsto  run mixQTL analysis across the full transcriptome. A tutorial can be found [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool) with explanation of input formats, output formats and command-line arguments.



This repository hosts the R package that ship you with the mixQTL, mixFine, and mixPred implementations in R, which process one gene at a time.

* If interested in using **`mixqtl` functionalities in `R`**, check [here](https://github.com/hakyimlab/mixqtl/wiki/Quick-Start-on-using-R-functions-in-mixqtl) for a quick start.