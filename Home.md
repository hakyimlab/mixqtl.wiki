Welcome to the `mixqtl` wiki!

mixQTL, mixFine, and mixPred form a suite of methods that perform cis-QTL, fine-mapping, and prediction of gene expression traits integrating total read count and allele-specific expression. They leverage a log-linear modeling of read counts to accelerate the calculation.

There are three main R functions that perform the necessary calculations: `mixqtl`, `mixfine`, and `mixpred`. [Here](https://github.com/hakyimlab/mixqtl/wiki/Quick-Start-on-using-R-functions-in-mixqtl) we explain how to use each of these functions.

For those who prefer to work from the command line, we provide a command line tool that facilitates the performance of mixQTL across the full transcriptome. The tool takes phased genotypes, total, and allele specific read counts to cis-QTL mapping analysis across the full transcriptome. A tutorial can be found [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool) with explanation of input formats, output formats and command-line arguments.

A computationally efficient GPU-based implementation of mixQTL is embedded in the tensorQTL software [here](https://github.com/broadinstitute/tensorqtl)
