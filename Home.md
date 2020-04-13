Welcome to the `mixqtl` wiki!

mixQTL, mixFine, and mixPred form a suite of methods that perform cis-QTL, fine-mapping, and prediction of gene expression traits integrating total read count and allele-specific expression. They leverage a log-linear modeling of read counts to accelerate the calculation.

This repository hosts the R package that ship you with the mixQTL, mixFine, and mixPred implementations in R, which process one gene at a time.
For users who want to perform massive analysis on a set of genes, we also provide R script which lets you run mixQTL from the command-line.

# Tutorial and command-line manual

* For **the command-line tool mapping cis-eQTL**, check [here](https://github.com/hakyimlab/mixqtl/wiki/Example-and-tutorial-of-command-line-tool) for a tutorial, explanation of input formats, output formats and command-line arguments.
* If interested in using **`mixqtl` functionalities in `R`**, check [here](https://github.com/hakyimlab/mixqtl/wiki/Quick-Start-on-using-R-functions-in-mixqtl) for a quick start.