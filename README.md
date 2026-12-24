## sts: An R Package for the Structural Topic and Sentiment-Discourse Model

Authors: [Shawn Mankad](https://mankad-research.github.io/) and [Li Chen](https://business.cornell.edu/faculty-research/faculty/lc785/)

Please email all comments/questions to smankad [AT] ncsu.edu

[CRAN Version](https://CRAN.R-project.org/package=sts)

### Summary

This repository will host the development version of the package.  It is also available on CRAN. It estimates the Structural Topic and Sentiment-Discourse Model that was developed in [Chen and Mankad (2025)](https://pubsonline.informs.org/doi/10.1287/mnsc.2022.00261). 

The package currently includes functionality to:
* prepare raw text for analysis (`textProcessor()`, `prepDocuments()`, `make.heldout()`)
* estimate Structural Topic and Sentiment-Discourse Models
* calculate covariate effects on latent topic prevalence and sentiment-discourse
* create the main plots and tables for the estimation results

As of version 1.6, sts no longer requires the [stm](https://github.com/bstewart/stm) package: the initialization routines and text-preparation helpers that sts previously borrowed from stm are now included in sts itself.

### What's new in 1.7 to 1.7.2

* **Much faster estimation.** The E-step runs in C++ with a per-document cost that depends on the document's distinct words rather than the vocabulary; the log-partition functions can be tabulated and interpolated (`logZ`); the kappa M-step has a dedicated Poisson-lasso solver; and the E-step, M-step and initialization run in parallel (`cores`), with results identical for any number of threads.
* **Convergence.** `sts()` reports the approximate ELBO of Chen and Mankad (2025, Proposition 1), stops when the best bound has stopped improving over a window of iterations (`patience`), and returns the iterate with the highest bound. The bound is not monotone for this model; see the vignette.
* **Standardized coefficients.** `estimateRegns()` and `coef()` report sentiment-discourse effects in standard deviations of each topic's sentiment-discourse values (`standardize = FALSE` for the model's own scale), because the scale of those values is not identified.
* **The kappa update.** Each kappa update is an exponential smoothing of the M-step solutions, with weight 0.4 on the new one since 1.7.2 (0.5 before), which fit held-out data better in our comparisons.
* **Reproducibility.** The anchor-word initialization is solved to convergence, so it is the same on every platform. Settings that reproduce sts 1.6 fits are given in `NEWS.md` and the vignette.

See [NEWS.md](NEWS.md) for the full list of changes.

### Quick Start
```
library(sts)
temp <- textProcessor(documents = gadarian$open.ended.response, metadata = gadarian)
out <- prepDocuments(temp$documents, temp$vocab, temp$meta)
out$meta$noTreatment <- ifelse(out$meta$treatment == 1, -1, 1)
fit <- sts(~ treatment*pid_rep, ~ noTreatment, out, K = 3)
printTopWords(fit)
regns <- estimateRegns(fit, ~ treatment*pid_rep, out)
printRegnTables(regns, topics = 1)
```
Add `cores = 2` (or more) to `sts()` to use several threads.

### Installation Instructions
Assuming you already have R installed (if not see https://www.r-project.org/),
to install the CRAN version, simply use:
```
install.packages("sts")
```

You can install the most recent development version using the devtools package. The package contains C++ code, so installing from GitHub needs a compiler toolchain (Rtools on Windows, the Xcode command line tools on macOS) and GNU make.  First you have 
to install devtools using the following code.  Note that you only have to do this once
```  
if(!require(devtools)) install.packages("devtools")
```   
Then you can load the package and use the function `install_github`

```
library(devtools)
install_github("mankad-research/sts_r",dependencies=TRUE)
```

Note that this will install all the packages suggested and required to run the sts package.  It may take a few minutes the first time, but this only needs to be done on the first use.  In the future you can update to the most recent development version using the same code. 

### Acknowledgements
We want to thank our research assistant Nala Peng for her help in translating our original R code to C++.

Our work, both the implementation and the theoretical development, builds on the foundational [stm](https://github.com/bstewart/stm) package by Margaret Roberts, Brandon Stewart and Dustin Tingley. Portions of their MIT-licensed code are adapted in sts (see `inst/COPYRIGHTS`).
