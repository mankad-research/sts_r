# sts 1.7.2

## Changes that affect results

* **The weight of the kappa update.** The kappa update is a weighted average
  of the new lasso solution and the previous kappa, that is, an exponential
  smoothing of all M-step solutions so far. Its weight on the new solution is
  now 0.4 instead of the half-step 0.5 of sts 1.1 to 1.6 and 1.7.1. In our
  comparisons on four corpora (held-out splits at K = 10 and 25) the smaller
  weight gave better held-out fit in most fits, at about the same number of
  iterations. `options(sts.kappaDamping = 0.5)` restores the half-step (the
  option is the weight on the previous kappa), and `options(sts.kappaDamping
  = 0)` gives 1.7.0's undamped update.

To reproduce an sts 1.6 fit, the recipe of 1.7.1 below still applies; it
sets `sts.kappaDamping = 0.5` explicitly.

# sts 1.7.1

## Changes that affect results

* **The kappa update is damped again.** At each M-step kappa is set to the
  average of the new lasso solution and the previous kappa (a half-step), as
  in sts 1.1 to 1.6; the first update, at initialization, averages with
  zero. 1.7.0 used the lasso solution alone. Neither update maximizes the
  bound (the lasso maximizes a penalized Poisson approximation of it), and
  with the corrected bound below the damped update reached a higher bound
  and better held-out fit on larger corpora in our comparisons.
  `options(sts.kappaDamping = 0)` gives 1.7.0's update.
* **Standardized sentiment-discourse coefficients.** `estimateRegns()` and
  `coef()` now report the sentiment-discourse coefficients in standard
  deviations of each topic's sentiment-discourse values under the fitted
  prior, sqrt(Var_d(mu_dk) + Sigma_kk). The bound does not identify the
  scale of a topic's values (multiplying them by c and dividing the topic's
  kappa_s by c, with Gamma and Sigma rescaled to match, changes neither the
  bound nor any word distribution); the scale is set only by the lasso
  penalty and by where the fit stops, separately for each topic. Raw
  coefficients therefore cannot be compared across topics or fits by their
  size, while standardized ones do not depend on the scale. Signs, t values
  and p values are the same either way. `standardize = FALSE` gives the
  model's scale, as before; the divisors are in `attr(x, "scale")`, and
  `printRegnTables()` says when the tables are standardized.
* **Bug fix: the reported bound.** The bound reported in `elbo`, and used by
  the stopping rule and to choose the returned iterate, now matches the
  approximate ELBO of Chen and Mankad (2025, Management Science,
  Proposition 1): for each document, f(alpha_d) - (1/2) log det(-H_d) -
  (1/2) log det(Sigma), where H_d is the Hessian of the document objective
  at its mode. Earlier releases used f(alpha_d) + (1/4) log det(-H_d) -
  (1/2) log det(Sigma), which is not the Laplace approximation of the ELBO
  and grows without limit as Sigma shrinks. The estimates at any given
  iteration are unchanged, but the reported values, the iteration at which a
  fit stops and the iterate it returns can differ. `diagnostics$elboLap` is
  the new Laplace term; `options(sts.bound = "1.6")` restores the old one.
* **Stopping rule.** A fit now stops when the best bound so far has improved
  by less than `convTol` (relative) over the last `patience` iterations
  (default now 20), and returns the iterate with the highest bound. 1.7.0
  stopped when a single iteration changed the bound by less than `convTol`,
  or after `patience` consecutive decreases. The bound is not monotone for
  this model, because the kappa step works on a penalized approximation of
  it with the penalty re-selected by AIC; a test on a single iteration then
  stops wherever one step happens to be small. The per-iteration warning
  about a decrease is gone, and `allow.neg.change = TRUE` still gives 1.6's
  rule (stop at the first decrease, return the last iterate).
* **Accuracy of the interpolated log-partition functions.** With
  `logZ = "interpolated"` or `"auto"`, each topic's table now has its own
  step, min(`logZSpacing`, 0.1 / S_k), where S_k is the largest |kappa_s| of
  topic k. The interpolation error depends on the step only through
  h S_k, and S_k can grow large when a rare word's coefficient grows on a
  small corpus; 1.7.0 used one step for all topics and could then be
  inaccurate at the level that matters for the stopping rule. `logZ =
  "auto"` now decides for each topic at every E-step whether to tabulate it
  or sum exactly. `options(sts.logZMaxhS = 0)` restores the 1.7.0 spacing.
* **`estimateRegns()` draws with stm's covariance.** The document-level
  variables are now drawn with the average of the documents' variational
  covariances (stm's "Global" approximation in `estimateEffect()`), rather
  than with `sigma`, the prior covariance, which also contains the spread of
  the documents around their fitted means and overstated the uncertainty.
  Standard errors are typically smaller. The sentiment-discourse estimates
  change only by simulation noise; the prevalence estimates also move,
  typically by a fraction of a standard error, because their draws pass
  through the softmax. `options(sts.regnsSigma = "prior")` restores the old
  draws.

To reproduce an sts 1.6 fit, use `kappaSolver = "glmnet"`, `logZ = "exact"`,
`allow.neg.change = TRUE`, `maxIter = 100` and
`options(sts.recoverL2 = "expgrad", sts.bound = "1.6")`.

## Package

* `esthcpp()`, `lgaecpp()` and `lpbdcpp()`, the R-callable C++ routines of
  sts 1.6's E-step, are no longer exported; nothing in the package calls
  them, and the tests keep them as reference implementations.
* `diagnostics` has a new column, `ncholfix`: the number of documents whose
  negative Hessian at the E-step's optimum was not positive definite and was
  repaired (by 1.6's diagonal fix-up) before inversion.
* The internal diagnostic `options(sts.traceBound = TRUE)` evaluates the
  bound after each M-step update with the same log-partition backend as the
  E-step.
* New tests for text preparation, the `"stm"` initialization,
  `topicSemanticCoherence()`, `findRepresentativeDocs()`,
  `plotRepresentativeDocs()` and the standardized coefficients. The
  benchmark script (`benchmarks/`, not in the package build) gains
  time-to-solution, matched-estimator, ablation and large-K parts.
* The vignette has been rewritten for 1.7.1: the model, the workflow on the
  Gadarian data, convergence and the stopping rule, the estimation settings,
  and how to reproduce earlier releases. Its source is in
  `vignettes/source/`.

# sts 1.7

Version 1.7 makes estimation much faster; changes the kappa update, the
anchor-word initialization and the stopping defaults; and fixes the prevalence
tables of `estimateRegns()`. Results differ from sts 1.6; see "Changes that
affect results" below.

## Speed

Estimation is much faster, most of all on large corpora and vocabularies.

* The per-document E-step runs in C++ (`src/estep.cpp`). The three sums over
  the vocabulary it needs are each topic's log-partition function and its first
  two derivatives, so the cost per document falls from O(V K) to O(n_d K),
  where n_d is the number of distinct words in the document. BFGS is a port of
  R's own `optim()` code, so the optimizer is unchanged.
* New argument `logZ` (`"auto"`, `"exact"`, `"interpolated"`): the
  log-partition functions can be tabulated once per E-step and interpolated
  with quintic Hermite polynomials (`logZSpacing`, default 0.01; `logZMargin`,
  default 2). At the default spacing the error is far below the effect of
  floating-point reassociation; values outside the table are computed exactly.
  `"auto"` uses interpolation when it is cheaper.
* The kappa M-step uses a dedicated Poisson-lasso solver (`src/poislasso.cpp`)
  instead of one `glmnet()` call per word. It reproduces glmnet's lambda grid,
  both of its path-truncation rules and AIC selection, has a closed form when
  `initializationVar` has two levels, and solves each problem to a tighter
  tolerance than glmnet's default. `kappaSolver = "glmnet"` keeps the old path.
* The spectral initialization (anchor words) runs in C++ and needs a fraction
  of the memory.
* New argument `cores`: the E-step, the M-step and the initialization run in
  parallel with RcppParallel. Results are identical for any number of threads.
  The default is `getOption("sts.cores", 1L)`.
* New argument `estepOptimizer = "newton"`: a Newton E-step with the exact
  Hessian, faster than BFGS with `logZ = "exact"` (but not with
  interpolation). BFGS remains the default.

## Changes that affect results

* **Convergence.** sts 1.6 stopped at the first decrease of the approximate
  ELBO and returned the last iterate. The bound is not monotone for this model
  (the lasso penalty is re-selected by AIC at every iteration), so that rule
  often stopped early, one iteration past the best point. sts 1.7 returns the
  iterate with the highest bound and stops after `patience` (default 5)
  consecutive decreases or when the relative change falls below `convTol`.
  `allow.neg.change = TRUE` restores the old stopping rule. New components
  `bestIter` and `diagnostics` (the bound's data-fit and Laplace terms and the
  changes in alpha and kappa at each iteration).
* **Defaults `maxIter = 500` (was 100) and `patience = 5` (was 1).** With the
  faster estimation, fits can run to convergence, so the estimates are those
  of a converged fit rather than of wherever the cap fell. `sts()` now warns
  when it stops at `maxIter`, and the fit has a `converged` component. With
  `patience = 1`, a single dip in the (non-monotone) bound could end a fit
  early.
* **Kappa update.** sts 1.1 to 1.6 replaced kappa by the average of the new
  estimate and the previous one at each M-step. This half-step is not part of
  the method of Chen and Mankad (2025) and meant the M-step did not maximize
  the bound; it has been removed. (Restored in 1.7.1; see there.)
* **`estimateRegns()` prevalence tables (bug fix).** When simulated topic
  proportions were formed, the reference topic's logit was set to 1 instead of
  0, inflating topic K's proportion and biasing all prevalence estimates. Fixed;
  sentiment-discourse tables were not affected. Prevalence results from earlier
  versions should be recomputed.
* **Anchor-word initialization.** The RecoverL2 step of the spectral
  initialization (`initialization = "anchor"`, the default) finds, for each
  word, the weights on the simplex that best reconstruct its co-occurrence row
  from the anchor words. stm and sts 1.1 to 1.6 solved this by exponentiated
  gradient with a fixed step of 50. That iteration is stable only for steps
  below about K / (largest eigenvalue of the anchor rows' Gram matrix), which
  depends on the corpus. On small vocabularies the step can be far above
  that limit: the iterates then oscillate until the iteration cap, and a
  rounding-level change in the inputs can change the weights completely, so
  the initialization is neither the least-squares solution nor the same on
  different platforms. On larger vocabularies the old solver converges but
  stops short of the minimum. sts 1.7 solves each problem to convergence
  (projected gradient with exact projection onto the simplex), reaching at
  least as good a fit for every word and the same initialization on every
  platform. Fitted models differ from 1.6, and the final fit is not
  necessarily better: a converged initialization is a different starting
  point. `options(sts.recoverL2 = "expgrad")` restores the old solver.
* **Kappa M-step path truncation.** glmnet stops a lambda path when the
  deviance ratio exceeds 0.999 or when it has improved by less than a
  relative 1e-4 over the last four points. The C++ solver applied only the
  first rule, so on some words it searched further down the path than glmnet
  and AIC could select a point glmnet never reaches. It now applies both.
* The M-step solver and the log-partition interpolation change results in the
  last digits. Because AIC selection is discontinuous at near-ties, such
  differences (and differences between platforms) occasionally change the
  penalty chosen for a word; fitted topics and regression coefficients are
  essentially unaffected.

To reproduce an sts 1.6 fit (up to floating-point reassociation, and on the
same platform), use `kappaSolver = "glmnet"`, `logZ = "exact"`,
`allow.neg.change = TRUE`, `maxIter = 100` and
`options(sts.kappaDamping = 0.5, sts.recoverL2 = "expgrad")`.

## Removed and deprecated

* `kappaEstimation = "adjusted"` has been removed: it fitted worse than
  `"lasso"` on held-out data in every comparison we ran. It now gives a warning
  and uses `"lasso"`.
* `parallelize` is deprecated in favour of `cores`; `parallelize = TRUE` gives a
  warning and uses `cores = parallel::detectCores() - 1`. The foreach and
  doParallel dependencies have been dropped.

## New methods and functions

* `estimateRegns()` returns an object of class `"STSRegns"` (still the same
  list of tables, now named) with `print()`, `coef()`, `vcov()`, `confint()`
  and `as.data.frame()` methods. It is much faster on large corpora. New
  arguments `nsims` and `nsims_se`. Results depend on the random seed and the
  random stream differs from earlier versions.
* `coef()` for fitted models returns the labelled regression coefficients
  (Gamma); `print()` reports the iterations used and the iterate returned. The
  fit stores the matched call, and `runtime` now includes initialization.

## Bug fixes and robustness

* `heldoutLikelihood()`, `printTopWords()`, `plot()`, `topicExclusivity()`,
  `topicSemanticCoherence()`, `findRepresentativeDocs()` and `esthcpp()` no
  longer overflow for large coefficients (they returned `Inf` or `NaN`), and
  `heldoutLikelihood()` is faster. Results are otherwise unchanged.
* The log-determinant of the covariance matrix no longer underflows to `-Inf`
  for large K.
* Functions that take a fitted model check that they were given one, and
  check their other inputs, with informative errors.
* Compatible with glmnet 5.x, which takes `maxit` and `thresh` in `control`.
  Passing them as top-level arguments now gives a deprecation warning, which
  the `kappaSolver = "glmnet"` path and the STM initialization took for a
  failed fit, refitting the first word of a session with a longer lambda path.

## Package

* A testthat suite covering the numerical components against reference
  implementations and glmnet, thread invariance, and the 1.6 reference fits.
* RcppParallel is a new dependency; GNU make is a system requirement.

# sts 1.6

## Bug fix

* `initialization = "stm"` (including `stmSeed`): the sentiment-discourse
  coefficients `kappa_s` were always initialized to zero, because the STM
  topic coefficients were read where the content-covariate interaction
  coefficients were intended. `kappa_t` and `kappa_s` are now initialized
  from the STM's content-covariate effects (intercept and slope of a
  document-weighted least-squares fit on the centered levels of
  `initializationVar`), which reproduces the STM topic-word distributions
  exactly for a binary `initializationVar`. On the Gadarian example this
  gives a higher final ELBO and faster convergence; fits with
  `initialization = "stm"` will differ from sts 1.5. An informative error is
  now given if `stmSeed` has no content covariate matching
  `initializationVar`.

## Removal of the stm dependency

* The package no longer depends on the stm package, which is scheduled for
  archival on CRAN. Apart from the bug fix above, results are numerically
  identical to sts 1.5 for the same random seed.
  - The spectral (anchor word) initialization used by
    `initialization = "anchor"` (the default) and the STM fit used by
    `initialization = "stm"` are now implemented internally (`R/stmPort.R`,
    `src/stmfuns.cpp`), adapted from stm 1.3.8 (MIT license; the stm authors
    are credited in `Authors@R` and `inst/COPYRIGHTS`).
  - New exported functions `textProcessor()`, `prepDocuments()` and
    `make.heldout()`, ported from stm, so that raw text can be prepared for
    `sts()` and held-out data created without stm.
  - New data set `gadarian` (from stm) used in the examples.
  - A prefit STM model can still be supplied through `stmSeed`.
* `sts()` now gives an informative error for an unknown `initialization`
  value.
* Updated the reference to Chen and Mankad (2025), Management Science 71(7).
* The vignette is now registered through the `R.rsp::asis` engine.
* Added SnowballC (used for stemming in `textProcessor()`) to Imports and
  removed stm, knitr and rmarkdown.

# sts 1.5

* Previous CRAN release.
