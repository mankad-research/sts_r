## Post-estimation functions and S3 methods.

## sts 1.6's heldoutLikelihood(), kept verbatim as the reference
heldout16 <- function(object, missing) {
  mv <- object$mv; kappa <- object$kappa; alpha <- object$alpha
  K <- (1 + ncol(alpha)) / 2
  heldout <- vector(length = length(missing$index))
  expeta <- exp(cbind(alpha[, 1:(K - 1)], 0)); theta <- expeta / rowSums(expeta)
  alpha_s <- alpha[, 1:K + K - 1]
  for (i in 1:length(missing$index)) {
    docid <- missing$index[i]; words <- missing$docs[[i]][1, ]
    full_kappa <- exp(mv + kappa$kappa_t + kappa$kappa_s %*% diag(alpha_s[docid, ]))
    beta <- t(apply(full_kappa, 1, function(m) m / colSums(full_kappa)))
    probs <- theta[docid, ] %*% t(beta)[, words]
    probs <- rep(probs, missing$docs[[i]][2, ])
    heldout[i] <- mean(log(probs))
  }
  mean(heldout, na.rm = TRUE)
}

heldout_fit <- function() {
  if (is.null(.sts_test_cache$heldout)) {
    cp <- gad_corpus()
    ho <- make.heldout(cp$documents, cp$vocab, seed = 1); ho$meta <- cp$meta
    set.seed(5)
    f <- suppressWarnings(sts(~ treatment * pid_rep, ~ noTreatment, ho, K = 3, maxIter = 4, verbose = FALSE))
    .sts_test_cache$heldout <- list(fit = f, ho = ho)
  }
  .sts_test_cache$heldout
}

test_that("heldoutLikelihood() matches sts 1.6 and does not overflow", {
  h <- heldout_fit()
  new <- heldoutLikelihood(h$fit, h$ho$missing)
  expect_equal(new$expected.heldout, heldout16(h$fit, h$ho$missing), tolerance = 1e-12)
  expect_length(new$doc.heldout, length(h$ho$missing$index))
  expect_equal(new$ntokens, vapply(h$ho$missing$docs, function(d) sum(d[2, ]), numeric(1)))
  ## coefficients large enough to overflow exp(): 1.6 gives NaN, 1.7 a finite value
  big <- h$fit
  big$mv <- big$mv + 800
  expect_true(is.nan(suppressWarnings(heldout16(big, h$ho$missing))))
  expect_true(is.finite(heldoutLikelihood(big, h$ho$missing)$expected.heldout))
})

test_that("topic-word summaries use a stable normalisation", {
  f <- gad_fit()
  b <- sts:::.sts_beta(f, sts:::.sts_alpha_s(f))
  expect_equal(colSums(b), rep(1, 3), tolerance = 1e-12)
  ## the same distributions as 1.6's exp-then-normalise computation
  a <- colMeans(f$alpha[, 3:5])
  e <- exp(f$mv + f$kappa$kappa_t + f$kappa$kappa_s %*% diag(a))
  expect_equal(b, sweep(e, 2, colSums(e), "/"), tolerance = 1e-12)
  ## and stay finite where that computation overflows
  big <- f; big$mv <- big$mv + 800
  expect_true(all(is.finite(sts:::.sts_beta(big, a))))
  expect_output(printTopWords(big), "Topic 1 Avg")
  expect_true(all(is.finite(topicExclusivity(big))))
})

test_that("coef() on an STS fit returns the labelled Gamma", {
  f <- gad_fit()
  g <- coef(f, standardize = FALSE)
  expect_identical(unname(g), unname(f$gamma))
  ## by default the sentiment-discourse columns are standardized
  s <- sqrt(apply(f$mu[3:5, ], 1, var) + diag(f$sigma)[3:5])
  expect_equal(unname(coef(f, "sentiment")), unname(sweep(f$gamma[, 3:5], 2, s, "/")))
  expect_identical(coef(f, "prevalence"), coef(f, "prevalence", standardize = FALSE))
  expect_error(coef(f, standardize = NA), "TRUE or FALSE")
  expect_identical(rownames(g), c("(Intercept)", "treatment", "pid_rep", "treatment:pid_rep"))
  expect_identical(colnames(coef(f, "prevalence")), c("Topic 1 prevalence", "Topic 2 prevalence"))
  expect_identical(ncol(coef(f, "sentiment")), 3L)
  expect_output(print(f), "estimates are from iteration")
  expect_true(is.call(f$call))
})

test_that("estimateRegns() returns an STSRegns object with working methods", {
  f <- gad_fit(); cp <- gad_corpus()
  set.seed(9)
  r <- estimateRegns(f, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50)
  expect_s3_class(r, "STSRegns")
  expect_length(r, 6)
  expect_identical(names(r)[c(1, 4)], c("Topic 1 prevalence", "Topic 1 sentiment"))
  ## still usable as the plain list of tables sts 1.6 returned
  expect_identical(colnames(r[[1]]), c("Estimate", "Std. Error", "t value", "Pr(>|t|)"))
  expect_identical(rownames(r[[1]]), c("Intercept", "treatment", "pid_rep", "treatment:pid_rep"))
  expect_output(printRegnTables(r, topics = 2), "Topic 2 sentiment")
  expect_output(print(r), "Topic 3 prevalence")

  cf <- coef(r)
  expect_equal(dim(cf), c(4, 6))
  expect_equal(cf[, "Topic 2 sentiment"], r[["Topic 2 sentiment"]][, "Estimate"])
  expect_equal(dim(coef(r, topic = 1, type = "sentiment")), c(4, 1))

  V <- vcov(r, topic = 2, type = "prevalence")
  expect_equal(dim(V), c(4, 4))
  expect_equal(sqrt(diag(V)), r[["Topic 2 prevalence"]][, "Std. Error"])
  expect_length(vcov(r), 6)

  ci <- confint(r, topic = 1, type = "sentiment", level = 0.9)
  tab <- r[["Topic 1 sentiment"]]
  q <- qt(0.95, nrow(f$alpha) - 4)
  expect_equal(unname(ci[, 1]), unname(tab[, 1] - q * tab[, 2]))
  expect_identical(colnames(ci), c("5 %", "95 %"))
  expect_equal(dim(confint(r, parm = "treatment", topic = 1, type = "prevalence")), c(1, 2))
  expect_length(confint(r), 6)

  d <- as.data.frame(r)
  expect_equal(nrow(d), 24)
  expect_setequal(unique(d$type), c("prevalence", "sentiment"))
  expect_equal(d$estimate[d$topic == 3 & d$type == "sentiment"], unname(cf[, "Topic 3 sentiment"]))

  ## prevalence draws are topic proportions: intercepts sum to one across topics
  expect_equal(sum(cf["Intercept", 1:3]), 1, tolerance = 0.02)
})

## The fit with topic k's sentiment-discourse rescaled by cc: the direction
## along which the bound is flat.
rescale_topic <- function(f, k, cc) {
  K <- (ncol(f$alpha) + 1) / 2; j <- K - 1 + k
  d <- rep(1, ncol(f$alpha)); d[j] <- cc
  f$alpha[, j] <- f$alpha[, j] * cc
  f$kappa$kappa_s[, k] <- f$kappa$kappa_s[, k] / cc
  f$gamma[, j] <- f$gamma[, j] * cc
  f$mu[j, ] <- f$mu[j, ] * cc
  f$sigma <- f$sigma * outer(d, d)
  f$sigma_inv <- f$sigma_inv / outer(d, d)
  f
}

test_that("standardized sentiment-discourse coefficients do not depend on the unidentified scale", {
  f <- gad_fit(); cp <- gad_corpus()
  set.seed(3); r <- estimateRegns(f, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50)
  set.seed(3); r0 <- estimateRegns(f, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50, standardize = FALSE)
  expect_true(attr(r, "standardized")); expect_false(attr(r0, "standardized"))
  s <- attr(r, "scale")
  expect_equal(unname(s), sqrt(apply(f$mu[3:5, ], 1, var) + diag(f$sigma)[3:5]))
  expect_equal(unname(attr(r0, "scale")), rep(1, 3))
  ## prevalence unchanged; sentiment estimates and standard errors divided by the scale; t and p unchanged
  expect_equal(coef(r, type = "prevalence"), coef(r0, type = "prevalence"))
  expect_equal(unname(coef(r, type = "sentiment")), unname(sweep(coef(r0, type = "sentiment"), 2, s, "/")))
  for (k in 4:6) expect_equal(r[[k]][, 3:4], r0[[k]][, 3:4])
  expect_output(print(r), "standardized: in standard deviations")
  ## rescaling a topic (the bound is flat in this direction) changes the raw
  ## coefficients by the factor and leaves the standardized ones unchanged
  f2 <- rescale_topic(f, 2, 7)
  set.seed(3); r2 <- estimateRegns(f2, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50)
  set.seed(3); r20 <- estimateRegns(f2, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50, standardize = FALSE)
  expect_equal(coef(r2), coef(r), tolerance = 1e-10)
  expect_equal(coef(r20, topic = 2, type = "sentiment"), 7 * coef(r0, topic = 2, type = "sentiment"), tolerance = 1e-10)
  expect_equal(coef(f2), coef(f), tolerance = 1e-12)
  expect_error(estimateRegns(f, ~ treatment, cp, standardize = "yes"), "TRUE or FALSE")
  ## fits without fitted means fall back to the spread of the estimates
  f3 <- f; f3$mu <- NULL
  expect_warning(s3 <- sts:::.sentiment_scale(f3), "no fitted means")
  expect_equal(unname(s3), unname(apply(f$alpha[, 3:5], 2, sd)))
})

test_that("estimateRegns() draws with the average variational covariance, as stm does", {
  f <- gad_fit(); cp <- gad_corpus(); D <- nrow(f$alpha)
  S <- sts:::.regns_sigma(f)
  ## Sigma = (crossprod(alpha - mu) + sum_d Upsilon_d) / D, so this is the
  ## average of the documents' covariances (stm's "Global" approximation)
  expect_equal(S, f$sigma - crossprod(f$alpha - t(f$mu)) / D)
  expect_gt(min(eigen(S, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_gt(min(eigen(f$sigma - S, symmetric = TRUE, only.values = TRUE)$values), -1e-10)
  ## the prior covariance of sts <= 1.7.0 overstates the uncertainty
  set.seed(9); r <- estimateRegns(f, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50)
  old <- options(sts.regnsSigma = "prior"); on.exit(options(old))
  expect_identical(sts:::.regns_sigma(f), f$sigma)
  set.seed(9); r0 <- estimateRegns(f, ~ treatment * pid_rep, cp, nsims = 5, nsims_se = 50)
  se <- function(x) sapply(x, function(t) t[, "Std. Error"])
  expect_lt(mean(se(r)), mean(se(r0)))
  options(sts.regnsSigma = "bad")
  expect_error(estimateRegns(f, ~ treatment, cp), "sts.regnsSigma")
})

test_that("functions reject objects that are not STS fits", {
  cp <- gad_corpus()
  expect_error(printTopWords(list(a = 1)), "must be a model fitted by sts")
  expect_error(heldoutLikelihood(cp, list()), "must be a model fitted by sts")
  expect_error(estimateRegns(cp, ~ treatment, cp), "must be a model fitted by sts")
  expect_error(topicExclusivity(1:3), "must be a model fitted by sts")
  f <- gad_fit()
  expect_error(estimateRegns(f, ~ treatment, list(meta = cp$meta[1:10, ])), "rows but the model has")
  expect_error(findRepresentativeDocs(f, rep("a", 341), topic = 7), "single topic number")
  expect_error(findRepresentativeDocs(f, c("a", "b"), topic = 1), "has 2 elements")
  expect_error(printRegnTables(list(1, 2, 3)), "returned by estimateRegns")
  expect_error(heldoutLikelihood(f, list(index = 1)), "make.heldout")
})
