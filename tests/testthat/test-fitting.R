make_counts <- function(n=80L) {
  data_generator(91,c(60,80),n,rbind(c(.2,.35),c(.65,.55)),matrix(.08,2,2),c(.5,.5))$Y
}

test_that("simulation supports fixed depth and mixture weight rounding", {
  mu <- matrix(.3,6,2); nu <- matrix(.05,6,2)
  sim <- data_generator(6,c(100,100),50,mu,nu,rep(1/6,6))
  expect_equal(rowSums(sim$Y),rep(100,50))
  expect_equal(rowSums(sim$P),rep(1,50),tolerance=1e-12)
})

test_that("fitted likelihood and posterior describe the returned parameters", {
  y <- make_counts(); set.seed(7)
  fit <- MixGDM(y,2,threshold=1e-6,stop_cri="loglik_diff",max_iters=300,printinfo=FALSE)
  expect_false(identical(fit$status,"numerical_failure"))
  expect_true(all(diff(fit$logliks)>=-1e-7))
  expect_equal(rowSums(fit$omega),rep(1,nrow(y)))
  expect_true(all(fit$muhat>0 & fit$muhat<1 & fit$nuhat>0))
  recalculated <- FMGDM:::normalize_log_weights(f_GDMs(y,fit$alphahat,fit$betahat,log=TRUE),fit$pihat)
  expect_equal(fit$loglikelihood,recalculated$loglik,tolerance=1e-9)
  expect_equal(fit$omega,recalculated$omega,tolerance=1e-9)
  expect_equal(fit$aic,-2*fit$loglikelihood+2*(2*2*2+1))
})

test_that("zero outer iterations and a single component are well defined", {
  y <- make_counts()
  fit <- MixGDM(y,1,max_iters=0,printinfo=FALSE)
  expect_true(is.finite(fit$loglikelihood) && fit$loglikelihood<0)
  expect_false(fit$converged)
  expect_equal(dim(fit$omega),c(nrow(y),1L))
  expect_equal(fit$loglikelihood,tail(fit$logliks,1))
  y <- cbind(seq_len(20),20:1,0)
  expect_no_error(fit <- MixGDM(y,1,max_iters=5,printinfo=FALSE))
  expect_true(all(is.finite(fit$logliks)))
})

test_that("invalid observations and controls fail before native code", {
  y <- make_counts()
  bad <- y; bad[1,1] <- -1
  expect_error(MixGDM(bad,2),"nonnegative")
  expect_error(MixGDM(y,2,MM_times_min=10,MM_times_max=2),"cannot exceed")
  expect_error(MixGDM(y,2,initial_labels=rep(1,nrow(y))),"all G")
  expect_error(gdm.order(y,2,initial_order=c(1,1,3)),"permutation")
})

test_that("order search caches repeat fits and matches parallel execution", {
  y <- make_counts(50); labels <- rep(1:2,25)
  args <- list(data=y,G=2,ord_times=2,initial_labels=labels,track=FALSE,
               gdmfit.max_iters=30,gdmfit.MM_times_max=100)
  serial <- do.call(gdm.order,c(args,list(cores=1)))
  parallel <- do.call(gdm.order,c(args,list(cores=2)))
  expect_identical(serial$order,parallel$order)
  expect_equal(serial$model$loglikelihood,parallel$model$loglikelihood,tolerance=1e-10)
  expect_equal(serial$fit_count,parallel$fit_count)
  expect_lte(serial$fit_count,5L)
  if(nrow(serial$ords)>2L) expect_gt(serial$cache_hits,0L)
})

test_that("group tuning passes search controls and supports one-component fits", {
  y <- make_counts(40)
  set.seed(4)
  result <- gdm.tunning(y,c(1,2),cores=1,ord_times=1,track=FALSE,
                        gdmfit.max_iters=3,gdmfit.MM_times_max=10)
  expect_length(result,2)
  expect_true(all(vapply(result,function(x)is.finite(x$model$loglikelihood),logical(1))))
})
