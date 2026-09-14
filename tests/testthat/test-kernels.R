test_that("weighted histograms equal direct threshold sums, including zero columns", {
  set.seed(12)
  y <- matrix(rpois(240,4),40,6); y[,2] <- 0
  w <- matrix(runif(120),40,3); w <- w/rowSums(w)
  p <- FMGDM:::prepare_counts(y)
  rs <- FMGDM:::histogramRS(y,p$tail,w)
  for (g in 1:3) for (j in 1:6) {
    direct <- vapply(seq_len(max(p$tail[,j])),function(l)sum(w[,g]*(p$tail[,j]>=l)),numeric(1))
    expect_equal(as.numeric(rs$S[[g]][[j]]),direct,tolerance=1e-12)
    if (j<6) {
      direct <- vapply(seq_len(max(y[,j])),function(l)sum(w[,g]*(y[,j]>=l)),numeric(1))
      expect_equal(as.numeric(rs$R[[g]][[j]]),direct,tolerance=1e-12)
    }
  }
})

test_that("cached log probabilities agree with a beta-binomial factorization", {
  set.seed(29)
  for(d in c(2,6)) for(G in c(1,3)) {
    y <- matrix(rpois(20*d,8),20,d)
    a <- matrix(runif(G*(d-1),.5,4),G,d-1)
    b <- matrix(runif(G*(d-1),.5,4),G,d-1)
    reference <- matrix(0,nrow(y),G)
    for(i in seq_len(nrow(y))) for(g in seq_len(G)) for(j in seq_len(d-1)) {
      rest <- sum(y[i,(j+1):d]); total <- y[i,j]+rest
      reference[i,g] <- reference[i,g]+lchoose(total,y[i,j])+lbeta(y[i,j]+a[g,j],rest+b[g,j])-lbeta(a[g,j],b[g,j])
    }
    expect_equal(f_GDMs(y,a,b,log=TRUE),reference,tolerance=1e-10)
  }
})

test_that("responsibilities remain finite when ordinary probabilities underflow", {
  logf <- matrix(c(-1000,-1001,-1002,-1003),2,2)
  fit <- FMGDM:::normalize_log_weights(logf,c(.3,.7))
  expect_true(all(is.finite(fit$omega)))
  expect_equal(rowSums(fit$omega),c(1,1))
  expect_equal(fit$omega[1,],c(.3,.7*exp(-2))/(.3+.7*exp(-2)))
  expect_true(is.finite(fit$loglik))
})

test_that("MM retains fractional weighted counts and does not mutate inputs", {
  mu <- matrix(.5); nu <- matrix(.2)
  R <- list(list(c(.15,.15))); S <- list(list(rep(.15,4),c(.15,.15)))
  ans <- FMGDM:::MinorMax(c(4L,2L),c(2L,2L),mu,nu,matrix(.15),R,S,1L,1L,1e-8)
  A <- sum(.5/(.5+(0:1)*.2)*c(.15,.15))
  C <- sum((0:3)/(1+(0:3)*.2)*rep(.15,4))
  expect_equal(ans[[2]][1,1],(.6-2*A)/C,tolerance=1e-12)
  expect_equal(mu,matrix(.5)); expect_equal(nu,matrix(.2))
  expect_true(ans[[2]][1,1]>0)
  expect_equal(FMGDM:::.iteration_limit(Inf,"iterations"),.Machine$integer.max)
})
