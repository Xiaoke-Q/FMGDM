\name{FMGDM}
\alias{FMGDM}
\alias{FMGDM-package}
\alias{data_generator}
\alias{initialization}
\alias{MixGDM}
\alias{order_arr}
\alias{gdm.order}
\alias{gdm.tunning}
\alias{f_GDMs}
\alias{omega_update}
\alias{incomplete_log}
\alias{unzip}
\title{Finite Mixtures of Generalized Dirichlet-Multinomial Distributions}
\description{Simulate and fit mixtures of count distributions, and search for a shared category ordering using EM/MM updates.}
\usage{
data_generator(seed, read_size_range, sample_size, mu, nu, pis) 

initialization(data, G, method = "kmeans", labels = NULL) 

MixGDM(data, G, initial = "kmeans", threshold = 0.02, MM_times_min = 1L, MM_times_max = 1000L, 
    eps = 1e-06, max_iters = 500L, stop_cri = "AAC1", printinfo = TRUE, initial_labels = NULL) 

order_arr(data, G, printEM = FALSE, gdmfit.threshold = 0.02, gdmfit.stop_cri = "AAC1", gdmfit.max_iters = 500L, 
    gdmfit.MM_times_min = 1L, gdmfit.MM_times_max = 1000L, gdmfit.eps = 1e-06, initial_labels = NULL, 
    .cluster = NULL, .cache = NULL, .column_ids = seq_len(ncol(data))) 

gdm.order(data, G, ord_times = 3L, initial_order, gdmfit.threshold = 0.02, gdmfit.stop_cri = "AAC1", 
    gdmfit.max_iters = 500L, gdmfit.MM_times_min = 1L, gdmfit.MM_times_max = 1000L, gdmfit.eps = 1e-06, 
    printEM = FALSE, track = TRUE, cores = 1L, initial_labels = NULL) 

gdm.tunning(data, groups, cores = 1L, ...) 

f_GDMs(data, alpha, beta, log = FALSE) 

omega_update(pi, f_GDM_mat, G = ncol(f_GDM_mat), sample_size = nrow(f_GDM_mat)) 

incomplete_log(pi, f_GDM_mat) 

unzip(par, G, taxa) 

}
\arguments{
\item{data}{A numeric matrix of nonnegative integer counts. Rows are samples; columns are categories, including the final residual category. At least two rows and columns and positive row totals are required.}
\item{G}{Number of mixture components.}
\item{seed}{Optional random seed for simulation.}
\item{read_size_range}{Inclusive lower and upper positive integer bounds for sample totals. Equal bounds specify a fixed total.}
\item{sample_size}{Number of simulated samples, or number of rows in a responsibility calculation.}
\item{mu, nu}{Component-by-stick matrices, with one fewer column than the count matrix. Require zero less than mu less than one and positive nu.}
\item{pis, pi}{Nonnegative mixture weights summing to one.}
\item{method, initial}{Initialization method: \code{"kmeans"} or \code{"random"}.}
\item{labels, initial_labels}{Optional initial integer class labels representing all components. Labels are shared across candidate orders.}
\item{threshold, gdmfit.threshold}{Positive absolute tolerance for the outer EM stopping criterion.}
\item{MM_times_min, gdmfit.MM_times_min}{Minimum MM updates per parameter block.}
\item{MM_times_max, gdmfit.MM_times_max}{Maximum MM updates per parameter block; must be at least the minimum.}
\item{eps, gdmfit.eps}{Positive relative parameter tolerance within MM updates.}
\item{max_iters, gdmfit.max_iters}{Maximum number of outer EM iterations. Zero returns the initialized fit.}
\item{stop_cri, gdmfit.stop_cri}{One of \code{"AAC1"}, \code{"AAC2"}, or \code{"loglik_diff"}. Aitken criteria use a successive-difference fallback when extrapolation is undefined.}
\item{printinfo, printEM}{Whether to report individual EM iterations.}
\item{ord_times}{Maximum number of greedy ordering passes.}
\item{initial_order}{Optional permutation of all count-matrix columns.}
\item{track}{Whether to print order-search progress.}
\item{cores}{Number of worker processes. In \code{gdm.order}, candidates within a stage run concurrently. In \code{gdm.tunning}, different component counts run concurrently, with serial order search within each worker.}
\item{groups}{Vector of candidate component counts.}
\item{...}{Additional named arguments passed to \code{gdm.order}.}
\item{alpha, beta}{Positive component-by-stick parameter matrices.}
\item{log}{Return log probabilities when true.}
\item{f_GDM_mat}{Sample-by-component probability matrix. Prefer the internal log-scale fitting path for very small probabilities.}
\item{par}{Vector containing the entries of mu followed by nu, each in row order.}
\item{taxa}{Number of sticks, one fewer than the number of count columns.}
\item{.cluster, .cache, .column_ids}{Internal order-search state: a worker cluster, a cache environment scoped to one search, and original column identifiers.}
}
\details{Each component uses beta stick-breaking parameters alpha = mu/nu and beta = (1-mu)/nu. Weighted threshold statistics are calculated with histograms and reverse cumulative sums. Density calculations reuse cumulative counts and multinomial constants. Responsibilities are normalized on the log scale.
The finite default MM budget implements an inexact M step; inspect convergence diagnostics and tighten tolerances when comparing close models. Infinite iteration limits are mapped to the largest supported integer. A numerical failure retains the last accepted parameters and is reported in the returned status.
The ordering search uses common initial labels and caches fitted permutations within one call. The cache does not introduce additional random restarts. Use repeated calls with different seeds for multiple starts. Parallel execution requires an installed FMGDM package visible to the workers.}
\value{\code{MixGDM} returns parameter matrices, mixing weights \code{pihat}, responsibilities \code{omega}, class labels, actual observed log likelihood and its history, information criteria, and convergence diagnostics. The parameter count is \eqn{2G(d-1)+G-1}. ICL is BIC plus twice the negative log posterior probability of the MAP classifications.
\code{gdm.order} returns the selected model, order history, final order, number of fits, and cache hits. \code{order_arr} returns a single greedy pass. \code{gdm.tunning} returns one search result per requested component count.
\code{data_generator} returns counts Y, true labels, probabilities P, and sticks W. The remaining helpers return initialization parameters, probability matrices, responsibility matrices, a scalar log likelihood, or unpacked parameter matrices.}
\examples{
sim <- data_generator(12, c(40, 50), 40,
  rbind(c(0.2, 0.4), c(0.6, 0.5)), matrix(0.05, 2, 2), c(0.5, 0.5))
set.seed(12)
fit <- MixGDM(sim$Y, G = 2, max_iters = 20, MM_times_max = 100, printinfo = FALSE)
fit$loglikelihood
}
