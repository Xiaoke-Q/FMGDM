.validate_data <- function(data, G = 1L) {
  if (!is.matrix(data) || !is.numeric(data) || ncol(data) < 2L || nrow(data) < 2L ||
      any(!is.finite(data)) || any(data < 0) || any(data != floor(data)) ||
      any(rowSums(data) <= 0) || any(rowSums(data) >= .Machine$integer.max))
    stop("data must be a finite, nonnegative integer count matrix with at least two rows/columns and positive row totals.")
  if (length(G) != 1L || !is.finite(G) || G != floor(G) || G < 1L || G > nrow(data))
    stop("G must be an integer between 1 and nrow(data).")
  storage.mode(data) <- "double"
  data
}

.iteration_limit <- function(x, name, minimum = 1L) {
  if (length(x) != 1L || is.na(x) || x < minimum || x != floor(x))
    stop(name, " must be an integer >= ", minimum, " (or Inf).")
  as.integer(min(x, .Machine$integer.max))
}

.labels <- function(data, G, method) {
  if (G == 1L) return(rep.int(1L, nrow(data)))
  if (method == "kmeans") return(stats::kmeans(data, centers = G)$cluster)
  if (method == "random") return(sample(rep(seq_len(G), length.out = nrow(data))))
  stop("Unknown initialization method: ", method)
}

data_generator <- function(seed, read_size_range, sample_size, mu, nu, pis) {
  if (!missing(seed)) set.seed(seed)
  if (!is.matrix(mu) || !is.matrix(nu) || !identical(dim(mu), dim(nu)) ||
      nrow(mu) != length(pis) || ncol(mu) < 1L || any(!is.finite(mu)) ||
      any(mu <= 0 | mu >= 1) || any(!is.finite(nu)) || any(nu <= 0) ||
      any(!is.finite(pis)) || any(pis < 0) || abs(sum(pis)-1) > 1e-10)
    stop("Invalid mixture parameters: require 0 < mu < 1, nu > 0 and normalized nonnegative pis.")
  sample_size <- .iteration_limit(sample_size, "sample_size")
  if (length(read_size_range) != 2L || any(!is.finite(read_size_range)) ||
      any(read_size_range != floor(read_size_range)) || read_size_range[1] < 1 ||
      read_size_range[2] < read_size_range[1] || read_size_range[2] >= .Machine$integer.max)
    stop("read_size_range must contain two ordered positive integer bounds.")
  N <- sample.int(read_size_range[2]-read_size_range[1]+1L, sample_size, replace=TRUE) + read_size_range[1]-1L
  label <- sample.int(length(pis), sample_size, replace=TRUE, prob=pis)
  taxa <- ncol(mu)
  W <- matrix(0, sample_size, taxa)
  P <- matrix(0, sample_size, taxa+1L)
  remaining <- rep(1, sample_size)
  for (j in seq_len(taxa)) {
    W[,j] <- stats::rbeta(sample_size, mu[label,j]/nu[label,j], (1-mu[label,j])/nu[label,j])
    P[,j] <- remaining * W[,j]
    remaining <- remaining * (1-W[,j])
  }
  P[,taxa+1L] <- remaining
  Y <- t(vapply(seq_len(sample_size), function(i) as.numeric(stats::rmultinom(1,N[i],P[i,])), numeric(taxa+1L)))
  list(Y=Y, label=label, P=P, W=W)
}

unzip <- function(par, G, taxa) {
  mat <- matrix(par, nrow=2L*G, ncol=taxa, byrow=TRUE)
  list(mu=mat[seq_len(G),,drop=FALSE], nu=mat[G+seq_len(G),,drop=FALSE])
}

initialization <- function(data, G, method = "kmeans", labels = NULL) {
  data <- .validate_data(data, G)
  if (is.null(labels)) labels <- .labels(data, G, method)
  if (length(labels) != nrow(data) || anyNA(labels) || any(!labels %in% seq_len(G)) ||
      any(tabulate(labels, nbins=G) == 0L)) stop("Initial labels must represent all G components.")
  taxa <- ncol(data)-1L
  tail <- prepare_counts(data)$tail[,seq_len(taxa),drop=FALSE]
  W <- data[,seq_len(taxa),drop=FALSE] / pmax(tail,1)
  mu <- nu <- matrix(0, G, taxa)
  for (g in seq_len(G)) {
    wg <- W[labels==g,,drop=FALSE]
    mu[g,] <- pmin(1-1e-6,pmax(1e-6,colMeans(wg)))
    variance <- if (nrow(wg)>1L) apply(wg,2L,stats::var) else rep(0.01,taxa)
    variance <- pmin(pmax(variance,1e-8),0.99*mu[g,]*(1-mu[g,]))
    nu[g,] <- pmax(1e-6,variance/(mu[g,]*(1-mu[g,])-variance))
  }
  list(pi=tabulate(labels,nbins=G)/nrow(data),par=list(mu=mu,nu=nu))
}

omega_update <- function(pi, f_GDM_mat, G = ncol(f_GDM_mat), sample_size = nrow(f_GDM_mat)) {
  normalize_log_weights(log(f_GDM_mat),pi)$omega
}

f_GDMs <- function(data, alpha, beta, log = FALSE) {
  data <- .validate_data(data)
  prepared <- prepare_counts(data)
  values <- log_gdm_cached(data,prepared$tail,prepared$constant,alpha,beta)
  if (log) values else exp(values)
}

incomplete_log <- function(pi, f_GDM_mat) normalize_log_weights(log(f_GDM_mat),pi)$loglik

MixGDM <- function(data, G, initial = "kmeans", threshold = 0.02,
                   MM_times_min = 1L, MM_times_max = 1000L, eps = 1e-6,
                   max_iters = 500L, stop_cri = "AAC1", printinfo = TRUE,
                   initial_labels = NULL) {
  data <- .validate_data(data,G)
  if (length(threshold)!=1L || !is.finite(threshold) || threshold<=0 ||
      length(eps)!=1L || !is.finite(eps) || eps<=0) stop("threshold and eps must be positive finite numbers.")
  max_iters <- .iteration_limit(max_iters,"max_iters",0L)
  MM_times_min <- .iteration_limit(MM_times_min,"MM_times_min",0L)
  MM_times_max <- .iteration_limit(MM_times_max,"MM_times_max")
  if (MM_times_min>MM_times_max) stop("MM_times_min cannot exceed MM_times_max.")
  stop_cri <- match.arg(stop_cri,c("AAC1","AAC2","loglik_diff"))
  prepared <- prepare_counts(data)
  n <- nrow(data); taxa <- ncol(data)-1L
  init <- initialization(data,G,initial,initial_labels)
  mu <- init$par$mu; nu <- init$par$nu; pi <- init$pi
  evaluate <- function(mu,nu,pi) normalize_log_weights(
    log_gdm_cached(data,prepared$tail,prepared$constant,mu/nu,(1-mu)/nu),pi)
  state <- evaluate(mu,nu,pi)
  history <- state$loglik
  criterion <- Inf; previous_limit <- NA_real_; count <- 0L; mm_updates <- 0
  converged <- FALSE; status <- "max_iters"
  while (count < max_iters) {
    if (printinfo) message("G = ",G," iteration = ",count," loglik = ",format(state$loglik,digits=10))
    omega <- state$omega
    next_pi <- colMeans(omega)
    rs <- histogramRS(data,prepared$tail,omega)
    next_par <- MinorMax(integer(),integer(),mu,nu,omega,rs$R,rs$S,MM_times_min,MM_times_max,eps)
    mm_updates <- mm_updates + sum(next_par$iterations)
    next_state <- tryCatch(evaluate(next_par[[1]],next_par[[2]],next_pi),error=function(e) NULL)
    if (is.null(next_state) || !is.finite(next_state$loglik) || next_state$loglik < state$loglik-1e-7) {
      status <- "numerical_failure"
      break
    }
    mu <- next_par[[1]]; nu <- next_par[[2]]; pi <- next_pi; state <- next_state
    count <- count+1L
    history <- c(history,state$loglik)
    delta <- utils::tail(diff(history),1L)
    criterion <- abs(delta)
    if (stop_cri != "loglik_diff") {
      criterion <- Inf
      if (length(history)>=3L) {
        increments <- utils::tail(diff(history),2L)
        acceleration <- if (abs(increments[1])>.Machine$double.eps) increments[2]/increments[1] else NA_real_
        limit <- if (is.finite(acceleration) && acceleration>=0 && acceleration<1) state$loglik+increments[2]*acceleration/(1-acceleration) else NA_real_
        if (is.finite(limit)) {
          criterion <- if (stop_cri=="AAC2") abs(limit-state$loglik) else abs(limit-previous_limit)
          previous_limit <- limit
        }
        if (!is.finite(criterion)) criterion <- abs(delta)
      }
    }
    if (is.finite(criterion) && criterion<threshold) { converged<-TRUE; status<-"converged"; break }
  }
  ord <- order(pi,decreasing=TRUE)
  omega <- state$omega[,ord,drop=FALSE]
  mu <- mu[ord,,drop=FALSE]; nu <- nu[ord,,drop=FALSE]; pi <- pi[ord]
  k <- 2L*G*taxa+G-1L
  aic <- -2*state$loglik+2*k
  bic <- -2*state$loglik+log(n)*k
  classification_entropy <- -sum(log(apply(omega,1L,max)))
  list(muhat=mu,nuhat=nu,alphahat=mu/nu,betahat=(1-mu)/nu,pihat=pi,
       omega=omega,labelhat=max.col(omega,ties.method="first"),aic=aic,
       aic3=-2*state$loglik+3*k,bic=bic,icl=bic+2*classification_entropy,
       logliks=history,loglikelihood=state$loglik,converged=converged,status=status,
       iterations=count,mm_updates=mm_updates,criterion=criterion)
}

.fit_order <- function(ord, data, G, labels, control) {
  do.call(MixGDM,c(list(data=data[,ord,drop=FALSE],G=G,initial_labels=labels),control))
}

order_arr <- function(data, G, printEM = FALSE,
                      gdmfit.threshold = 0.02, gdmfit.stop_cri = "AAC1", gdmfit.max_iters = 500L,
                      gdmfit.MM_times_min = 1L, gdmfit.MM_times_max = 1000L, gdmfit.eps = 1e-6,
                      initial_labels = NULL, .cluster = NULL, .cache = NULL, .column_ids = seq_len(ncol(data))) {
  data <- .validate_data(data,G)
  if (ncol(data)<3L) stop("Order search requires at least three columns.")
  if (is.null(initial_labels)) initial_labels <- .labels(data,G,"kmeans")
  if (is.null(.cache)) .cache <- new.env(parent=emptyenv())
  control <- list(threshold=gdmfit.threshold,stop_cri=gdmfit.stop_cri,max_iters=gdmfit.max_iters,
                  MM_times_min=gdmfit.MM_times_min,MM_times_max=gdmfit.MM_times_max,eps=gdmfit.eps,printinfo=printEM)
  fixed <- integer(); candidates <- seq_len(ncol(data)); best_model <- NULL
  fits <- 0L; hits <- 0L
  for (step in seq_len(ncol(data)-2L)) {
    orders <- lapply(seq_along(candidates),function(p)c(fixed,candidates[p],candidates[-p]))
    keys <- vapply(orders,function(o)paste(.column_ids[o],collapse=","),character(1))
    missing <- which(!vapply(keys,exists,logical(1),envir=.cache,inherits=FALSE))
    hits <- hits+length(keys)-length(missing)
    if (length(missing)) {
      jobs <- orders[missing]
      if (is.null(.cluster)) {
        models <- lapply(jobs,.fit_order,data=data,G=G,labels=initial_labels,control=control)
      } else {
        models <- parallel::parLapply(.cluster,jobs,.fit_order,
                                     data=data,G=G,labels=initial_labels,control=control)
      }
      for (i in seq_along(missing)) assign(keys[missing[i]],models[[i]],envir=.cache)
      fits <- fits+length(models)
    }
    models <- lapply(keys,get,envir=.cache,inherits=FALSE)
    valid <- vapply(models,function(m)m$status!="numerical_failure" && is.finite(m$loglikelihood),logical(1))
    if (!any(valid)) stop("All candidate orders failed numerically.")
    scores <- vapply(models,function(m)m$loglikelihood,numeric(1)); scores[!valid] <- -Inf
    index <- which.max(scores)
    fixed <- c(fixed,candidates[index]); candidates <- candidates[-index]
    best_model <- models[[index]]
  }
  list(ord_opt=c(fixed,candidates),model=best_model,fit_count=fits,cache_hits=hits)
}

.make_cluster <- function(cores) {
  cores <- .iteration_limit(cores,"cores")
  cl <- parallel::makePSOCKcluster(cores)
  success <- FALSE
  on.exit(if (!success) parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(paths) { .libPaths(paths); loadNamespace("FMGDM"); TRUE },.libPaths())
  success <- TRUE
  cl
}

gdm.order <- function(data, G, ord_times = 3L, initial_order,
                      gdmfit.threshold = 0.02, gdmfit.stop_cri = "AAC1", gdmfit.max_iters = 500L,
                      gdmfit.MM_times_min = 1L, gdmfit.MM_times_max = 1000L, gdmfit.eps = 1e-6,
                      printEM = FALSE, track = TRUE, cores = 1L, initial_labels = NULL) {
  data <- .validate_data(data,G)
  ord_times <- .iteration_limit(ord_times,"ord_times")
  cores <- .iteration_limit(cores,"cores")
  order_now <- if (missing(initial_order)) seq_len(ncol(data)) else initial_order
  if (!identical(sort(as.integer(order_now)),seq_len(ncol(data))) || any(order_now!=as.integer(order_now))) stop("initial_order must be a permutation of the data columns.")
  if (is.null(initial_labels)) initial_labels <- .labels(data,G,"kmeans")
  cl <- if (cores>1L) .make_cluster(cores) else NULL
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl),add=TRUE)
  cache <- new.env(parent=emptyenv())
  ords <- matrix(order_now,nrow=1L); fits<-0L; hits<-0L; model<-NULL
  for (iteration in seq_len(ord_times)) {
    result <- order_arr(data[,order_now,drop=FALSE],G,printEM,gdmfit.threshold,gdmfit.stop_cri,
                        gdmfit.max_iters,gdmfit.MM_times_min,gdmfit.MM_times_max,gdmfit.eps,
                        initial_labels,cl,cache,order_now)
    order_next <- order_now[result$ord_opt]
    model <- result$model; fits <- fits+result$fit_count; hits <- hits+result$cache_hits
    ords <- rbind(ords,order_next)
    if (track) print(ords)
    if (identical(as.integer(order_next),as.integer(order_now))) break
    order_now <- order_next
  }
  list(model=model,ords=ords,order=order_next,fit_count=fits,cache_hits=hits)
}

.tune_fit <- function(job,data,dots) {
  do.call(gdm.order,c(list(data=data,G=job$g,cores=1L,initial_labels=job$labels),dots))
}

gdm.tunning <- function(data, groups, cores = 1L, ...) {
  data <- .validate_data(data)
  if (!length(groups)) stop("groups cannot be empty.")
  for (g in groups) .validate_data(data,g)
  cores <- .iteration_limit(cores,"cores")
  dots <- list(...)
  # Draw shared-per-order labels on the master so serial/parallel runs agree for a seed.
  labels <- lapply(groups,function(g).labels(data,g,"kmeans"))
  jobs <- Map(function(g,l)list(g=g,labels=l),groups,labels)
  if (cores==1L) return(lapply(jobs,.tune_fit,data=data,dots=dots))
  cl <- .make_cluster(cores); on.exit(parallel::stopCluster(cl),add=TRUE)
  parallel::parLapply(cl,jobs,.tune_fit,data=data,dots=dots)
}
