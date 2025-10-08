data_generator <- function(seed, read_size_range, sample_size, mu, nu, pis){
  
  if(!missing(seed)){
    set.seed(seed)
  }
  
  G = length(pis)
  taxa = ncol(mu)
  stopifnot("Weights are not regular" = (sum(pis) == 1))
  stopifnot("mu or nu don't match components" = (nrow(mu) == G)&&(nrow(nu) == G))
  stopifnot("mu or nu don't match taxa" = (ncol(nu) == taxa))
  N = sample(seq(read_size_range[1], read_size_range[2]), size = sample_size, replace = TRUE)
  alpha <- mu/nu
  beta <- (1 -mu)/nu
  
  #---------------generate classes--------------------------
  
  label = sample(x = seq(G), size = sample_size, replace = TRUE, prob = pis)
  
  
  
  #---------------generate W,P---------------------------
  W<-matrix(0, nrow = sample_size, ncol = taxa)
  P<-matrix(0, nrow = sample_size,ncol = taxa + 1)
  
  for (i in 1:sample_size){
    for (j in 1:taxa){
      W[i,j]<-rbeta(1,alpha[label[i], j],beta[label[i], j])
      if(j==1){
        P[i,j]=W[i,j]
      }else{
        P[i,j]=W[i,j]*(1-sum(P[i,1:(j-1)]))
      }
    }
    P[i,taxa+1]=1-sum(P[i,1:taxa])
  }
  
  
  #-------------generate Y------------------------------
  #Y is size-by-(dimY+1) matrix
  Y<- matrix(0,ncol=taxa+1,nrow=sample_size)
  
  for (i in 1:sample_size){
    Y[i,] <- rmultinom(1,size = N[i], prob = P[i,])
  }
  
  return(list(Y = Y, label = label, P = P, W = W))
}

#---------------------misc-----------------------------------------------
unzip<-function(par, G, taxa){
  mat <- matrix(par, nrow = 2 * G, byrow = TRUE)
  mu <- mat[1:G, ]
  nu <- mat[-(1:G), ]
  return(list(mu = mu, nu = nu))
}
#---------------------misc (end)-----------------------------------------------



initialization <- function(data, G, method){
  sample_size <- nrow(data)
  reads_size <- rowSums(data)
  taxa <- ncol(data) - 1
  ##------------estimate parameters of multinomial and transfer to w, beta variables
  P <- data/reads_size
  W <- matrix(0, nrow = sample_size, ncol = taxa)
  W[, 1] <- P[,1]
  if(taxa > 1){
    for(j in 2:taxa){
      sP <- rowSums(P[,1:(j-1), drop = FALSE])
      W[, j] <- ifelse(sP == 1, 0, P[,j]/(1- sP))
    }
  }
  
  
  ##----------assign labels according to the method
  if(method == 'kmeans'){
    label <- kmeans(data, centers = G)$cluster
  }else if(method == 'random'){
    label <- sample(1:G, size = sample_size, replace = TRUE)
  }else{
    stop(paste(method,'not found'))
  }
  
  ##---------estimate mu and nu, the parameters of generalized Dirichlet distributions
  pi <- as.vector(table(label)/sample_size)
  par <- unzip(par = runif(G * taxa * 2, 0, 1), G = G, taxa = taxa)
  mu <- matrix(0, nrow = G, ncol = taxa)
  nu <- matrix(0, nrow = G, ncol = taxa)
  for(g in 1:G){
    mu[g, ] <- colMeans(W[label==g, , drop = FALSE])
    sig <- apply(W[label==g, , drop = FALSE], MARGIN = 2, function(x) sd(x)^2)
    nu[g, ] <- sig/(mu[g,]*(1 - mu[g,]) - sig)
  }
  return(list(pi = pi, par = list(mu = mu, nu = nu)))
}

omega_update <- function(pi, f_GDM_mat, G, sample_size){
  omega_p <- rep(pi, each = sample_size) * f_GDM_mat
  omega <- omega_p/rowSums(omega_p)
  return(omega)
}

f_GDMs <- function(data, alpha, beta){
  fs <- mapply(dgdirmn, alpha = split(alpha, rep(1:nrow(alpha), ncol(alpha))), beta = split(beta, rep(1:nrow(beta), ncol(beta))), MoreArgs = list(Y = data))
  return(exp(fs))
}

incomplete_log <- function(pi, f_GDM_mat){
  return(sum(log(rowSums(rep(pi, each=nrow(f_GDM_mat))*f_GDM_mat))))
}









MixGDM <- function(data, G, initial = "kmeans", 
                   threshold, MM_times_min , MM_times_max , eps, max_iters = Inf,
                   stop_cri = "AAC1", printinfo = TRUE){
  #data is a matrix of size-by-(taxa-1) 
  sample_size <- nrow(data)
  taxa <- ncol(data) - 1
  stopifnot("ncol(data) should be greater than 2"= taxa >= 1)
  reads_size <- rowSums(data)
  cum_rev_data <- t(apply(data, MARGIN = 1, function(x){rev(cumsum(rev(x)))}))
  max_col_count <- apply(data, MARGIN = 2, max)
  max_col_revcumcount <- apply(cum_rev_data, MARGIN = 2, max)

  r <- vector(mode = 'list', length = taxa)
  s <- vector(mode = 'list', length = taxa)
  for(j in 1:taxa){
    r[[j]] <- sapply(1:max(data[,j]), function(l) data[,j] >= (l))
    s[[j]] <- sapply(1:max(cum_rev_data[,j]), function(l) cum_rev_data[,j] >= (l))
  }
  s[[taxa + 1]] <- sapply(1:max(cum_rev_data[,taxa + 1]), function(l) cum_rev_data[,taxa + 1] >= (l))
  
  #initialization
  init <- initialization(data = data, G = G, method = initial)
  mu <- init$par$mu
  nu <- init$par$nu
  pi <- init$pi
  alpha <- mu / nu
  beta <- (1- mu) / nu
  
  f_GDM_mat <- f_GDMs(data = data, alpha = alpha, beta = beta)
  loglik <- incomplete_log(pi = pi, f_GDM_mat = f_GDM_mat)
  loglikelihood <- c(0,0,loglik)
  loglik_out <- loglik

  lA <- rep(0, 2)
  criterion <- Inf
  count = 0
  monotonicity <- TRUE
  #labelall <- 1:sample_size
  while((criterion > threshold)&&(count < max_iters)){
    if(printinfo){
        print(paste('G = ', G, 'loop =', count, " loglik =", loglikelihood[3], " ", stop_cri, "=", criterion))
    }

    #E-step
    omega <- omega_update(pi = pi, f_GDM_mat = f_GDM_mat, G = G, sample_size = sample_size)
    pi <- colMeans(omega)
    #labelall <- rbind(labelall,map(omega))
    #M-step (MM algorithm)
    RS <- updateRS(G = G, taxa = taxa, omega = omega, s = s, r = r);
    nxt <- MinorMax(max_col_revcumcount = max_col_revcumcount, max_col_count = max_col_count, 
                    mu = mu, nu = nu, omega = omega, R = RS$R, S = RS$S, 
                    min_iters = MM_times_min, max_iters = MM_times_max, eps = eps)
    mu <- nxt[[1]]
    nu <- nxt[[2]]
    
    #evaluate loglik
    alpha <- mu / nu
    beta <- (1- mu) /nu
    f_GDM_mat <- f_GDMs(data = data, alpha = alpha, beta = beta)
    loglik <- incomplete_log(pi = pi, f_GDM_mat = f_GDM_mat)
    if(is.infinite(loglik) | is.na(loglik)){
      loglik <- -Inf
      break
    }
    loglikelihood[1:2] <- loglikelihood[2:3]
    loglikelihood[3] <- loglik
    loglik_out <- c(loglik_out, loglik)
    #if(loglikelihood[3] < loglikelihood[2]){
    #  monotonicity <- FALSE
    #  break;
    #}
    #evaluate stopping criterion
    if(stop_cri == "AAC1"){
      C <-  (loglikelihood[3]-loglikelihood[2])/(loglikelihood[2]-loglikelihood[1])
      lA[1] <- lA[2]
      lA[2] <- loglikelihood[2] + (loglikelihood[3]-loglikelihood[2])/(1-C)
      if (count>2){
        criterion <- abs(lA[2]-lA[1])
      }
    }else if(stop_cri == "AAC2"){
      C <-  (loglikelihood[3]-loglikelihood[2])/(loglikelihood[2]-loglikelihood[1])
      lA[1] <- lA[2]
      lA[2] <- loglikelihood[2] + (loglikelihood[3]-loglikelihood[2])/(1-C)
      if (count>2){
        criterion <- abs(lA[2]-loglikelihood[3])
      }
    }else if(stop_cri == "loglik_diff"){
      criterion <- abs(loglikelihood[3] - loglikelihood[2])
    }else{
      stop(paste0("Invalid stopping criterion: ", stop_cri, "."))
    }
    
    count <- count + 1
  }
  #organize results
  omega <- omega_update(pi = pi, f_GDM_mat = f_GDM_mat, G = G, sample_size = sample_size)
  pi <- colMeans(omega)
  ord <- order(pi, decreasing = TRUE)
  omega = omega[,ord, drop = FALSE]
  labelhat = map(omega)
  alphahat <- alpha
  betahat <- beta
  muhat <- mu
  nuhat <- nu
  for(g in 1:G){
    alphahat[g,] <- alpha[ord[g], , drop = FALSE]
    betahat[g,] <- beta[ord[g], , drop = FALSE]
    muhat[g,] <- mu[ord[g], , drop = FALSE]
    nuhat[g,] <- nu[ord[g], , drop = FALSE]
  }
  if(stop_cri %in% c("AAC1", "AAC2")) loglik <- lA[2]
  aic =  -2*loglik + 2*G*taxa*2
  aic3 = -2*loglik + 3*G*taxa*2
  bic =  -2*loglik + log(sample_size) * G * taxa * 2
  icl = bic - ifelse(is.infinite(bic), 0, sum(log(apply(omega, MARGIN = 1, max))))
  smmry <- list(muhat = muhat, nuhat = nuhat, alphahat = alphahat, betahat = betahat, omega = omega, labelhat = labelhat, aic = aic, aic3 = aic3, bic = bic, icl = icl, logliks = loglik_out, loglikelihood = loglik)
  return(smmry)
} 

order_arr <- function(data, G, printEM,
                      gdmfit.threshold, gdmfit.stop_cri, gdmfit.max_iters,
                      gdmfit.MM_times_min, gdmfit.MM_times_max, gdmfit.eps){
  stopifnot('ncol(data) <3' = (ncol(data) > 2))
  fixed <- c()
  candidates <- 1:ncol(data)
  best_model <- NULL
  
  for(stp in 1:(ncol(data) - 2)){
    if(stp == 1){ 
      models <- list()
    }else{
      models <- list()
      models[[1]] <- best_model
    }
    for(p in 1:length(candidates)){
      if((stp > 1) & (p == 1)) next
      ord <- c(fixed, candidates[p], candidates[-p])
      r <- MixGDM(data = data[,ord], G = G, 
                  threshold = gdmfit.threshold, printinfo = printEM, stop_cri = gdmfit.stop_cri, max_iters = gdmfit.max_iters,
                  MM_times_min = gdmfit.MM_times_min, MM_times_max = gdmfit.MM_times_max, eps = gdmfit.eps)
      models[[p]] <- r
    }
    logliks <- sapply(models, function(m) m$loglikelihood)
    index <- which.max(logliks)
    fixed <- c(fixed, candidates[index])
    candidates <- candidates[-index]
    best_model <- models[[index]]
  }
  return(list(ord_opt = c(fixed, candidates), model = best_model))
}

gdm.order <- function(data, G, ord_times, initial_order,
                      gdmfit.threshold = 0.02, gdmfit.stop_cri = "AAC1", gdmfit.max_iters = 500,
                      gdmfit.MM_times_min = 1000, gdmfit.MM_times_max = Inf, gdmfit.eps = 1e-5, printEM = FALSE,
                      track = TRUE){
  if(missing(initial_order)){
    order_now <- 1:ncol(data)
  }else{
    order_now <- initial_order
  }
  order_nxt <- rep(0, ncol(data))
  count = 0
  ords <- matrix(order_now, nrow = 1)
  model <- NULL
  
  while(count < ord_times){
    count = count + 1
    r <- order_arr(data = data[,order_now], G = G, printEM = printEM,
                                     gdmfit.threshold = gdmfit.threshold, gdmfit.stop_cri = gdmfit.stop_cri, gdmfit.max_iters = gdmfit.max_iters,
                                     gdmfit.MM_times_min = gdmfit.MM_times_min, gdmfit.MM_times_max = gdmfit.MM_times_max, gdmfit.eps = gdmfit.eps)
    order_nxt <- order_now[r$ord_opt]
    model <- r$model
    ords <- rbind(ords, order_nxt)
    if(track) print(ords)
    if(all(order_nxt[1:(ncol(data)-2)] == order_now[1:(ncol(data)-2)])) break
    order_now <- order_nxt
    
  }
  #model <- MixGDM(data = data[,order_now], G = G, threshold = gdmfit.threshold, printinfo = FALSE, stop_cri = gdmfit.stop_cri, MM_times_min = gdmfit.MM_times_min, MM_times_max = gdmfit.MM_times_max, eps = gdmfit.eps, max_iters = gdmfit.max_iters)
  return(list(model = model, ords = ords))
}

gdm.tunning <- function(data, groups, cores = 1){
  cl <- makeCluster(cores)
  registerDoParallel(cl)
  M <- foreach(g = groups, .packages = c('mclust', 'MGLM')) %dopar%{
    res <- gdm.order(data = data, G = g)
  }
  models <- lapply(M, function(m) m$model)
  stopCluster(cl)
  AIC <- vapply(models, function(m) m$aic, numeric(1))
  AIC3 <- vapply(models, function(m) m$aic3, numeric(1))
  BIC <-vapply(models, function(m) m$bic, numeric(1))
  ICL <- vapply(models, function(m) m$icl, numeric(1))
  logliks <- vapply(models, function(m) m$loglikelihood, numeric(1))
  return(M)
}


# update_r <- function(max_col_count, max_col_revcumcount, mu, nu, omega, R, S, min_iters, max_iters, eps){
#   mu_update <- mu
#   nu_update <- nu
#   G = nrow(mu)
#   taxa = ncol(mu)
#   
#   
#   for(g in 1:G){
#     S1 <- NULL
#     S2 <- S[[g]][[1]]
#     
#     for(j in 1:taxa){
#       l1 <- (1:max_col_count[j]) - 1
#       l2 <- (1:max_col_revcumcount[j + 1]) - 1
#       l3 <- (1:max_col_revcumcount[j]) - 1
#       #R <- sapply(l1 + 1, function(l) sum(omega[,g] * r[[j]][[l]]))
#       R1 <- R[[g]][[j]]
#       #S[[1]] <- S[[2]]
#       #S[[2]] <- sapply(l2 + 1, function(l) sum(omega[,g] * s[[j+1]][[l]]))
#       S1 <- S2
#       S2 <- S[[g]][[j + 1]]
#       mu_gj <- mu[g,j]
#       nu_gj <- nu[g,j]
#       shift <- Inf
#       MM_count <- 0
#       while((shift > eps)&(MM_count < max_iters)|(MM_count < min_iters)){
#         A <- sum((mu_gj / (mu_gj + ( l1 * nu_gj))) * R1)
#         B <- sum( (1 - mu_gj) / (1 - mu_gj +  l2 * nu_gj) * S2)
#         C <- sum(R1) - A
#         D <- sum(S2) - B
#         E <- sum(l3 / (1 + l3 * nu_gj) * S1)
#         mu_gj_nxt <- A / (A + B)
#         nu_gj_nxt <- (C + D) / E
#         shift <- max(abs(mu_gj_nxt - mu_gj)/abs(mu_gj), abs(nu_gj_nxt - nu_gj)/abs(nu_gj))
#         mu_gj <- mu_gj_nxt
#         nu_gj <- nu_gj_nxt
#         MM_count <- MM_count + 1
#         if(min(mu_gj, nu_gj) < 1e-5) break;
#       }
#       
#       
#       mu_update[g,j] <- mu_gj
#       nu_update[g,j] <- nu_gj
#     }
#     
#   }
#   
#   return(list(mu_update = mu_update, nu_update = nu_update))
# }

# MinorMax <- function(max_col_revcumcount, max_col_count, 
#                         mu, nu, omega, R, S, 
#                         min_iters, max_iters, eps){
#   mu_update <- mu
#   nu_update <- nu
#   G = nrow(mu)
#   taxa = ncol(mu)
#   
#   for(g in 1:G){
#     
#     for(j in 1:taxa){
#       l1 <- (1:max_col_count[j]) - 1
#       l2 <- (1:max_col_revcumcount[j + 1]) - 1
#       l3 <- (1:max_col_revcumcount[j]) - 1
#       v <- rcpp_update(mu_gj = mu[g,j], nu_gj = nu[g,j],
#                        sumR= sum(R[[g]][[j]]), sumS = sum(S[[g]][[j+1]]), R = R[[g]][[j]], S1 = S[[g]][[j]], S2 = S[[g]][[j+1]],
#                        l1 = l1, l2 = l2, l3 = l3, 
#                        max_iters = max_iters, min_iters = min_iters, eps = eps)
#       
#       mu_update[g,j] <- v[1]
#       nu_update[g,j] <- v[2]
#     }
#     
#   }
#   
#   return(list(mu_update = mu_update, nu_update = nu_update))
# }