# Partially Linear Single-Index Model with Multiple Link Functions (PL-SIML)
# Model estimation and prediction
# Author: Shun Dong

library(mgcv)
#' Partially Linear Single-Index Model with Multiple Link Functions
#'
#' Estimates a common index coefficient vector, group-specific
#' nonlinear link functions, and shared linear coefficients.
#'
#' Model specification:
#' logit(p_i) = eta_k(X_i' beta) + W_i' theta
#'
#' @param y Binary response matrix (n x 1).
#' @param X Matrix of predictors entering the single index.
#' @param W Matrix of covariates entering the linear component.
#' @param treatments List of observation indices for each group.
#' @param degree Spline order specification passed to mgcv.
#' @param knots Spline basis dimension (k in mgcv).
#' @param method Spline basis type (e.g., "bs").
#' @param smoothness Smoothing parameter estimation method.
#' @param penalize Logical; whether to use penalized splines.
#' @param fam Binomial family with a logit link.
#' @param beta.ini Optional initial index coefficient vector.
#' @param theta.ini Optional initial linear coefficient vector.
#' @param Maxiter Maximum number of iterations.
#'
#' @return A list containing estimated index coefficients,
#' linear coefficients, group-specific spline models,
#' fitted probabilities, and convergence diagnostics.
#'
#' @note W must not contain an intercept column because
#' each group-specific link function includes its own intercept.
#' The first initial index coefficient should be strictly
#' positive to preserve predictor ordering.


PLSIMML_c <- function(y, X, W, treatments, degree, knots, method, smoothness, penalize=FALSE, fam,
                      beta.ini=NULL, theta.ini=NULL, Maxiter){
  
  W <- as.matrix(W)
  if(is.null(colnames(W))) colnames(W) <- paste0("W", 1:ncol(W))
  
  ## initial values from logistic regression
  ini <- glm(y ~ X + W, family = fam)
  if(is.null(beta.ini))  beta.ini  <- ini$coefficients[2:(ncol(X)+1)]
  if(is.null(theta.ini)) theta.ini <- ini$coefficients[-(1:(ncol(X)+1))]
  coef   <- beta.ini
  theta0 <- theta.ini
  theta0[is.na(theta0)] <- 0
  
  ## reorder the X based on the initial beta0 (same as SIMML_c)
  if(all(coef < 0)) {
    coef <- -coef
    beta0 <- coef/sqrt(sum(coef^2))
  } else if(coef[1] > 0){
    beta0 <- coef/sqrt(sum(coef^2))
  } else {
    index <- which(coef > 0)[1]
    predictors <- X
    X <- cbind(predictors[,index], predictors[,-index])
    lcoef <- c(coef[index], coef[-index])
    beta0 <- lcoef/sqrt(sum(lcoef^2))
  }
  
  p <- length(treatments)
  gamma_pre <- rep(0, p*knots)
  
  step<- 0
  delta<- 1
  gamma_diff<- 1
  
  delta_list = list()
  loglik_list = list()
  loglik_g_list = list()
  
  while(delta>=1e-4 && gamma_diff>=1e-4 && step<Maxiter){
    
    step<- step+1
    gamma_tlist = list()
    loglik_g = list()
    const_star = c()
    Xstar = matrix(NA, nrow = dim(X)[1], ncol = dim(X)[2])
    
    off_all <- as.vector(W %*% theta0)                         ## W'theta, shared across industries
    
    ## Step 1: given beta and theta, fit eta_k for each industry with W'theta as offset
    for (j in 1:p) {
      X_t <- X[treatments[[j]],]
      y_t <- y[treatments[[j]],]
      off_t <- off_all[treatments[[j]]]
      Z_t <- as.matrix(X_t) %*% as.matrix(beta0)
      if(penalize){
        fit.gam_t <- gam(y_t~ s(Z_t, m = degree, k = knots, bs = method), offset = off_t, family = fam, method=smoothness)
      }else{
        fit.gam_t <- gam(y_t~ s(Z_t, m = degree, k = knots, bs = method, fx = TRUE), offset = off_t, family = fam, method=smoothness)
      }
      
      gamma_t <- fit.gam_t$coefficients
      Btr_t_0 <- predict.gam(fit.gam_t, type = "lpmatrix")
      Btr_t_1 <- predict.gam(fit.gam_t, data.frame(Z_t=Z_t+1e-6), type = "lpmatrix")
      Btr_t_deri <- (Btr_t_1 - Btr_t_0)/1e-6
      
      const_ind <- Btr_t_0%*%gamma_t - Btr_t_deri%*%gamma_t*Z_t     ## spline part only (offset handled in step 2)
      Xstar_ind <- as.vector(Btr_t_deri %*% gamma_t) * X_t
      
      const_star[treatments[[j]]] <- const_ind
      Xstar[treatments[[j]], ] <- Xstar_ind
      
      gamma_tlist[[j]] <- as.matrix(fit.gam_t$coefficients)
      loglik_g[[j]] <- logLik(fit.gam_t)
    }
    
    gamma <- do.call(rbind, gamma_tlist)
    loglik_g_list[[step]] <- do.call(sum, loglik_g)
    
    ## Step 2: given eta_k, update beta and theta jointly (same as GPLSI.ps)
    step2.fit <- glm(y ~ -1 + Xstar + W, offset = const_star, family = fam)
    coeff1 <- step2.fit$coefficients
    ita0   <- coeff1[1:ncol(X)]
    theta1 <- coeff1[-(1:ncol(X))]
    theta1[is.na(theta1)] <- 0
    
    if (ita0[1] < 0) ita0 <- -ita0
    ita0<- (ita0)/sqrt(sum((ita0)^2))
    
    delta<- max(abs(ita0 - beta0), abs(theta1 - theta0))       ## beta and theta
    delta_list[[step]] <- delta
    
    loglik<- as.numeric(logLik(step2.fit))
    loglik_list[[step]] <- loglik
    gamma_diff <- max(abs(gamma - gamma_pre))
    beta0 <- ita0
    theta0 <- theta1
    gamma_pre <- gamma
    
  } ## while loop end
  
  ## final fit for each industry: offset written in the formula so that predict.gam uses it
  off_all <- as.vector(W %*% theta0)
  fit.gam_tlist = list()
  fittedY_final = c()
  loglik_indcal = list()
  indr_logLik = list()
  for (i in 1:p) {
    X_t <- X[treatments[[i]],]
    dat_t <- data.frame(y_t = y[treatments[[i]],],
                        Z_t = as.vector(as.matrix(X_t) %*% as.matrix(beta0)),
                        off_t = off_all[treatments[[i]]])
    if(penalize){
      fit.gam_tf <- gam(y_t ~ s(Z_t, bs = method, m = degree, k = knots) + offset(off_t), data = dat_t, family = fam, method=smoothness)
    }else{
      fit.gam_tf <- gam(y_t ~ s(Z_t, bs = method, m = degree, k = knots, fx = TRUE) + offset(off_t), data = dat_t, family = fam, method=smoothness)
    }
    fitted_tf <- fit.gam_tf$fitted.values
    loglik_indcal[[i]] <- sum(dat_t$y_t*log(fitted_tf/(1-fitted_tf))+log(1-fitted_tf))
    fit.gam_tlist[[i]] <- fit.gam_tf
    fittedY_final[treatments[[i]]] <- fitted_tf
    indr_logLik[[i]] <- logLik(fit.gam_tf)
  }
  names(theta0) <- colnames(W)
  
  results <- list(beta0_f = beta0, theta_f = theta0, delta = delta, loglik = loglik, step = step,
                  delta_list = delta_list, loglik_list = loglik_list, loglik_g_list = loglik_g_list,
                  fit.gam_tlist = fit.gam_tlist, fittedY_final = fittedY_final,
                  loglik_cal = do.call(sum, loglik_indcal), ind_logLik = do.call(sum, indr_logLik))
  return(results)
}

#' Prediction for the PL-SIML Model
#'
#' Generates predictions using group-specific nonlinear
#' link functions and a shared linear component.
#'
#' @param mod A fitted model returned by PLSIMML_c().
#' @param newdata_X Matrix of predictors entering the single index.
#' @param newdata_W Matrix of covariates entering the linear component.
#' @param beta Estimated index coefficient vector.
#' @param theta Estimated linear coefficient vector.
#' @param treatments_t List of group-specific observation indices,
#' in the same group order as used during model estimation.
#' @param method Prediction type: "response" for probabilities
#' or "link" for log-odds.
#'
#' @return A vector of predicted values.
############################################################################################## PL-SIML prediction function
Pred_PLSIMML <- function(mod, newdata_X, newdata_W, beta, theta, treatments_t, method="response"){
  
  p = length(treatments_t)
  newdata_Z = as.vector(as.matrix(newdata_X) %*% as.matrix(beta))
  newdata_off = as.vector(as.matrix(newdata_W) %*% as.matrix(theta))
  fittedY_new = c()
  for (k in 1:p) {
    if (length(treatments_t[[k]]) == 0) next
    fit.gam_t = mod$fit.gam_tlist[[k]]
    fitted_ind = predict.gam(fit.gam_t, data.frame(Z_t = newdata_Z[treatments_t[[k]]],
                                                   off_t = newdata_off[treatments_t[[k]]]), type = method)
    fittedY_new[treatments_t[[k]]] = fitted_ind
  }
  return(fittedY_new)
}


