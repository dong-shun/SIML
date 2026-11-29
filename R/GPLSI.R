# Generalized Partially Linear Single-Index Model (GPLSI)
# Model estimation and prediction
# Author: Shun Dong

library(mgcv)
#' Generalized Partially Linear Single-Index Model (GPLSI)
#'
#' Estimates a single-index coefficient vector, a nonlinear
#' link function, and a parametric linear component.
#'
#' Model specification:
#' g(E[y_i | X_i, Z_i]) = eta(X_i' alpha) + Z_i' beta
#'
#' @param y Response variable.
#' @param X Matrix of predictors entering the single index.
#' @param Z Matrix of covariates entering the linear component.
#' @param nknots Spline basis dimension (k in mgcv).
#' @param order Spline order specification passed to mgcv.
#' @param fam GLM family specification.
#' @param maxiter Maximum number of iterations.
#' @param bs Spline basis type.
#' @param smoothness Smoothing parameter estimation method.
#' @param penalize Logical; whether to use penalized splines.
#'
#' @return A list containing estimated index coefficients,
#' linear coefficients, spline coefficients, the fitted model,
#' fitted values, and convergence diagnostics.
#'
#' @note The first index coefficient must be nonzero
#' for the reparameterization used in this implementation.

repara<- function(alpha){
  a<- alpha/alpha[1]
  a/sqrt(sum(a^2))
} 

GPLSI.ps<- function(y, X, Z, nknots, order, fam, maxiter=100, bs="bs", smoothness, penalize=FALSE){
  coeff0<- glm(y~X+Z-1, family=fam)$coefficients
  beta0<- coeff0[-c(1:ncol(X))]
  
  # zeta0<- coeff[2:ncol(X)]/coeff[1]
  # alpha0<- c(1, zeta0)
  # alpha0<- alpha0/sqrt(sum(alpha0^2)) 
  alpha0<- repara(coeff0[1:ncol(X)])
  
  gamma0<- rep(0.1, nknots)
  
  # loop for iterative estimation
  delta.vec<- NULL; step<- 0; delta<- 2
  while(delta>=1e-4 && step<maxiter){
    step<- step+1
    #cat("Step",step,"\n")
    
    xb<- X%*%alpha0
    if (penalize) {
      fx_val <- FALSE
    } else {
      fx_val <- TRUE}
    # Validate the value of bs
    if (!bs %in% c("tr", "bs", "cr")) {
      stop("Invalid value for 'bs'. Choose 'tr', 'bs', or 'cr'.")
    }
    # Construct the s() term dynamically
    s_term <- switch(
      bs,
      "tr" = paste0("s(xb, bs='tr', m=order, k=nknots", ifelse(fx_val, ", fx=TRUE", ""), ")"),
      "bs" = paste0("s(xb, bs='bs', m=order, k=nknots", ifelse(fx_val, ", fx=TRUE", ""), ")"),
      "cr" = paste0("s(xb, bs='cr', m=order, k=nknots", ifelse(fx_val, ", fx=TRUE", ""), ")")
    )
    formula.gam <- as.formula(paste0("y ~ ", s_term))
    gamfit <- gam(formula.gam, offset = Z %*% beta0, family = fam, method = smoothness)
    gamma1<- gamfit$coefficients
    #knots<- gamfit$smooth[[1]]$knots
    
    base.mat0<- predict.gam(gamfit, type = "lpmatrix")
    base.mat1<- predict.gam(gamfit, data.frame(xb=xb+1e-6), type = "lpmatrix")
    base.deri<- (base.mat1-base.mat0)/1e-6
    
    ## linear approximation
    const<- base.mat0%*%gamma1 - base.deri%*%gamma1*xb
    #Xstar<- cbind(as.vector(deriv.base.mat%*%gamma1)*X, Z)
    Xstar<- cbind(as.vector(base.deri%*%gamma1)*X, Z)
    step2.fit<- glm(y~-1+Xstar, offset = const, family = fam)
    coeff1<- step2.fit$coefficients
    beta1<- coeff1[-c(1:ncol(X))]
    # alpha_1<- coeff1[1:ncol(X)][-1]/coeff1[1:ncol(X)][1]
    # alpha1<- c(1, alpha_1)
    # alpha1<- alpha1/sqrt(sum(alpha1^2))
    alpha1<- repara(coeff1[1:ncol(X)])
    loglik<- logLik(step2.fit)
    
    ## convergence evaluation
    delta1<- max(abs(alpha1-alpha0))
    delta2<- max(abs(repara(beta1)-repara(beta0)))
    delta3<- max(abs(repara(gamma1)-repara(gamma0)))
    delta<- max(delta1, delta2, delta3)
    delta.vec<- c(delta.vec, delta)
    
    alpha0<- alpha1
    #zeta0<- alpha_1
    beta0<- beta1
    gamma0<- gamma1
  }
  
  xb<- X%*%alpha0
  dat.gam<- data.frame(xb=xb, Z)
  names(dat.gam)<- c("xb", paste("Z", 1:ncol(Z), sep = ""))
  if (bs %in% c("tr", "bs", "cr")) {
    formula.gam <- as.formula(
      paste0("y ~ s(xb, bs='", bs, "', m=order, k=nknots, fx=", fx_val, ") + ", paste(names(dat.gam)[-1], collapse="+")))
    
    gamfit1 <- gam(formula.gam, family = fam, data = dat.gam, method = smoothness)
  } else {
    stop("Invalid value for 'bs'. Choose 'tr', 'bs', or 'cr'.")
  }
  gamma<- gamfit1$coefficients
  deviance<- gamfit1$deviance
  gcv<- gamfit1$gcv.ubre # to get GCV score
  lambda<- gamfit1$sp # to get tuning parameter
  smoothfun<- gamfit1$linear.predictors
  index<- xb
  fitted<- gamfit1$fitted.values
  logLik_f <- logLik(gamfit1)
  
  output<- list(delta=delta.vec, model=gamfit1, index.coeff=alpha0, sp.coeff=gamma0, lin.coeff=beta0, deviance=deviance, 
                lambda=lambda, smoothfun=smoothfun, index=index, fitted=fitted, logLik=loglik, logLik_f=logLik_f, nknots=nknots)
  class(output)<- "SI"
  return(output)
}

#' Prediction for the GPLSI Model
#'
#' Generates predictions using the estimated nonlinear
#' single-index component and parametric linear component.
#'
#' @param mod A fitted model returned by GPLSI.ps().
#' @param newdata_X Matrix of predictors entering the single index.
#' @param newdata_I Matrix of covariates entering the linear component.
#' @param beta Estimated index coefficient vector
#' (mod$index.coeff).
#' @param method Prediction type, such as "response" or "link".
#'
#' @return A vector of predicted values.
Pred_GPLSI <- function(mod, newdata_X, newdata_I, beta, method="response"){
  
  newdata_Z = as.matrix(newdata_X) %*% as.matrix(beta); colnames(newdata_Z) = c("xb")
  
  colnames(newdata_I) =  names(mod$model$coefficients)[2:(ncol(newdata_I)+1)]
  data = cbind(newdata_Z, newdata_I)
  fit.gam_t = mod$model
  fitted_new = predict.gam(fit.gam_t, data.frame(data), type = method)
  
  return(fitted_new)
}





