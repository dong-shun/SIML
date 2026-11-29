# Single-Index Hazard Model with Multiple Links (SIML)
# Model estimation and prediction
# Author: Shun Dong

# Required packages
library(mgcv)
library(Rcpp)

#' Single-Index Model with Multiple Link Functions (SIML)
#'
#' Estimates a common index coefficient vector and group-specific
#' nonlinear link functions using an iterative estimation procedure.
#'
#' @param y Binary response matrix (n x 1).
#' @param X Matrix of predictors (n x p).
#' @param Z Optional covariates used for initialization.
#' @param data Data frame used for initial GLM estimation.
#' @param treatments List of observation indices for each group.
#' @param degree Spline order specification passed to mgcv.
#' @param knots Spline basis dimension (k in mgcv).
#' @param method Spline basis type (e.g., "bs").
#' @param smoothness Smoothing parameter estimation method.
#' @param penalize Logical; whether to use penalized splines.
#' @param fam Binomial family with a logit link.
#' @param beta.ini Optional initial index coefficient vector.
#' @param Maxiter Maximum number of iterations.
#' @param eps_loglik Log-likelihood convergence tolerance.
#'
#' @return A list containing estimated index coefficients,
#' group-specific spline models, fitted probabilities,
#' log-likelihood values, and convergence diagnostics.
#' @note For the current implementation, users should ensure
#' that the first element of the initial index coefficient
#' vector is strictly positive to preserve predictor ordering.


SIMML_cl <- function(y, X, Z=NULL, data=NULL, treatments, degree, knots, method, smoothness, penalize=FALSE, fam, beta.ini=NULL, Maxiter, eps_loglik=1e-4){
  if(is.null(beta.ini)){
    formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X),colnames(Z), -1), collapse = "+"), sep = ""))
    inilm <- glm(formula, family = fam, data = data)
    coef <- inilm$coefficients[1:ncol(X)]                      ### this is the initial beta0
  }else{
    coef <- beta.ini
  }
  
  ## reorder the X based on the initial beta0 from logistic 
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
  
  p <- length(treatments)                     ### p is the # of treatment
  gamma_pre <- rep(0, p*knots)
  
  step<- 0 
  delta<- 1
  gamma_diff<- 1
  loglik_diff<- 1                 ### change of log-likelihood between iterations
  loglik_pre<- Inf
  
  delta_list = list()
  loglik_list = list()
  loglik_g_list = list()
  cppFunction('
    double logitLoglikCpp(NumericVector alpha_1, NumericVector const_star, NumericMatrix Xstar, NumericVector y) {
    int n = Xstar.nrow();  // Number of rows in Xstar (data points)
    int p = Xstar.ncol();  // Number of columns in Xstar (number of parameters)
    NumericVector eta(n);      // Vector to store the linear predictors
    NumericVector pi(n);       // Vector to store the predicted probabilities
    // Compute eta = const_star + Xstar %*% alpha_1
    for (int i = 0; i < n; ++i) {
        eta[i] = const_star[i];
        for (int j = 0; j < p; ++j) {
            eta[i] += Xstar(i, j) * alpha_1[j];
        }
    }
    // Compute pi = 1 / (1 + exp(-eta))
    for (int i = 0; i < n; ++i) {
        pi[i] = 1.0 / (1.0 + exp(-eta[i]));
    }
    // Adjust probabilities
    for (int i = 0; i < n; ++i) {
        if (pi[i] < 1e-50) pi[i] += 1e-50;
        if (pi[i] == 1.0) pi[i] = 0.99999;
    }
    // Calculate log-likelihood
    double loglik = 0.0;
    for (int i = 0; i < n; ++i) {
        loglik += y[i] * log(pi[i] / (1.0 - pi[i])) + log(1.0 - pi[i]);
    }
    return -loglik;  // Return negative log-likelihood
    }
    ')
  while(delta>=1e-3 && gamma_diff>=1e-3 && loglik_diff>=eps_loglik && step<Maxiter){       ### using while loop for iteration, set up a max.iteration time 
    ### using while loop for iteration, set up a max.iteration time 
    step<- step+1                                               ### using step to count how many iterations during the loop
    gamma_tlist = list()
    induPrelist = c()
    loglik_g = list()
    const_star = c()
    Xstar = matrix(NA, nrow = dim(X)[1], ncol = dim(X)[2])
    
    for (j in 1:p) {
      X_t <- X[treatments[[j]],]
      y_t <- y[treatments[[j]],]
      Z_t <- as.matrix(X_t) %*% as.matrix(beta0)
      if(penalize){
        fit.gam_t <- gam(y_t~ s(Z_t, m = degree, k = knots, bs = method), family = fam, method=smoothness)
      }else{
        fit.gam_t <- gam(y_t~ s(Z_t, m = degree, k = knots, bs = method, fx = TRUE), family = fam, method=smoothness)
      }
      
      gamma_t <- fit.gam_t$coefficients
      #fit.gam1$linear.predictors
      Btr_t_0 <- predict.gam(fit.gam_t, type = "lpmatrix")         ## return the matrix mapping the model coefficients to the predicted linear predictor
      Btr_t_1 <- predict.gam(fit.gam_t, data.frame(Z_t=Z_t+1e-6), type = "lpmatrix")
      Btr_t_deri <- (Btr_t_1 - Btr_t_0)/1e-6        
      ind_pred <- predict.gam(fit.gam_t, type = "response")
      
      const_ind <- Btr_t_0%*%gamma_t - Btr_t_deri%*%gamma_t*Z_t
      Xstar_ind <- as.vector(Btr_t_deri %*% gamma_t) * X_t
      
      const_star[treatments[[j]]] <- const_ind
      Xstar[treatments[[j]], ] <- Xstar_ind
      
      gamma_tlist[[j]] <- as.matrix(fit.gam_t$coefficients)
      induPrelist[treatments[[j]]] <- ind_pred
      loglik_g[[j]] <- logLik(fit.gam_t)
    }
    
    gamma <- do.call(rbind, gamma_tlist)                  ## combine the coefficient for spline basic function for each treatment 
    loglik_g_list[[step]] <- do.call(sum, loglik_g)
    loglik_diff <- abs(as.numeric(loglik_g_list[[step]]) - loglik_pre)   ### |l(s) - l(s-1)|
    loglik_pre <- as.numeric(loglik_g_list[[step]])
    ## 
    optimsolu <- optim(par = beta0, fn = function(alpha_1) logitLoglikCpp(alpha_1, const_star, Xstar, y))
    ita0<- optimsolu$par                                   
    if (ita0[1] < 0) ita0 <- -ita0
    ita0<- (ita0)/sqrt(sum((ita0)^2))
    delta<- max(abs(ita0 - beta0))                        
    delta_list[[step]] <- delta
    
    loglik<- optimsolu$value
    loglik_list[[step]] <- loglik
    gamma_diff <- max(abs(gamma - gamma_pre))              ### compare with gamma
    beta0 <- ita0                                        ## redefine beta0
    gamma_pre <- gamma
    
  } ## while loop end
  
  ## for each treatment
  gamma_tlist = list()
  lambda_tlist = list()
  smoothfun_tlist = list()
  #fitted_tlist = list()
  fit.gam_tlist = list()
  gam_predictf = c()
  fittedY_final = c()
  loglik_indcal = list()
  indr_logLik = list()
  ind_deviance_list = list()
  for (i in 1:p) {
    X_t <- X[treatments[[i]],]
    y_t <- y[treatments[[i]],]
    Z_t <- as.matrix(X_t) %*% as.matrix(beta0)
    if(penalize){
      fit.gam_tf <- gam(y_t~ s(Z_t, bs = method, m = degree, k = knots), family = fam, method=smoothness)
    }else{
      fit.gam_tf <- gam(y_t~ s(Z_t, bs = method, m = degree, k = knots, fx = TRUE), family = fam, method=smoothness)
    }
    gam_predict <- predict(fit.gam_tf, type = "response")
    gamma_tf <- fit.gam_tf$coefficients                    ## or gamma = gamma_pre, should be same
    lambda_tf<- fit.gam_tf$sp                              ## to get tuning parameter
    smoothfun_tf<- fit.gam_tf$linear.predictors            ##  predicted f
    fitted_tf<- fit.gam_tf$fitted.values                   ##  pr = 1/(1+exp(-f)) 
    
    loglik_indcal[[i]]<- sum(y_t*log(fitted_tf/(1-fitted_tf))+log(1-fitted_tf))
    gamma_tlist[[i]] <- gamma_tf
    lambda_tlist[[i]]<- lambda_tf
    smoothfun_tlist[[i]] <- smoothfun_tf
    #fitted_tlist[[i]] <- fitted_tf
    fit.gam_tlist[[i]] <- fit.gam_tf
    gam_predictf[treatments[[i]]] <- gam_predict
    fittedY_final[treatments[[i]]] = fitted_tf
    
    indr_logLik[[i]] <- logLik(fit.gam_tf)
    ind_deviance_list[[i]] <- fit.gam_tf$deviance
  }
  loglik_cal = do.call(sum, loglik_indcal)
  ind_logLik = do.call(sum, indr_logLik)
  
  results <- list(beta0_f = beta0, delta = delta, gamma_diff = gamma_diff, loglik_diff = loglik_diff, loglik = loglik, step = step, delta_list = delta_list, 
                  loglik_list = loglik_list, loglik_g_list=loglik_g_list, gamma_tlist = gamma_tlist, lambda_tlist = lambda_tlist,     
                  smoothfun_tlist = smoothfun_tlist, induPrelist = induPrelist, 
                  fit.gam_tlist = fit.gam_tlist, gam_predictf = gam_predictf, fittedY_final=fittedY_final,
                  loglik_cal=loglik_cal, ind_logLik=ind_logLik, ind_deviance_list=ind_deviance_list)
  
  return(results)
}



#' Prediction for the SIML Model
#'
#' Generates predictions using the estimated common index
#' and group-specific link functions.
#'
#' @param mod A fitted model returned by SIMML_cl().
#' @param newdata_X Matrix of predictors for new observations.
#' @param beta Estimated index coefficient vector.
#' @param treatments_t List of group-specific observation indices,
#' in the same group order as used during model estimation.
#' @param method Prediction type: "response" for probabilities
#' or "link" for log-odds.
#'
#' @return A vector of predictions in observation order.

Pred_SIMML <- function(mod, newdata_X, beta, treatments_t, method="response"){
  
  p = length(treatments_t)
  newdata_Z = as.matrix(newdata_X) %*% as.matrix(beta)
  fittedY_new = c()
  for (k in 1:p) {
    
    ind_Z = newdata_Z[treatments_t[[k]]]
    fit.gam_t = mod$fit.gam_tlist[[k]]
    fitted_ind = predict.gam(fit.gam_t, data.frame(Z_t=ind_Z), type = method)
    fittedY_new[treatments_t[[k]]] = fitted_ind
  }
  return(fittedY_new)
  
}













                       

