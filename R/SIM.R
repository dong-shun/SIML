# Single-Index Model (SIM)
# Model estimation and prediction
# Author: Shun Dong

library(mgcv)
library(Rcpp)

#' Single-Index Model (SIM)
#'
#' Estimates a common index coefficient vector and a
#' nonlinear link function for binary response data.
#'
#' @param y Binary response matrix (n x 1).
#' @param X Matrix of predictors (n x p).
#' @param data Data frame used for initial GLM estimation.
#' @param degree Spline order specification passed to mgcv.
#' @param knots Spline basis dimension (k in mgcv).
#' @param method Spline basis type (e.g., "bs").
#' @param smoothness Smoothing parameter estimation method.
#' @param penalize Logical; whether to use penalized splines.
#' @param Maxiter Maximum number of iterations.
#'
#' @return A list containing estimated index coefficients,
#' the fitted spline model, fitted probabilities,
#' log-likelihood values, and convergence diagnostics.
#'
#' @note The first initial index coefficient should be
#' strictly positive to preserve predictor ordering.

SIM_c <- function(y, X, data, degree, knots, method, smoothness, penalize = FALSE, Maxiter){
  
  #formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X), -1), collapse = "+"), sep = ""))
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  
  inilm <- glm(formula, family = binomial, data = data)
  coef <- inilm$coefficients[2:(ncol(X)+1)]                      ### this is the initial beta0
  
  if(all(coef < 0)) {
    coef <- -coef
    beta0 <- coef/sqrt(sum(coef^2))
  } else {
    index <- which(coef > 0)[1]
    predictors <- X
    X <- cbind(predictors[,index], predictors[,-index])
    lcoef <- c(coef[index], coef[-index])
    beta0 <- lcoef/sqrt(sum(lcoef^2))
  }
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
  
  gamma_pre <- rep(0, knots)
  step<- 0 
  delta<- 1
  gamma_diff<- 1
  
  loglik_list = list()
  loglik_g_list = list()
  delta_list = list()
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
  while(delta>=1e-6 && gamma_diff>=1e-4 && step<Maxiter){                   ### using while loop for iteration, set up a max.iteration time 
    #while(delta>=1e-3 && step<Maxiter){                   ### using while loop for iteration, set up a max.iteration time 
    step<- step+1                                       ### using step to count how many iterations during the loop
    
    Z <- X%*%as.matrix(beta0)                         ### create Z for spline
    #fit.gam <- gam(y~ s(Z, m = degree, k = knots), family = binomial("logit"))      ### fit spline function under modified degree and knots
    if(penalize){
      fit.gam <- gam(y~ s(Z, bs = method, m = degree, k = knots), family = binomial("logit"), method=smoothness)
    }else{
      fit.gam <- gam(y~ s(Z, bs = method, m = degree, k = knots, fx = TRUE), family = binomial("logit"), method=smoothness) 
    }
    gamma <- fit.gam$coefficients                       ### find gamma from sline 
    loglik_g_list[[step]] = logLik(fit.gam)
    
    ## f(u1) = f(uo) + derivative(f(uo)) * (u1 - uo)  Taylor expansion
    fu0 <- predict.gam(fit.gam, type = "lpmatrix")
    fu1 <- predict.gam(fit.gam, data.frame(Z=Z+1e-6), type = "lpmatrix")  ## return the matrix mapping the model coefficients to the predicted linear predictor
    f.deri <- (fu1 - fu0)/1e-6                          ### get the first derivative for B(x)
    
    const<- fu0%*%gamma - f.deri%*%gamma*Z              ### get constant term    
    Xstar <- as.vector(f.deri %*% gamma) * X            ### X star                               
    
    optimsolu <- optim(par = beta0, fn = function(alpha_1) logitLoglikCpp(alpha_1, const, Xstar, y))
    
    ita0<- optimsolu$par
    if (ita0[1] < 0) ita0 <- -ita0
    ita0<- (ita0)/sqrt(sum((ita0)^2))
    
    loglik<- optimsolu$value
    loglik_list[[step]] <- loglik
    
    delta<- max(abs(ita0 - beta0))                       ### compare with beta0
    delta_list[[step]] <- delta
    gamma_diff <- max(abs(gamma - gamma_pre))              ### compare with gamma
    
    beta0 <- ita0                                        ## redefine beta0
    gamma_pre <- gamma
    
  } ## while loop end
  
  ## now this beta0 is what we want, use it to get Zstar
  ita <- Xstar %*% as.matrix(beta0)                   ## this is xb term in SIM 
  
  ZZ <- X%*%as.matrix(beta0)
  #fit.gamf <- gam(y~ s(ZZ, m = degree, k = knots), family = binomial("logit"))
  if(penalize){
    fit.gamf <- gam(y~ s(ZZ, bs = method, m = degree, k = knots), family = binomial("logit"), method=smoothness)
  }else{
    fit.gamf <- gam(y~ s(ZZ, bs = method, m = degree, k = knots, fx = TRUE), family = binomial("logit"), method=smoothness) 
  }
  gamma <- fit.gamf$coefficients                    ## or gamma = gamma_pre, should be same
  lambda<- fit.gamf$sp                              ## to get tuning parameter
  smoothfun<- fit.gamf$linear.predictors            ##  predicted f
  fitted<- fit.gamf$fitted.values                   ##  pr = 1/(1+exp(-f)) 
  loglik_cal <- sum(y*log(fitted/(1-fitted))+log(1-fitted))
  logLik_SIM <- logLik(fit.gamf)
  fit_deviance <- fit.gamf$deviance 
  
  results <- list(beta0_f = beta0, delta = delta, ita = ita, loglik = loglik, step = step, ZZ = ZZ,
                  gamma = gamma, smoothfun = smoothfun, lambda = lambda, fittedY = fitted, gam_fun = fit.gamf, 
                  loglik_list = loglik_list, delta_list = delta_list, loglik_g_list = loglik_g_list,
                  loglik_cal=loglik_cal, logLik_SIM=logLik_SIM, fit_deviance=fit_deviance)
  return(results)
}


#' Prediction for the SIM Model
#'
#' @param mod A fitted model returned by SIM_c().
#' @param newdata_X Matrix of predictors for new observations.
#' @param beta Estimated index coefficient vector.
#' @param method Prediction type: "response" for probabilities
#' or "link" for log-odds.
#'
#' @return A vector of predicted values.
Pred_SIM <- function(mod, newdata_X, beta, method="response"){
  
  newdata_Z = as.matrix(newdata_X) %*% as.matrix(beta); colnames(newdata_Z) = c("ZZ")
  fit.gam_t = mod$gam_fun
  fitted_new = predict.gam(fit.gam_t, data.frame(newdata_Z), type = method)
  
  return(fitted_new)
}

