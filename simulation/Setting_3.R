# Setting 3: nonlinear group-specific links and heterogeneous covariates (additional simulation studies)
# Corresponds to Simulation 2 in the original R Markdown.
# Original model functions, DGP, tuning and Monte Carlo calculations retained.
# Draft: not independently run or verified against published tables.
# Seed 123 generates beta; parallel worker RNG is not explicitly seeded.
# HL summary is the proportion of rounded
# p-values strictly greater than 0.05, not the rejection rate.
# Run from a writable working directory. Rcpp requires a C++ toolchain.


library(MASS)
library(gam)
library(mgcv)
library(pROC)
library(caret)
library(Matrix)
library(dplyr)
library(MLmetrics)
library(ResourceSelection)
library(tidyr)
library(splines)
library(foreach)
library(doParallel)
library(Rcpp)

# Original model implementations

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



Pred_SIM <- function(mod, newdata_X, beta, method="response"){
  
  newdata_Z = as.matrix(newdata_X) %*% as.matrix(beta); colnames(newdata_Z) = c("ZZ")
  fit.gam_t = mod$gam_fun
  fitted_new = predict.gam(fit.gam_t, data.frame(newdata_Z), type = method)
  
  return(fitted_new)
}

SIMML_c <- function(y, X, Z=NULL, data=NULL, treatments, degree, knots, method, smoothness, penalize=FALSE, fam, beta.ini=NULL, Maxiter){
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
    while(delta>=1e-4 && gamma_diff>=1e-4 && step<Maxiter){       ### using while loop for iteration, set up a max.iteration time 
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
    smoothfun_f = c()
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
      smoothfun_f[treatments[[i]]] <- smoothfun_tf
      #fitted_tlist[[i]] <- fitted_tf
      fit.gam_tlist[[i]] <- fit.gam_tf
      gam_predictf[treatments[[i]]] <- gam_predict
      fittedY_final[treatments[[i]]] = fitted_tf
      
      indr_logLik[[i]] <- logLik(fit.gam_tf)
      ind_deviance_list[[i]] <- fit.gam_tf$deviance
    }
    loglik_cal = do.call(sum, loglik_indcal)
    ind_logLik = do.call(sum, indr_logLik)
    
    results <- list(beta0_f = beta0, delta = delta, loglik = loglik, step = step, delta_list = delta_list, 
                    loglik_list = loglik_list, loglik_g_list=loglik_g_list, gamma_tlist = gamma_tlist, lambda_tlist = lambda_tlist,     
                    smoothfun_tlist = smoothfun_tlist, induPrelist = induPrelist, 
                    fit.gam_tlist = fit.gam_tlist, gam_predictf = gam_predictf, fittedY_final=fittedY_final, smoothfun_f=smoothfun_f,
                    loglik_cal=loglik_cal, ind_logLik=ind_logLik, ind_deviance_list=ind_deviance_list)
  
  return(results)
}


############################################################################################## SIMML prediction function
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

repara<- function(alpha){
  a<- alpha/alpha[1]
  a/sqrt(sum(a^2))
} 
#y=y; X=X; Z=as.matrix(train_data[,var.I.name10[-1]]); nknots=nknots; order=3; fam= binomial("logit"); maxiter=100; bs="bs"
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
    if(penalize){
      if(bs=="tr"){
      gamfit<- gam(y~s(xb, bs="tr", m=order, k=nknots), offset = Z%*%beta0, family=fam, method=smoothness)
    }
      if(bs=="bs"){
      gamfit<- gam(y~s(xb, bs="bs", m=c(order,2), k=nknots), family=fam, method=smoothness)
    }
      if(bs=="cr"){
      gamfit<- gam(y~s(xb, bs="cr", m=c(order,2), k=nknots), family=fam, method=smoothness)
      }
      }else{
        if(bs=="tr"){
          gamfit<- gam(y~s(xb, bs="tr", m=order, k=nknots, fx = TRUE), offset = Z%*%beta0, family=fam, method=smoothness)
          }
        if(bs=="bs"){
          gamfit<- gam(y~s(xb, bs="bs", m=c(order,2), k=nknots, fx = TRUE), family=fam, method=smoothness)
          }
        if(bs=="cr"){
          gamfit<- gam(y~s(xb, bs="cr", m=c(order,2), k=nknots, fx = TRUE), family=fam, method=smoothness)
        }
        }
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
  if(penalize){
    if(bs=="tr"){
      formula.gam<- as.formula(paste("y~s(xb, bs='tr', m=order, k=nknots)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
      gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
      }
    if(bs=="bs"){
      formula.gam<- as.formula(paste("y~s(xb, bs='bs', m=order, k=nknots)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
      gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
      }
    if(bs=="cr"){
      formula.gam<- as.formula(paste("y~s(xb, bs='cr', m=order, k=nknots)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
      gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
      }
    }else{
      if(bs=="tr"){
        formula.gam<- as.formula(paste("y~s(xb, bs='tr', m=order, k=nknots, fx = TRUE)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
        gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
        }
      if(bs=="bs"){
        formula.gam<- as.formula(paste("y~s(xb, bs='bs', m=order, k=nknots, fx = TRUE)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
        gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
        }
      if(bs=="cr"){
        formula.gam<- as.formula(paste("y~s(xb, bs='cr', m=order, k=nknots, fx = TRUE)+", paste(names(dat.gam)[-1], collapse = "+"), sep = ""))
        gamfit1<- gam(formula.gam, family=fam, data=dat.gam, method=smoothness)
      }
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


Pred_GPLSI <- function(mod, newdata_X, newdata_I, beta, method="response"){
  
  newdata_Z = as.matrix(newdata_X) %*% as.matrix(beta); colnames(newdata_Z) = c("xb")
  
  colnames(newdata_I) =  names(mod$model$coefficients)[2:(ncol(newdata_I)+1)]
  data = cbind(newdata_Z, newdata_I)
  fit.gam_t = mod$model
  fitted_new = predict.gam(fit.gam_t, data.frame(data), type = method)
  
  return(fitted_new)
}

# Sample size N = 6000

### N = 6000
re = 500
nknots = 5

n = 6000
n_1 = 2000
n_2 = 2000
n_3 = 2000
p = 3
w = 0.8 
Industry <- rep(c("A", "B", "C"), each = n/3)

set.seed(123)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
    uniform_values[1] <- runif(1, min = 0, max = 1)
  }
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values/l2_norm
names(beta) <- c("X1", "X2", "X3")
beta

required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(12)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_2 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  
  X1 <- cbind(as.matrix(runif(n_1, 0, 1)),
              as.matrix(rnorm(n_1, 0, 0.2)),
              as.matrix(runif(n_1, 0, 0.98)))
  IniZ_1 <- X1 %*% as.matrix(beta)
  f1 <- exp(IniZ_1) + sin(2*pi*w*IniZ_1) #- 4   
  #if add intercept, beta-diff will become large, around 3, because b1 close to 0, b2 and b2 both negative
  pr1 = 1/(1+exp(-f1))
  y1 = rbinom(n_1, 1, pr1)
  #plot(pr1[order(IniZ_1)] ~ IniZ_1[order(IniZ_1)], type = "l")
  ################################################# simulated data for treatment 2
  X2 <- cbind(as.matrix(runif(n_2, 0, 1)),
              as.matrix(rnorm(n_2, 0, 0.4)),
              as.matrix(runif(n_2, 0, 0.22)))
  IniZ_2 <- X2 %*% as.matrix(beta)
  f2 <- exp(IniZ_2) - cos(2*pi*w*IniZ_2) #-4
  #plot(IniZ_2, f2)
  pr2 = 1/(1+exp(-f2))
  y2 = rbinom(n_2, 1, pr2)
  #plot(pr2[order(IniZ_2)] ~ IniZ_2[order(IniZ_2)], type = "l")
  ################################################# simulated data for treatment 3
  X3 <- cbind(as.matrix(runif(n_3, 0, 1)),
              as.matrix(rnorm(n_3, 0, 0.6)),
              as.matrix(runif(n_3, 0, 0.52)))
  IniZ_3 <- X3 %*% as.matrix(beta)
  f3 <- 2 *IniZ_3 + IniZ_3^2 - 2*IniZ_3^3 #-3
  #plot(IniZ_3, f3)
  pr3 = 1/(1+exp(-f3))
  y3 = rbinom(n_3, 1, pr3)
  #plot(pr3[order(IniZ_3)] ~ IniZ_3[order(IniZ_3)], type = "l")
  ################################################# combined simulated data frame
  df = data.frame(y = c(y1,y2,y3),
                x1=c(X1[,1], X2[,1], X3[,1]),
                x2=c(X1[,2], X2[,2], X3[,2]),
                x3=c(X1[,3], X2[,3], X3[,3]), Industry)
  df$Industry = as.factor(df$Industry)

  y <- as.matrix(df[,1]); colnames(y) <- c("y")
  X <- as.matrix(df[,c(2:(p+1))])
  trt <- list(1:n_1, (n_1 + 1):(n_1 + n_2), (n_1 + n_2 + 1):(n_1 + n_2 + n_3))
  
  dummy_vars = model.matrix(~ Industry - 1, data = df)
  dummy_vars <- as.data.frame(dummy_vars)
  dummy_vars = as.matrix(dummy_vars)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I = as.matrix(dummy_vars[,-1])
  
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=3, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
  end_time_SIM <- Sys.time()
  elapsed_time_SIM <- end_time_SIM - start_time_SIM
  #elapsed_time
  SIM_beta = mod_SIM$beta0_f
  SIM_beta = SIM_beta[match(tolower(names(beta)), tolower(names(SIM_beta)))]
  SIM_beta_diff = sum(abs(SIM_beta - beta))
  SIM_fdiff = mean(abs(mod_SIM$smoothfun - c(f1,f2,f3)))

  ## logistic FE   #################################################    ################################################# 
  formula_FE <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(df[,-1])), collapse = "+"), sep = ""))
  start_time_logi_FE <- Sys.time()
  inilm_FE <- glm(formula_FE, family = binomial, data = df)
  end_time_logi_FE <- Sys.time()
  elapsed_time_logi_FE <- end_time_logi_FE - start_time_logi_FE
  lcoef_FE <- inilm_FE$coefficients                      ### this is the initial beta0
  logi_beta_diff_FE = sum(abs(lcoef_FE[2:(p+1)] - beta))
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=3, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(unlist(mod_SIMML$smoothfun_tlist) - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=3, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta = GPLSI_beta[match(tolower(names(beta)), tolower(names(GPLSI_beta)))]
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(lcoef[2:(p+1)] - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  time_sp = list(elapsed_time_SIMML = elapsed_time_SIMML, elapsed_time_GPLSI=elapsed_time_GPLSI, elapsed_time_SIM = elapsed_time_SIM, 
                 elapsed_time_logi = elapsed_time_logi, elapsed_time_logi_FE = elapsed_time_logi_FE)
  f_diff = list(SIMML_fdiff=SIMML_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_2_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, logi_HL=logi_HL, time_sp=time_sp, 
                             mod_SIMML=mod_SIMML, mod_GPLSI=mod_GPLSI, mod_SIM=mod_SIM, inilm_FE = inilm_FE, inilm = inilm, data = df)
  
  return(simulation_2_result)
  
}

stopCluster(cl)

saveRDS(Simulation_2, "Simulation_2_n6000_rep500_11_27.rds")

# Sample size N = 1800

### N = 1800
re = 500
nknots = 5

n = 1800
n_1 = 600
n_2 = 600
n_3 = 600
p = 3
w = 0.8 
Industry <- rep(c("A", "B", "C"), each = n/3)

set.seed(123)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
    uniform_values[1] <- runif(1, min = 0, max = 1)
  }
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values/l2_norm
names(beta) <- c("X1", "X2", "X3")


required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(12)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_2 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  
  X1 <- cbind(as.matrix(runif(n_1, 0, 1)),
              as.matrix(rnorm(n_1, 0, 0.2)),
              as.matrix(runif(n_1, 0, 0.98)))
  IniZ_1 <- X1 %*% as.matrix(beta)
  f1 <- exp(IniZ_1) + sin(2*pi*w*IniZ_1) #- 4   
  #if add intercept, beta-diff will become large, around 3, because b1 close to 0, b2 and b2 both negative
  pr1 = 1/(1+exp(-f1))
  y1 = rbinom(n_1, 1, pr1)
  #plot(pr1[order(IniZ_1)] ~ IniZ_1[order(IniZ_1)], type = "l")
  ################################################# simulated data for treatment 2
  X2 <- cbind(as.matrix(runif(n_2, 0, 1)),
              as.matrix(rnorm(n_2, 0, 0.4)),
              as.matrix(runif(n_2, 0, 0.22)))
  IniZ_2 <- X2 %*% as.matrix(beta)
  f2 <- exp(IniZ_2) - cos(2*pi*w*IniZ_2) #-4
  #plot(IniZ_2, f2)
  pr2 = 1/(1+exp(-f2))
  y2 = rbinom(n_2, 1, pr2)
  #plot(pr2[order(IniZ_2)] ~ IniZ_2[order(IniZ_2)], type = "l")
  ################################################# simulated data for treatment 3
  X3 <- cbind(as.matrix(runif(n_3, 0, 1)),
              as.matrix(rnorm(n_3, 0, 0.6)),
              as.matrix(runif(n_3, 0, 0.52)))
  IniZ_3 <- X3 %*% as.matrix(beta)
  f3 <- 2 *IniZ_3 + IniZ_3^2 - 2*IniZ_3^3 #-3
  #plot(IniZ_3, f3)
  pr3 = 1/(1+exp(-f3))
  y3 = rbinom(n_3, 1, pr3)
  #plot(pr3[order(IniZ_3)] ~ IniZ_3[order(IniZ_3)], type = "l")
  ################################################# combined simulated data frame
  df = data.frame(y = c(y1,y2,y3),
                x1=c(X1[,1], X2[,1], X3[,1]),
                x2=c(X1[,2], X2[,2], X3[,2]),
                x3=c(X1[,3], X2[,3], X3[,3]), Industry)
  df$Industry = as.factor(df$Industry)

  y <- as.matrix(df[,1]); colnames(y) <- c("y")
  X <- as.matrix(df[,c(2:(p+1))])
  trt <- list(1:n_1, (n_1 + 1):(n_1 + n_2), (n_1 + n_2 + 1):(n_1 + n_2 + n_3))
  
  dummy_vars = model.matrix(~ Industry - 1, data = df)
  dummy_vars <- as.data.frame(dummy_vars)
  dummy_vars = as.matrix(dummy_vars)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I = as.matrix(dummy_vars[,-1])
  
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=3, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
  end_time_SIM <- Sys.time()
  elapsed_time_SIM <- end_time_SIM - start_time_SIM
  #elapsed_time
  SIM_beta = mod_SIM$beta0_f
  SIM_beta = SIM_beta[match(tolower(names(beta)), tolower(names(SIM_beta)))]
  SIM_beta_diff = sum(abs(SIM_beta - beta))
  SIM_fdiff = mean(abs(mod_SIM$smoothfun - c(f1,f2,f3)))

  ## logistic FE   #################################################    ################################################# 
  formula_FE <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(df[,-1])), collapse = "+"), sep = ""))
  start_time_logi_FE <- Sys.time()
  inilm_FE <- glm(formula_FE, family = binomial, data = df)
  end_time_logi_FE <- Sys.time()
  elapsed_time_logi_FE <- end_time_logi_FE - start_time_logi_FE
  lcoef_FE <- inilm_FE$coefficients                      ### this is the initial beta0
  logi_beta_diff_FE = sum(abs(lcoef_FE[2:(p+1)] - beta))
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=3, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(unlist(mod_SIMML$smoothfun_tlist) - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=3, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta = GPLSI_beta[match(tolower(names(beta)), tolower(names(GPLSI_beta)))]
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(lcoef[2:(p+1)] - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  time_sp = list(elapsed_time_SIMML = elapsed_time_SIMML, elapsed_time_GPLSI=elapsed_time_GPLSI, elapsed_time_SIM = elapsed_time_SIM, 
                 elapsed_time_logi = elapsed_time_logi, elapsed_time_logi_FE = elapsed_time_logi_FE)
  f_diff = list(SIMML_fdiff=SIMML_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_2_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, logi_HL=logi_HL, time_sp=time_sp, 
                             mod_SIMML=mod_SIMML, mod_GPLSI=mod_GPLSI, mod_SIM=mod_SIM, inilm_FE = inilm_FE, inilm = inilm, data = df)
  
  return(simulation_2_result)
  
}

stopCluster(cl)

saveRDS(Simulation_2, "Simulation_2_n1800_rep500_11_27.rds")

# Sample size N = 900

### N = 900
re = 500
nknots = 5

n = 900
n_1 = 300
n_2 = 300
n_3 = 300
p = 3
w = 0.8 
Industry <- rep(c("A", "B", "C"), each = n/3)

set.seed(123)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
    uniform_values[1] <- runif(1, min = 0, max = 1)
  }
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values/l2_norm
names(beta) <- c("X1", "X2", "X3")


required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(12)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_2 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  
  X1 <- cbind(as.matrix(runif(n_1, 0, 1)),
              as.matrix(rnorm(n_1, 0, 0.2)),
              as.matrix(runif(n_1, 0, 0.98)))
  IniZ_1 <- X1 %*% as.matrix(beta)
  f1 <- exp(IniZ_1) + sin(2*pi*w*IniZ_1) #- 4   
  #if add intercept, beta-diff will become large, around 3, because b1 close to 0, b2 and b2 both negative
  pr1 = 1/(1+exp(-f1))
  y1 = rbinom(n_1, 1, pr1)
  #plot(pr1[order(IniZ_1)] ~ IniZ_1[order(IniZ_1)], type = "l")
  ################################################# simulated data for treatment 2
  X2 <- cbind(as.matrix(runif(n_2, 0, 1)),
              as.matrix(rnorm(n_2, 0, 0.4)),
              as.matrix(runif(n_2, 0, 0.22)))
  IniZ_2 <- X2 %*% as.matrix(beta)
  f2 <- exp(IniZ_2) - cos(2*pi*w*IniZ_2) #-4
  #plot(IniZ_2, f2)
  pr2 = 1/(1+exp(-f2))
  y2 = rbinom(n_2, 1, pr2)
  #plot(pr2[order(IniZ_2)] ~ IniZ_2[order(IniZ_2)], type = "l")
  ################################################# simulated data for treatment 3
  X3 <- cbind(as.matrix(runif(n_3, 0, 1)),
              as.matrix(rnorm(n_3, 0, 0.6)),
              as.matrix(runif(n_3, 0, 0.52)))
  IniZ_3 <- X3 %*% as.matrix(beta)
  f3 <- 2 *IniZ_3 + IniZ_3^2 - 2*IniZ_3^3 #-3
  #plot(IniZ_3, f3)
  pr3 = 1/(1+exp(-f3))
  y3 = rbinom(n_3, 1, pr3)
  #plot(pr3[order(IniZ_3)] ~ IniZ_3[order(IniZ_3)], type = "l")
  ################################################# combined simulated data frame
  df = data.frame(y = c(y1,y2,y3),
                x1=c(X1[,1], X2[,1], X3[,1]),
                x2=c(X1[,2], X2[,2], X3[,2]),
                x3=c(X1[,3], X2[,3], X3[,3]), Industry)
  df$Industry = as.factor(df$Industry)

  y <- as.matrix(df[,1]); colnames(y) <- c("y")
  X <- as.matrix(df[,c(2:(p+1))])
  trt <- list(1:n_1, (n_1 + 1):(n_1 + n_2), (n_1 + n_2 + 1):(n_1 + n_2 + n_3))
  
  dummy_vars = model.matrix(~ Industry - 1, data = df)
  dummy_vars <- as.data.frame(dummy_vars)
  dummy_vars = as.matrix(dummy_vars)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I = as.matrix(dummy_vars[,-1])
  
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=3, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
  end_time_SIM <- Sys.time()
  elapsed_time_SIM <- end_time_SIM - start_time_SIM
  #elapsed_time
  SIM_beta = mod_SIM$beta0_f
  SIM_beta = SIM_beta[match(tolower(names(beta)), tolower(names(SIM_beta)))]
  SIM_beta_diff = sum(abs(SIM_beta - beta))
  SIM_fdiff = mean(abs(mod_SIM$smoothfun - c(f1,f2,f3)))

  ## logistic FE   #################################################    ################################################# 
  formula_FE <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(df[,-1])), collapse = "+"), sep = ""))
  start_time_logi_FE <- Sys.time()
  inilm_FE <- glm(formula_FE, family = binomial, data = df)
  end_time_logi_FE <- Sys.time()
  elapsed_time_logi_FE <- end_time_logi_FE - start_time_logi_FE
  lcoef_FE <- inilm_FE$coefficients                      ### this is the initial beta0
  logi_beta_diff_FE = sum(abs(lcoef_FE[2:(p+1)] - beta))
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=3, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(unlist(mod_SIMML$smoothfun_tlist) - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=3, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta = GPLSI_beta[match(tolower(names(beta)), tolower(names(GPLSI_beta)))]
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(lcoef[2:(p+1)] - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  time_sp = list(elapsed_time_SIMML = elapsed_time_SIMML, elapsed_time_GPLSI=elapsed_time_GPLSI, elapsed_time_SIM = elapsed_time_SIM, 
                 elapsed_time_logi = elapsed_time_logi, elapsed_time_logi_FE = elapsed_time_logi_FE)
  f_diff = list(SIMML_fdiff=SIMML_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_2_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, logi_HL=logi_HL, time_sp=time_sp, 
                             mod_SIMML=mod_SIMML, mod_GPLSI=mod_GPLSI, mod_SIM=mod_SIM, inilm_FE = inilm_FE, inilm = inilm, data = df)
  
  return(simulation_2_result)
  
}

stopCluster(cl)

saveRDS(Simulation_2, "Simulation_2_n900_rep500_11_27.rds")

# Evaluation: original result extraction

Simulation_test_6000 = readRDS("Simulation_2_n6000_rep500_11_27.rds")
Simulation_test_1800 = readRDS("Simulation_2_n1800_rep500_11_27.rds")
Simulation_test_900 = readRDS("Simulation_2_n900_rep500_11_27.rds")



beta_s1 = c(0.3356710, 0.8176178, -0.4677885)
beta_s2 = c(0.8250914, 0.5387846, -0.1701039)
beta_s3 = c(0.6939049, 0.4254403, -0.1343191, 0.5652034)



re=500
p = 3    ## number of predictors
q = 3    ## number of eta

#############################################################################################################################
################################################### Setting 3 N=6000
#############################################################################################################################
## plot for beta diff
beta_diff_6000 = matrix(NA, nrow = re, ncol = 5)
colnames(beta_diff_6000) <- c("SIMML_beta_diff", "GPLSIM_beta_diff", "SIM_beta_diff", "logiFE_beta_diff", "logi_beta_diff")
rownames(beta_diff_6000) <- paste0("rep_", 1:re)
## plot for \eta diff
f_diff_6000 = matrix(NA, nrow = re, ncol = 5)
colnames(f_diff_6000) <- c("SIMML_f_diff", "GPLSIM_f_diff", "SIM_f_diff", "logiFE_f_diff", "logi_f_diff")
rownames(f_diff_6000) <- paste0("rep_", 1:re)
## plot for auc
auc_6000 = matrix(NA, nrow = re, ncol = 5)
colnames(auc_6000) <- c("SIMML_auc", "GPLSIM_auc", "SIM_auc", "logiFE_auc", "logi_beta_auc")
rownames(auc_6000) <- paste0("rep_", 1:re)
## pseudo
r2_6000 = matrix(NA, nrow = re, ncol = 5)
colnames(r2_6000) <- c("SIMML_r2", "GPLSIM_r2", "SIM_r2", "logiFE_r2", "logi_r2")
rownames(r2_6000) <- paste0("rep_", 1:re)

## HL_test_p
HL_test_6000 = matrix(NA, nrow = re, ncol = 5)
colnames(HL_test_6000) <- c("SIMML_HL", "GPLSIM_HL", "SIM_HL", "logiFE_HL", "logi_HL")
rownames(HL_test_6000) <- paste0("rep_", 1:re)


for (k in 1:re) {
  beta_diff_6000[k,1] = Simulation_test_6000[[k]]$Beta_diff$SIMML_beta_diff
  beta_diff_6000[k,2] = sum(abs(Simulation_test_6000[[k]]$mod_GPLSI$index.coeff - beta_s2))
  beta_diff_6000[k,3] = Simulation_test_6000[[k]]$Beta_diff$SIM_beta_diff
  beta_diff_6000[k,4] = Simulation_test_6000[[k]]$Beta_diff$logi_beta_diff_FE
  beta_diff_6000[k,5] = Simulation_test_6000[[k]]$Beta_diff$logi_beta_diff
  
  f_diff_6000[k,1] = Simulation_test_6000[[k]]$f_diff$SIMML_fdiff
  f_diff_6000[k,2] = Simulation_test_6000[[k]]$f_diff$GPLSI_fdiff
  f_diff_6000[k,3] = Simulation_test_6000[[k]]$f_diff$SIM_fdiff
  f_diff_6000[k,4] = Simulation_test_6000[[k]]$f_diff$logi_fdiff_FE
  f_diff_6000[k,5] = Simulation_test_6000[[k]]$f_diff$logi_fdiff
  
  auc_6000[k,1] = Simulation_test_6000[[k]]$AUC$SIMML_auc
  auc_6000[k,2] = Simulation_test_6000[[k]]$AUC$GPLSI_auc
  auc_6000[k,3] = Simulation_test_6000[[k]]$AUC$SIM_auc
  auc_6000[k,4] = Simulation_test_6000[[k]]$AUC$logi_auc_FE
  auc_6000[k,5] = Simulation_test_6000[[k]]$AUC$logi_auc
  
  r2_6000[k,1] = Simulation_test_6000[[k]]$pseudo$SIMML_R
  r2_6000[k,2] = Simulation_test_6000[[k]]$pseudo$GPLSI_R
  r2_6000[k,3] = Simulation_test_6000[[k]]$pseudo$SIM_R
  r2_6000[k,4] = Simulation_test_6000[[k]]$pseudo$logi_FE_R
  r2_6000[k,5] = Simulation_test_6000[[k]]$pseudo$logi_R
  
  HL_test_6000[k,1] <- round(hoslem.test(Simulation_test_6000[[k]]$data$y, Simulation_test_6000[[k]]$mod_SIMML$fittedY_final)$p.value, 2)
  HL_test_6000[k,2] <- round(hoslem.test(Simulation_test_6000[[k]]$data$y, Simulation_test_6000[[k]]$mod_GPLSI$fitted)$p.value, 2)
  HL_test_6000[k,3] <- round(hoslem.test(Simulation_test_6000[[k]]$data$y, Simulation_test_6000[[k]]$mod_SIM$fittedY)$p.value, 2)
  HL_test_6000[k,4] <- round(hoslem.test(Simulation_test_6000[[k]]$data$y, Simulation_test_6000[[k]]$inilm_FE$fitted.values)$p.value, 2)
  HL_test_6000[k,5] <- round(hoslem.test(Simulation_test_6000[[k]]$data$y, Simulation_test_6000[[k]]$inilm$fitted.values)$p.value, 2)
  
}


#############################################################################################################################
################################################### Setting 3 N=1800
#############################################################################################################################
## plot for beta diff
beta_diff_1800 = matrix(NA, nrow = re, ncol = 5)
colnames(beta_diff_1800) <- c("SIMML_beta_diff", "GPLSIM_beta_diff", "SIM_beta_diff", "logiFE_beta_diff", "logi_beta_diff")
rownames(beta_diff_1800) <- paste0("rep_", 1:re)
## plot for \eta diff
f_diff_1800 = matrix(NA, nrow = re, ncol = 5)
colnames(f_diff_1800) <- c("SIMML_f_diff", "GPLSIM_f_diff", "SIM_f_diff", "logiFE_f_diff", "logi_f_diff")
rownames(f_diff_1800) <- paste0("rep_", 1:re)
## plot for auc
auc_1800 = matrix(NA, nrow = re, ncol = 5)
colnames(auc_1800) <- c("SIMML_auc", "GPLSIM_auc", "SIM_auc", "logiFE_auc", "logi_beta_auc")
rownames(auc_1800) <- paste0("rep_", 1:re)
## pseudo
r2_1800 = matrix(NA, nrow = re, ncol = 5)
colnames(r2_1800) <- c("SIMML_r2", "GPLSIM_r2", "SIM_r2", "logiFE_r2", "logi_r2")
rownames(r2_1800) <- paste0("rep_", 1:re)

## HL_test_p
HL_test_1800 = matrix(NA, nrow = re, ncol = 5)
colnames(HL_test_1800) <- c("SIMML_HL", "GPLSIM_HL", "SIM_HL", "logiFE_HL", "logi_HL")
rownames(HL_test_1800) <- paste0("rep_", 1:re)

for (k in 1:re) {
  beta_diff_1800[k,1] = Simulation_test_1800[[k]]$Beta_diff$SIMML_beta_diff
  beta_diff_1800[k,2] = sum(abs(Simulation_test_1800[[k]]$mod_GPLSI$index.coeff - beta_s2))
  beta_diff_1800[k,3] = Simulation_test_1800[[k]]$Beta_diff$SIM_beta_diff
  beta_diff_1800[k,4] = Simulation_test_1800[[k]]$Beta_diff$logi_beta_diff_FE
  beta_diff_1800[k,5] = Simulation_test_1800[[k]]$Beta_diff$logi_beta_diff
  
  f_diff_1800[k,1] = Simulation_test_1800[[k]]$f_diff$SIMML_fdiff
  f_diff_1800[k,2] = Simulation_test_1800[[k]]$f_diff$GPLSI_fdiff
  f_diff_1800[k,3] = Simulation_test_1800[[k]]$f_diff$SIM_fdiff
  f_diff_1800[k,4] = Simulation_test_1800[[k]]$f_diff$logi_fdiff_FE
  f_diff_1800[k,5] = Simulation_test_1800[[k]]$f_diff$logi_fdiff
  
  auc_1800[k,1] = Simulation_test_1800[[k]]$AUC$SIMML_auc
  auc_1800[k,2] = Simulation_test_1800[[k]]$AUC$GPLSI_auc
  auc_1800[k,3] = Simulation_test_1800[[k]]$AUC$SIM_auc
  auc_1800[k,4] = Simulation_test_1800[[k]]$AUC$logi_auc_FE
  auc_1800[k,5] = Simulation_test_1800[[k]]$AUC$logi_auc
  
  r2_1800[k,1] = Simulation_test_1800[[k]]$pseudo$SIMML_R
  r2_1800[k,2] = Simulation_test_1800[[k]]$pseudo$GPLSI_R
  r2_1800[k,3] = Simulation_test_1800[[k]]$pseudo$SIM_R
  r2_1800[k,4] = Simulation_test_1800[[k]]$pseudo$logi_FE_R
  r2_1800[k,5] = Simulation_test_1800[[k]]$pseudo$logi_R
  
  HL_test_1800[k,1] <- round(hoslem.test(Simulation_test_1800[[k]]$data$y, Simulation_test_1800[[k]]$mod_SIMML$fittedY_final)$p.value, 2)
  HL_test_1800[k,2] <- round(hoslem.test(Simulation_test_1800[[k]]$data$y, Simulation_test_1800[[k]]$mod_GPLSI$fitted)$p.value, 2)
  HL_test_1800[k,3] <- round(hoslem.test(Simulation_test_1800[[k]]$data$y, Simulation_test_1800[[k]]$mod_SIM$fittedY)$p.value, 2)
  HL_test_1800[k,4] <- round(hoslem.test(Simulation_test_1800[[k]]$data$y, Simulation_test_1800[[k]]$inilm_FE$fitted.values)$p.value, 2)
  HL_test_1800[k,5] <- round(hoslem.test(Simulation_test_1800[[k]]$data$y, Simulation_test_1800[[k]]$inilm$fitted.values)$p.value, 2)
  
}

#############################################################################################################################
################################################### Setting 3 N=900
#############################################################################################################################
## plot for beta diff
beta_diff_900 = matrix(NA, nrow = re, ncol = 5)
colnames(beta_diff_900) <- c("SIMML_beta_diff", "GPLSIM_beta_diff", "SIM_beta_diff", "logiFE_beta_diff", "logi_beta_diff")
rownames(beta_diff_900) <- paste0("rep_", 1:re)
## plot for \eta diff
f_diff_900 = matrix(NA, nrow = re, ncol = 5)
colnames(f_diff_900) <- c("SIMML_f_diff", "GPLSIM_f_diff", "SIM_f_diff", "logiFE_f_diff", "logi_f_diff")
rownames(f_diff_900) <- paste0("rep_", 1:re)
## plot for auc
auc_900 = matrix(NA, nrow = re, ncol = 5)
colnames(auc_900) <- c("SIMML_auc", "GPLSIM_auc", "SIM_auc", "logiFE_auc", "logi_beta_auc")
rownames(auc_900) <- paste0("rep_", 1:re)
## pseudo
r2_900 = matrix(NA, nrow = re, ncol = 5)
colnames(r2_900) <- c("SIMML_r2", "GPLSIM_r2", "SIM_r2", "logiFE_r2", "logi_r2")
rownames(r2_900) <- paste0("rep_", 1:re)
## HL_test_p
HL_test_900 = matrix(NA, nrow = re, ncol = 5)
colnames(HL_test_900) <- c("SIMML_HL", "GPLSIM_HL", "SIM_HL", "logiFE_HL", "logi_HL")
rownames(HL_test_900) <- paste0("rep_", 1:re)

for (k in 1:re) {
  beta_diff_900[k,1] = Simulation_test_900[[k]]$Beta_diff$SIMML_beta_diff
  beta_diff_900[k,2] = sum(abs(Simulation_test_900[[k]]$mod_GPLSI$index.coeff - beta_s2))
  beta_diff_900[k,3] = Simulation_test_900[[k]]$Beta_diff$SIM_beta_diff
  beta_diff_900[k,4] = Simulation_test_900[[k]]$Beta_diff$logi_beta_diff_FE
  beta_diff_900[k,5] = Simulation_test_900[[k]]$Beta_diff$logi_beta_diff
  
  f_diff_900[k,1] = Simulation_test_900[[k]]$f_diff$SIMML_fdiff
  f_diff_900[k,2] = Simulation_test_900[[k]]$f_diff$GPLSI_fdiff
  f_diff_900[k,3] = Simulation_test_900[[k]]$f_diff$SIM_fdiff
  f_diff_900[k,4] = Simulation_test_900[[k]]$f_diff$logi_fdiff_FE
  f_diff_900[k,5] = Simulation_test_900[[k]]$f_diff$logi_fdiff
  
  auc_900[k,1] = Simulation_test_900[[k]]$AUC$SIMML_auc
  auc_900[k,2] = Simulation_test_900[[k]]$AUC$GPLSI_auc
  auc_900[k,3] = Simulation_test_900[[k]]$AUC$SIM_auc
  auc_900[k,4] = Simulation_test_900[[k]]$AUC$logi_auc_FE
  auc_900[k,5] = Simulation_test_900[[k]]$AUC$logi_auc
  
  r2_900[k,1] = Simulation_test_900[[k]]$pseudo$SIMML_R
  r2_900[k,2] = Simulation_test_900[[k]]$pseudo$GPLSI_R
  r2_900[k,3] = Simulation_test_900[[k]]$pseudo$SIM_R
  r2_900[k,4] = Simulation_test_900[[k]]$pseudo$logi_FE_R
  r2_900[k,5] = Simulation_test_900[[k]]$pseudo$logi_R
  
  HL_test_900[k,1] <- round(hoslem.test(Simulation_test_900[[k]]$data$y, Simulation_test_900[[k]]$mod_SIMML$fittedY_final)$p.value, 2)
  HL_test_900[k,2] <- round(hoslem.test(Simulation_test_900[[k]]$data$y, Simulation_test_900[[k]]$mod_GPLSI$fitted)$p.value, 2)
  HL_test_900[k,3] <- round(hoslem.test(Simulation_test_900[[k]]$data$y, Simulation_test_900[[k]]$mod_SIM$fittedY)$p.value, 2)
  HL_test_900[k,4] <- round(hoslem.test(Simulation_test_900[[k]]$data$y, Simulation_test_900[[k]]$inilm_FE$fitted.values)$p.value, 2)
  HL_test_900[k,5] <- round(hoslem.test(Simulation_test_900[[k]]$data$y, Simulation_test_900[[k]]$inilm$fitted.values)$p.value, 2)
  
}

# Original table summaries (mean and Monte Carlo SD; HL non-rejection proportion).

simulation_beta <- cbind(
  beta_diff_900[,1], beta_diff_900[,2], beta_diff_900[,3], beta_diff_900[,4], beta_diff_900[,5],
  beta_diff_1800[,1], beta_diff_1800[,2], beta_diff_1800[,3], beta_diff_1800[,4], beta_diff_1800[,5],
  beta_diff_6000[,1], beta_diff_6000[,2], beta_diff_6000[,3], beta_diff_6000[,4], beta_diff_6000[,5]
)
b_900 = rbind(paste(round(apply(simulation_beta[,1:5], 2, mean), 3), "(", round(apply(simulation_beta[,1:5], 2, sd), 3), ")", sep = ""))
b_1800 = rbind(paste(round(apply(simulation_beta[,6:10], 2, mean), 3), "(", round(apply(simulation_beta[,6:10], 2, sd), 3), ")", sep = ""))
b_6000 = rbind(paste(round(apply(simulation_beta[,11:15], 2, mean), 3), "(", round(apply(simulation_beta[,11:15], 2, sd), 3), ")", sep = ""))
b_matrix = rbind(b_900, b_1800, b_6000)
rownames(b_matrix) = c("N=900", "N=1800", "N=6000")
colnames(b_matrix) = c("SIMML_beta_diff","GPLSIM_beta_diff","SIM_beta_diff","logi_beta_diff_FE","logi_beta_diff")
print(b_matrix)
simulation_f <- cbind(
  f_diff_900[,1], f_diff_900[,2], f_diff_900[,3], f_diff_900[,4], f_diff_900[,5],
  f_diff_1800[,1], f_diff_1800[,2], f_diff_1800[,3], f_diff_1800[,4], f_diff_1800[,5],
  f_diff_6000[,1], f_diff_6000[,2], f_diff_6000[,3], f_diff_6000[,4], f_diff_6000[,5]
)
f_900 = rbind(paste(round(apply(simulation_f[,1:5], 2, mean), 3), "(", round(apply(simulation_f[,1:5], 2, sd), 3), ")", sep = ""))
f_1800 = rbind(paste(round(apply(simulation_f[,6:10], 2, mean), 3), "(", round(apply(simulation_f[,6:10], 2, sd), 3), ")", sep = ""))
f_6000 = rbind(paste(round(apply(simulation_f[,11:15], 2, mean), 3), "(", round(apply(simulation_f[,11:15], 2, sd), 3), ")", sep = ""))
f_matrix = rbind(f_900, f_1800, f_6000)
rownames(f_matrix) = c("N=900", "N=1800", "N=6000")
colnames(f_matrix) = c("SIMML_eta_diff","GPLSIM_eta_diff","SIM_eta_diff","logi_eta_diff_FE","logi_eta_diff")
print(f_matrix)
simulation_auc <- cbind(
  auc_900[,1], auc_900[,2], auc_900[,3], auc_900[,4], auc_900[,5],
  auc_1800[,1], auc_1800[,2], auc_1800[,3], auc_1800[,4], auc_1800[,5],
  auc_6000[,1], auc_6000[,2], auc_6000[,3], auc_6000[,4], auc_6000[,5]
)
a_900 = rbind(paste(round(apply(simulation_auc[,1:5], 2, mean), 3), "(", round(apply(simulation_auc[,1:5], 2, sd), 3), ")", sep = ""))
a_1800 = rbind(paste(round(apply(simulation_auc[,6:10], 2, mean), 3), "(", round(apply(simulation_auc[,6:10], 2, sd), 3), ")", sep = ""))
a_6000 = rbind(paste(round(apply(simulation_auc[,11:15], 2, mean), 3), "(", round(apply(simulation_auc[,11:15], 2, sd), 3), ")", sep = ""))
auc_matrix = rbind(a_900, a_1800, a_6000)
rownames(auc_matrix) = c("N=900", "N=1800", "N=6000")
colnames(auc_matrix) = c("SIMML_auc","GPLSIM_auc","SIM_auc","logiFE_auc","logi_auc")
print(auc_matrix)
simulation_r <- cbind(
  r2_900[,1], r2_900[,2], r2_900[,3], r2_900[,4], r2_900[,5],
  r2_1800[,1], r2_1800[,2], r2_1800[,3], r2_1800[,4], r2_1800[,5],
  r2_6000[,1], r2_6000[,2], r2_6000[,3], r2_6000[,4], r2_6000[,5]
)
r_900 = rbind(paste(round(apply(simulation_r[,1:5], 2, mean), 3), "(", round(apply(simulation_r[,1:5], 2, sd), 3), ")", sep = ""))
r_1800 = rbind(paste(round(apply(simulation_r[,6:10], 2, mean), 3), "(", round(apply(simulation_r[,6:10], 2, sd), 3), ")", sep = ""))
r_6000 = rbind(paste(round(apply(simulation_r[,11:15], 2, mean), 3), "(", round(apply(simulation_r[,11:15], 2, sd), 3), ")", sep = ""))
r2_matrix = rbind(r_900, r_1800, r_6000)
rownames(r2_matrix) = c("N=900", "N=1800", "N=6000")
colnames(r2_matrix) = c("SIMML_r2","GPLSIM_r2","SIM_r2","logiFE_r2","logi_r2")
print(r2_matrix)
HL_test_matrix = matrix(NA, ncol = 5, nrow = 3)
colnames(HL_test_matrix) = c("SIMML_HL", "GPLSIM_HL", "SIM_HL", "logiFE_HL", "logi_HL")
rownames(HL_test_matrix) = c("N=900", "N=1800", "N=6000")
HL_test_matrix[1,]=apply(HL_test_900, 2, function(col) round(sum(col > 0.05) / 500, 2))
HL_test_matrix[2,]=apply(HL_test_1800, 2, function(col) round(sum(col > 0.05) / 500, 2))
HL_test_matrix[3,]=apply(HL_test_6000, 2, function(col) round(sum(col > 0.05) / 500, 2))
print(HL_test_matrix)
