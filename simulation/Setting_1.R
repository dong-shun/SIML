# Setting 1: linear group-specific links (additional simulation studies)
# Draft extracted from original R Markdown; not yet validated against paper tables.
# Original model implementations retained (not the newer R/SIML.R version).
# Original seed sets beta; parallel worker RNG was not explicitly seeded.
# Original evaluation rounds HL p-values and reports non-rejection proportions.
# Original covariance diagonal is 1.1, not 1.0.
# Run from a writable working directory: source("simulation/Setting_1.R", echo=TRUE)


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


# Original model functions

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


# Sample size N = 6000

simulation_3 = list()
nknots = 5
re = 500

n = 6000
n_1 = 2000
n_2 = 2000
n_3 = 2000 


true_shift <- c(0.5, 0, -0.5)   # A, B, C 对应真实函数的截距偏移

p <- 3
cov_matrix <- diag(p) + 0.1
Industry <- rep(c("A", "B", "C"), each = n/3)

# 111
set.seed(12345)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
  uniform_values[1] <- runif(1, min = 0, max = 1)
}
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values / l2_norm
names(beta) <- paste0("X", 1:p)
beta

required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(16)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_3 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = cov_matrix)
  colnames(X) <- paste0("X", 1:p)

  X1 <- X[1:n_1, , drop = FALSE]
  IniZ_1 <- true_shift[1] + X1 %*% beta
  f1 <- IniZ_1
  pr1 <- 1 / (1 + exp(-f1))
  y1 <- rbinom(n_1, 1, pr1)
  
  X2 <- X[(n_1 + 1):(n_1 + n_2), , drop = FALSE]
  IniZ_2 <- X2 %*% beta
  f2 <- true_shift[2] + IniZ_2
  pr2 <- 1 / (1 + exp(-f2))
  y2 <- rbinom(n_2, 1, pr2)
  
  X3 <- X[(n_1 + n_2 + 1):(n_1 + n_2 + n_3), , drop = FALSE]
  IniZ_3 <- X3 %*% beta
  f3 <- true_shift[3] + IniZ_3
  pr3 <- 1 / (1 + exp(-f3))
  y3 <- rbinom(n_3, 1, pr3)

  ################################################################################
  # combined simulated data frame
  df <- data.frame(
    y = c(y1, y2, y3),
    X,
    Industry = factor(Industry)
  )

  y <- as.matrix(df[, "y", drop = FALSE])
  colnames(y) <- "y"

  X_mat <- as.matrix(df[, paste0("X", 1:p)])

  trt <- list(
    1:n_1,
    (n_1 + 1):(n_1 + n_2),
    (n_1 + n_2 + 1):(n_1 + n_2 + n_3))

  dummy_vars <- model.matrix(~ Industry - 1, data = df)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I <- dummy_vars[, -1, drop = FALSE]
    
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=2, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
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
  
  b_FE <- inilm_FE$coefficients[2:(p+1)]
  beta_FE <- b_FE/sqrt(sum(b_FE^2))
  logi_beta_diff_FE = sum(abs(beta_FE - beta))
  
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(mod_SIMML$smoothfun_f - c(f1,f2,f3)))
  
  ## SIMML P  #################################################    ################################################# 
  mod_SIMMLp = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=TRUE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  SIMMLp_beta = mod_SIMMLp$beta0_f
  SIMMLp_beta = SIMMLp_beta[match(tolower(names(beta)), tolower(names(SIMMLp_beta)))]
  SIMMLp_beta_diff = sum(abs(SIMMLp_beta - beta))
  SIMMLp_fdiff = mean(abs(mod_SIMMLp$smoothfun_f - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=2, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  
  b_logi <- inilm$coefficients[2:(p+1)]
  beta_logi <- b_logi/sqrt(sum(b_logi^2))
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(beta_logi - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  SIMMLp_auc = round(roc(as.vector(y), mod_SIMMLp$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  SIMMLp_R <- round(1-sum(y*log(mod_SIMMLp$fittedY_final)+(1-y)*log(1-mod_SIMMLp$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  SIMMLp_HL <- round(hoslem.test(as.vector(y), mod_SIMMLp$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(beta=beta, SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, SIMMLp_beta_diff=SIMMLp_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, SIMMLp_auc=SIMMLp_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  
  f_diff = list(SIMML_fdiff=SIMML_fdiff, SIMMLp_fdiff=SIMMLp_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, SIMMLp_R=SIMMLp_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, SIMMLp_HL=SIMMLp_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_3_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, HL_test=HL_test, data = df)
  
  return(simulation_3_result)
  
}

stopCluster(cl)

saveRDS(Simulation_3, "Simulation_3_n6000_rep500_03_26wp_seed12345.rds") 




b_matrix <- matrix(NA, nrow=500, ncol=6)
f_matrix <- matrix(NA, nrow=500, ncol=6)
auc_matrix<- matrix(NA, nrow=500, ncol=6)
r2_matrix<- matrix(NA, nrow=500, ncol=6)
HL_matrix<- matrix(NA, nrow=500, ncol=6)

Simulation_3 <- readRDS("Simulation_3_n6000_rep500_03_26wp_seed12345.rds")

for (i in 1:500) {
  b_matrix[i,] <- unlist(Simulation_3[[i]]$Beta_diff)
  f_matrix[i,] <- unlist(Simulation_3[[i]]$f_diff)
  auc_matrix[i,] <- unlist(Simulation_3[[i]]$AUC)
  r2_matrix[i,] <- unlist(Simulation_3[[i]]$pseudo)
  HL_matrix[i,] <- unlist(Simulation_3[[i]]$HL_test)
}





round(colMeans(b_matrix[,-2]), 3)
round(apply(b_matrix[,-2], 2, sd), 3)

round(apply(f_matrix[,-2], 2, function(x) mean(x[x <= 50], na.rm = TRUE)), 3)
round(apply(f_matrix[,-2], 2, function(x) sd(x[x <= 50], na.rm = TRUE)), 3)

round(colMeans(auc_matrix[,-2]), 3)
round(apply(auc_matrix[,-2], 2, sd), 3)

round(colMeans(r2_matrix[,-2]), 3)
round(apply(r2_matrix[,-2], 2, sd), 3)

apply(HL_matrix[,-2], 2, function(col) round(sum(col > 0.05) / 500, 2))



# Sample size N = 1800

simulation_3 = list()
nknots = 5
re = 500

n = 1800
n_1 = 600
n_2 = 600
n_3 = 600


true_shift <- c(0.5, 0, -0.5)   # A, B, C 对应真实函数的截距偏移

p <- 3
cov_matrix <- diag(p) + 0.1
Industry <- rep(c("A", "B", "C"), each = n/3)

# 111
set.seed(12345)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
  uniform_values[1] <- runif(1, min = 0, max = 1)
}
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values / l2_norm
names(beta) <- paste0("X", 1:p)
beta

required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(16)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_3 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = cov_matrix)
  colnames(X) <- paste0("X", 1:p)

  X1 <- X[1:n_1, , drop = FALSE]
  IniZ_1 <- true_shift[1] + X1 %*% beta
  f1 <- IniZ_1
  pr1 <- 1 / (1 + exp(-f1))
  y1 <- rbinom(n_1, 1, pr1)
  
  X2 <- X[(n_1 + 1):(n_1 + n_2), , drop = FALSE]
  IniZ_2 <- X2 %*% beta
  f2 <- true_shift[2] + IniZ_2
  pr2 <- 1 / (1 + exp(-f2))
  y2 <- rbinom(n_2, 1, pr2)
  
  X3 <- X[(n_1 + n_2 + 1):(n_1 + n_2 + n_3), , drop = FALSE]
  IniZ_3 <- X3 %*% beta
  f3 <- true_shift[3] + IniZ_3
  pr3 <- 1 / (1 + exp(-f3))
  y3 <- rbinom(n_3, 1, pr3)

  ################################################################################
  # combined simulated data frame
  df <- data.frame(
    y = c(y1, y2, y3),
    X,
    Industry = factor(Industry)
  )

  y <- as.matrix(df[, "y", drop = FALSE])
  colnames(y) <- "y"

  X_mat <- as.matrix(df[, paste0("X", 1:p)])

  trt <- list(
    1:n_1,
    (n_1 + 1):(n_1 + n_2),
    (n_1 + n_2 + 1):(n_1 + n_2 + n_3))

  dummy_vars <- model.matrix(~ Industry - 1, data = df)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I <- dummy_vars[, -1, drop = FALSE]
    
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=2, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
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
  
  b_FE <- inilm_FE$coefficients[2:(p+1)]
  beta_FE <- b_FE/sqrt(sum(b_FE^2))
  logi_beta_diff_FE = sum(abs(beta_FE - beta))
  
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(mod_SIMML$smoothfun_f - c(f1,f2,f3)))
  
  ## SIMML P  #################################################    ################################################# 
  mod_SIMMLp = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=TRUE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  SIMMLp_beta = mod_SIMMLp$beta0_f
  SIMMLp_beta = SIMMLp_beta[match(tolower(names(beta)), tolower(names(SIMMLp_beta)))]
  SIMMLp_beta_diff = sum(abs(SIMMLp_beta - beta))
  SIMMLp_fdiff = mean(abs(mod_SIMMLp$smoothfun_f - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=2, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  
  b_logi <- inilm$coefficients[2:(p+1)]
  beta_logi <- b_logi/sqrt(sum(b_logi^2))
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(beta_logi - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  SIMMLp_auc = round(roc(as.vector(y), mod_SIMMLp$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  SIMMLp_R <- round(1-sum(y*log(mod_SIMMLp$fittedY_final)+(1-y)*log(1-mod_SIMMLp$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  SIMMLp_HL <- round(hoslem.test(as.vector(y), mod_SIMMLp$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(beta=beta, SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, SIMMLp_beta_diff=SIMMLp_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, SIMMLp_auc=SIMMLp_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  
  f_diff = list(SIMML_fdiff=SIMML_fdiff, SIMMLp_fdiff=SIMMLp_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, SIMMLp_R=SIMMLp_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, SIMMLp_HL=SIMMLp_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_3_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, HL_test=HL_test, data = df)
  
  return(simulation_3_result)
  
}

stopCluster(cl)

saveRDS(Simulation_3, "Simulation_3_n1800_rep500_03_26wp_seed12345.rds") 






b_matrix <- matrix(NA, nrow=500, ncol=6)
f_matrix <- matrix(NA, nrow=500, ncol=6)
auc_matrix<- matrix(NA, nrow=500, ncol=6)
r2_matrix<- matrix(NA, nrow=500, ncol=6)
HL_matrix<- matrix(NA, nrow=500, ncol=6)

Simulation_3 <- readRDS("Simulation_3_n1800_rep500_03_26wp_seed12345.rds")

for (i in 1:500) {
  b_matrix[i,] <- unlist(Simulation_3[[i]]$Beta_diff)
  f_matrix[i,] <- unlist(Simulation_3[[i]]$f_diff)
  auc_matrix[i,] <- unlist(Simulation_3[[i]]$AUC)
  r2_matrix[i,] <- unlist(Simulation_3[[i]]$pseudo)
  HL_matrix[i,] <- unlist(Simulation_3[[i]]$HL_test)
}

colSums(f_matrix > 50, na.rm = TRUE)
idx_less_50 <- apply(as.matrix(f_matrix[, -2]), 2, function(x) which(x < 50))




################################################################################# beta
# 对 b_matrix[, -2] 的对应列，只用这些 index 算 mean
b_matrix_less <- sapply(seq_len(ncol(b_matrix[, -2, drop = FALSE])), function(j) {
  x <- b_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
b_matrix_less
# 对 b_matrix[, -2] 的对应列，只用这些 index 算 sd
b_matrix_lesssd <- sapply(seq_len(ncol(b_matrix[, -2, drop = FALSE])), function(j) {
  x <- b_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
b_matrix_lesssd

################################################################################# eta
round(apply(f_matrix[,-2], 2, function(x) mean(x[x <= 50], na.rm = TRUE)), 3)
round(apply(f_matrix[,-2], 2, function(x) sd(x[x <= 50], na.rm = TRUE)), 3)

################################################################################# auc
auc_matrix_less <- sapply(seq_len(ncol(auc_matrix[, -2, drop = FALSE])), function(j) {
  x <- auc_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
auc_matrix_less
auc_matrix_lesssd <- sapply(seq_len(ncol(auc_matrix[, -2, drop = FALSE])), function(j) {
  x <- auc_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
auc_matrix_lesssd
#round(colMeans(auc_matrix[,-2]), 3)
#round(apply(auc_matrix[,-2], 2, sd), 3)

################################################################################# r2
r2_matrix_less <- sapply(seq_len(ncol(r2_matrix[, -2, drop = FALSE])), function(j) {
  x <- r2_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
r2_matrix_less
r2_matrix_lesssd <- sapply(seq_len(ncol(r2_matrix[, -2, drop = FALSE])), function(j) {
  x <- r2_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
r2_matrix_lesssd

#round(colMeans(r2_matrix[,-2]), 3)
#round(apply(r2_matrix[,-2], 2, sd), 3)

################################################################################# HL
#apply(HL_matrix[,-2], 2, function(col) round(sum(col > 0.05) / 500, 2))
HL_sub <- HL_matrix[, -2, drop = FALSE]

HL_prop_less_50 <- sapply(seq_len(ncol(HL_sub)), function(j) {
  x <- HL_sub[idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x > 0.05, na.rm = TRUE), 2)
})

HL_prop_less_50





round(colMeans(b_matrix[,-2]), 3)
round(apply(b_matrix[,-2], 2, sd), 3)

round(apply(f_matrix[,-2], 2, function(x) mean(x[x <= 50], na.rm = TRUE)), 3)
round(apply(f_matrix[,-2], 2, function(x) sd(x[x <= 50], na.rm = TRUE)), 3)

round(colMeans(auc_matrix[,-2]), 3)
round(apply(auc_matrix[,-2], 2, sd), 3)

round(colMeans(r2_matrix[,-2]), 3)
round(apply(r2_matrix[,-2], 2, sd), 3)

apply(HL_matrix[,-2], 2, function(col) round(sum(col > 0.05) / 500, 2))




# Sample size N = 900

simulation_3 = list()
nknots = 5
re = 500

n = 900
n_1 = 300
n_2 = 300
n_3 = 300 


true_shift <- c(0.5, 0, -0.5)   # A, B, C 对应真实函数的截距偏移

p <- 3
cov_matrix <- diag(p) + 0.1
Industry <- rep(c("A", "B", "C"), each = n/3)

# 111
set.seed(12345)
uniform_values <- runif(p, min = -1, max = 1)
if (uniform_values[1] < 0) {
  uniform_values[1] <- runif(1, min = 0, max = 1)
}
l2_norm <- sqrt(sum(uniform_values^2))
beta <- uniform_values / l2_norm
names(beta) <- paste0("X", 1:p)
beta

required_packages <- c("MASS", "gam", "mgcv", "pROC", "caret", "Matrix", 
                       "dplyr", "MLmetrics", "ResourceSelection", "tidyr", "splines", "foreach", "doParallel", "Rcpp")

cl <- makeCluster(16)  
registerDoParallel(cl)  

# Create a foreach loop for parallel computing
Simulation_3 <- foreach(i = 1:re, .packages = required_packages) %dopar% {
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = cov_matrix)
  colnames(X) <- paste0("X", 1:p)

  X1 <- X[1:n_1, , drop = FALSE]
  IniZ_1 <- true_shift[1] + X1 %*% beta
  f1 <- IniZ_1
  pr1 <- 1 / (1 + exp(-f1))
  y1 <- rbinom(n_1, 1, pr1)
  
  X2 <- X[(n_1 + 1):(n_1 + n_2), , drop = FALSE]
  IniZ_2 <- X2 %*% beta
  f2 <- true_shift[2] + IniZ_2
  pr2 <- 1 / (1 + exp(-f2))
  y2 <- rbinom(n_2, 1, pr2)
  
  X3 <- X[(n_1 + n_2 + 1):(n_1 + n_2 + n_3), , drop = FALSE]
  IniZ_3 <- X3 %*% beta
  f3 <- true_shift[3] + IniZ_3
  pr3 <- 1 / (1 + exp(-f3))
  y3 <- rbinom(n_3, 1, pr3)

  ################################################################################
  # combined simulated data frame
  df <- data.frame(
    y = c(y1, y2, y3),
    X,
    Industry = factor(Industry)
  )

  y <- as.matrix(df[, "y", drop = FALSE])
  colnames(y) <- "y"

  X_mat <- as.matrix(df[, paste0("X", 1:p)])

  trt <- list(
    1:n_1,
    (n_1 + 1):(n_1 + n_2),
    (n_1 + n_2 + 1):(n_1 + n_2 + n_3))

  dummy_vars <- model.matrix(~ Industry - 1, data = df)
  colnames(dummy_vars) <- c("I1", "I2", "I3")
  I <- dummy_vars[, -1, drop = FALSE]
    
  ## SIM   #################################################    ################################################# 
  start_time_SIM <- Sys.time()
  mod_SIM = SIM_c(y=y, X=X, data=df, degree=2, knots=nknots, method="bs", smoothness="REML", penalize = FALSE, Maxiter=100)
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
  
  b_FE <- inilm_FE$coefficients[2:(p+1)]
  beta_FE <- b_FE/sqrt(sum(b_FE^2))
  logi_beta_diff_FE = sum(abs(beta_FE - beta))
  
  fitted_values_logi_FE <- inilm_FE$fitted.values
  logi_fdiff_FE = mean(abs(inilm_FE$linear.predictors - c(f1, f2, f3)))
  
  ## SIMML   #################################################    ################################################# 
  start_time_SIMML <- Sys.time()
  mod_SIMML = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=FALSE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  end_time_SIMML <- Sys.time()
  elapsed_time_SIMML <- end_time_SIMML - start_time_SIMML
  #elapsed_time
  SIMML_beta = mod_SIMML$beta0_f
  SIMML_beta = SIMML_beta[match(tolower(names(beta)), tolower(names(SIMML_beta)))]
  SIMML_beta_diff = sum(abs(SIMML_beta - beta))
  SIMML_fdiff = mean(abs(mod_SIMML$smoothfun_f - c(f1,f2,f3)))
  
  ## SIMML P  #################################################    ################################################# 
  mod_SIMMLp = SIMML_c(y=y, X=X, Z=NULL, data=NULL, treatments=trt, degree=2, knots=nknots, method="bs", smoothness="REML", 
                      penalize=TRUE, fam = "binomial", beta.ini=inilm_FE$coefficients[2:(p+1)], Maxiter=100) 
  SIMMLp_beta = mod_SIMMLp$beta0_f
  SIMMLp_beta = SIMMLp_beta[match(tolower(names(beta)), tolower(names(SIMMLp_beta)))]
  SIMMLp_beta_diff = sum(abs(SIMMLp_beta - beta))
  SIMMLp_fdiff = mean(abs(mod_SIMMLp$smoothfun_f - c(f1,f2,f3)))
  
  ## GPLSIM   #################################################    ################################################# 
  start_time_GPLSI <- Sys.time()
  mod_GPLSI = GPLSI.ps(y=y, X=X, Z=I, nknots=nknots, order=2, fam= binomial("logit"), maxiter=100, bs="bs", smoothness="REML", penalize=FALSE)
  end_time_GPLSI <- Sys.time()
  elapsed_time_GPLSI <- end_time_GPLSI - start_time_GPLSI
  #elapsed_time
  GPLSI_beta = mod_GPLSI$index.coeff
  GPLSI_beta_diff = sum(abs(GPLSI_beta - beta))
  GPLSI_fdiff = mean(abs(mod_GPLSI$smoothfun - c(f1,f2,f3)))
  
  ## logistic   #################################################    ################################################# 
  formula <- as.formula(paste(paste(colnames(y), "~"), paste(c(colnames(X)), collapse = "+"), sep = ""))
  start_time_logi <- Sys.time()
  inilm <- glm(formula, family = binomial, data = df)
  end_time_logi <- Sys.time()
  elapsed_time_logi <- end_time_logi - start_time_logi
  lcoef <- inilm$coefficients                      ### this is the initial beta0
  
  b_logi <- inilm$coefficients[2:(p+1)]
  beta_logi <- b_logi/sqrt(sum(b_logi^2))
  #beta0 <- lcoef/sqrt(sum(lcoef^2))
  logi_beta_diff = sum(abs(beta_logi - beta))
  fitted_values_logi <- inilm$fitted.values
  logi_fdiff = mean(abs(inilm$linear.predictors - c(f1, f2, f3)))
  
  ## AUC
  SIMML_auc = round(roc(as.vector(y), mod_SIMML$fittedY_final)$auc, 3)
  SIMMLp_auc = round(roc(as.vector(y), mod_SIMMLp$fittedY_final)$auc, 3)
  GPLSI_auc = round(roc(as.vector(y), mod_GPLSI$fitted)$auc, 3)
  SIM_auc = round(roc(as.vector(y), mod_SIM$fittedY)$auc, 3)
  logi_auc_FE =  round(roc(as.vector(y),fitted_values_logi_FE)$auc, 3)
  logi_auc =  round(roc(as.vector(y),fitted_values_logi)$auc, 3)
  
  ## Pseudo R^2
  null.model <- glm(y~1, family = binomial)
  LL.null <- logLik(null.model)
  SIMML_R <- round(1-sum(y*log(mod_SIMML$fittedY_final)+(1-y)*log(1-mod_SIMML$fittedY_final))/LL.null, 3)
  SIMMLp_R <- round(1-sum(y*log(mod_SIMMLp$fittedY_final)+(1-y)*log(1-mod_SIMMLp$fittedY_final))/LL.null, 3)
  GPLSI_R <- round(1-sum(y*log(mod_GPLSI$fitted)+(1-y)*log(1-mod_GPLSI$fitted))/LL.null, 3)
  SIM_R <- round(1-sum(y*log(mod_SIM$fittedY)+(1-y)*log(1-mod_SIM$fittedY))/LL.null, 3)
  logi_FE_R <- round(1-sum(y*log(fitted_values_logi_FE)+(1-y)*log(1-fitted_values_logi_FE))/LL.null, 3)
  logi_R <- round(1-sum(y*log(fitted_values_logi)+(1-y)*log(1-fitted_values_logi))/LL.null, 3)
  
  ## HL
  SIMML_HL <- round(hoslem.test(as.vector(y), mod_SIMML$fittedY_final)$p.value, 2)
  SIMMLp_HL <- round(hoslem.test(as.vector(y), mod_SIMMLp$fittedY_final)$p.value, 2)
  GPLSI_HL <- round(hoslem.test(as.vector(y), mod_GPLSI$fitted)$p.value, 2)
  SIM_HL <- round(hoslem.test(as.vector(y), mod_SIM$fittedY)$p.value, 2)
  logi_FE_HL <- round(hoslem.test(as.vector(y), fitted_values_logi_FE)$p.value, 2)
  logi_HL <- round(hoslem.test(as.vector(y), fitted_values_logi)$p.value, 2)
  
  
  ## Empirical results collection
  Beta_e = list(beta=beta, SIMML_beta=SIMML_beta, GPLSI_beta=GPLSI_beta, SIM_beta=SIM_beta, beta0_FE=lcoef_FE, logi_beta=lcoef)
  Beta_diff = list(SIMML_beta_diff=SIMML_beta_diff, SIMMLp_beta_diff=SIMMLp_beta_diff, GPLSI_beta_diff=GPLSI_beta_diff, SIM_beta_diff=SIM_beta_diff, logi_beta_diff=logi_beta_diff, logi_beta_diff_FE=logi_beta_diff_FE)
  AUC = list(SIMML_auc=SIMML_auc, SIMMLp_auc=SIMMLp_auc, GPLSI_auc=GPLSI_auc, SIM_auc=SIM_auc, logi_auc_FE=logi_auc_FE, logi_auc=logi_auc)
  
  f_diff = list(SIMML_fdiff=SIMML_fdiff, SIMMLp_fdiff=SIMMLp_fdiff, GPLSI_fdiff=GPLSI_fdiff, SIM_fdiff=SIM_fdiff, logi_fdiff_FE=logi_fdiff_FE, logi_fdiff=logi_fdiff)
  pseudo = list(SIMML_R=SIMML_R, SIMMLp_R=SIMMLp_R, GPLSI_R=GPLSI_R, SIM_R=SIM_R, logi_FE_R=logi_FE_R, logi_R=logi_R)
  HL_test = list(SIMML_HL=SIMML_HL, SIMMLp_HL=SIMMLp_HL, GPLSI_HL=GPLSI_HL, SIM_HL=SIM_HL, logi_FE_HL=logi_FE_HL, logi_HL=logi_HL)
  
  ## Results #################################################   #################################################  
  simulation_3_result = list(Beta_e=Beta_e, Beta_diff=Beta_diff, AUC=AUC, f_diff=f_diff, pseudo=pseudo, HL_test=HL_test, data = df)
  
  return(simulation_3_result)
  
}

stopCluster(cl)

#saveRDS(Simulation_3, "Simulation_3_n900_rep500_03_26wp_seed1.rds") 
saveRDS(Simulation_3, "Simulation_3_n900_rep500_03_26wp_seed12345.rds") 





b_matrix <- matrix(NA, nrow=500, ncol=6)
f_matrix <- matrix(NA, nrow=500, ncol=6)
auc_matrix<- matrix(NA, nrow=500, ncol=6)
r2_matrix<- matrix(NA, nrow=500, ncol=6)
HL_matrix<- matrix(NA, nrow=500, ncol=6)

Simulation_3 <- readRDS("Simulation_3_n900_rep500_03_26wp_seed12345.rds")

for (i in 1:500) {
  b_matrix[i,] <- unlist(Simulation_3[[i]]$Beta_diff)
  f_matrix[i,] <- unlist(Simulation_3[[i]]$f_diff)
  auc_matrix[i,] <- unlist(Simulation_3[[i]]$AUC)
  r2_matrix[i,] <- unlist(Simulation_3[[i]]$pseudo)
  HL_matrix[i,] <- unlist(Simulation_3[[i]]$HL_test)
}
colSums(f_matrix > 50, na.rm = TRUE)

idx_less_50 <- apply(as.matrix(f_matrix[, -2]), 2, function(x) which(x < 50))
#idx_less_50[[1]]




################################################################################# beta
# 对 b_matrix[, -2] 的对应列，只用这些 index 算 mean
b_matrix_less <- sapply(seq_len(ncol(b_matrix[, -2, drop = FALSE])), function(j) {
  x <- b_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
b_matrix_less
# 对 b_matrix[, -2] 的对应列，只用这些 index 算 sd
b_matrix_lesssd <- sapply(seq_len(ncol(b_matrix[, -2, drop = FALSE])), function(j) {
  x <- b_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
b_matrix_lesssd

################################################################################# eta
round(apply(f_matrix[,-2], 2, function(x) mean(x[x <= 50], na.rm = TRUE)), 3)
round(apply(f_matrix[,-2], 2, function(x) sd(x[x <= 50], na.rm = TRUE)), 3)

################################################################################# auc
auc_matrix_less <- sapply(seq_len(ncol(auc_matrix[, -2, drop = FALSE])), function(j) {
  x <- auc_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
auc_matrix_less
auc_matrix_lesssd <- sapply(seq_len(ncol(auc_matrix[, -2, drop = FALSE])), function(j) {
  x <- auc_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
auc_matrix_lesssd
#round(colMeans(auc_matrix[,-2]), 3)
#round(apply(auc_matrix[,-2], 2, sd), 3)

################################################################################# r2
r2_matrix_less <- sapply(seq_len(ncol(r2_matrix[, -2, drop = FALSE])), function(j) {
  x <- r2_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x, na.rm = TRUE), 3)
})
r2_matrix_less
r2_matrix_lesssd <- sapply(seq_len(ncol(r2_matrix[, -2, drop = FALSE])), function(j) {
  x <- r2_matrix[, -2, drop = FALSE][idx_less_50[[j]], j]
  if (length(x) <= 1) NA_real_ else round(sd(x, na.rm = TRUE), 3)
})
r2_matrix_lesssd

#round(colMeans(r2_matrix[,-2]), 3)
#round(apply(r2_matrix[,-2], 2, sd), 3)

################################################################################# HL
#apply(HL_matrix[,-2], 2, function(col) round(sum(col > 0.05) / 500, 2))
HL_sub <- HL_matrix[, -2, drop = FALSE]

HL_prop_less_50 <- sapply(seq_len(ncol(HL_sub)), function(j) {
  x <- HL_sub[idx_less_50[[j]], j]
  if (length(x) == 0) NA_real_ else round(mean(x > 0.05, na.rm = TRUE), 2)
})

HL_prop_less_50

