#setwd('subhadip/VMF regression')
setwd('/Users/subhadippal/Desktop/Stan')

schools_data <- list(
    J = 8,
    y = c(28,  8, -3,  7, -1,  1, 18, 12),
    sigma = c(15, 10, 16, 11,  9, 11, 10, 18)
)



library(rstan)
fit1 <- stan(
    file = "schools.stan",  # Stan program
    data = schools_data,    # named list of data
    chains = 4,             # number of Markov chains
    warmup = 1000,          # number of warmup iterations per chain
    iter = 2000,            # total number of iterations per chain
    cores = 1,              # number of cores (could use one per chain)
    refresh = 0             # no progress shown
)
print(fit1, pars=c("theta", "mu", "tau", "lp__"), probs=c(.1,.5,.9))





####################################################



setwd('/Users/subhadippal/Desktop/Stan')
library(rstan)




load('data_lst_dataFrame.RData')
response.var <- data_lst$Y
pred.var <- data_lst$X
n <- nrow(response.var)
p <- ncol(pred.var)
d <- ncol(response.var)
Sigma_row <- diag(100^2,p)
Sigma_col <- diag(1,d)

beta.true <- data_lst$beta




MVF.data <- list( n=n, p=p, d=d,
    y=response.var, X=pred.var,
    Sigma_row=Sigma_row, Sigma_col=Sigma_col)


fit1 <- stan(
    file = "VMF regression.stan",  # Stan program
    data = MVF.data,    # named list of data
    chains = 1,             # number of Markov chains
    warmup = 1000,          # number of warmup iterations per chain
    iter = 2000,            # total number of iterations per chain
    cores = 1,              # number of cores (could use one per chain)
    refresh = 25
)
print(fit1, pars=c("beta", "lp__"), probs=c(.025,.5,.975))

c(beta.true)


load('data_lst_dataFrame_Sparse.RData')

response.var <- data_lst$Y
pred.var <- data_lst$X
n <- nrow(response.var)
p <- ncol(pred.var)
d <- ncol(response.var)

mean( abs(data_lst$beta) )

MVF.data <- list( n=n, p=p, d=d,
    y=response.var, X=pred.var,
    lambda=0.3
    # a_lambda=1, b_lambda=0.01
    )


fit1 <- stan(
    file = "VMF LASSO.stan",  # Stan program
    data = MVF.data,    # named list of data
    chains = 1,             # number of Markov chains
    warmup = 1000,          # number of warmup iterations per chain
    iter = 2000,            # total number of iterations per chain
    cores = 1,              # number of cores (could use one per chain)
    refresh = 25
)

data_lst$beta
print(fit1, pars=c("lambda"), probs=c(.1,.5,.9))
print(fit1, pars=c("lp__"), probs=c(.1,.5,.9))
print(fit1, pars=c("beta"), probs=c(.1,.5,.9))


summary(fit1)$summary[1:(p*d),'mean']




##################


load('data_lst_dataFrame_Sparse.RData')

response.var <- data_lst$Y
pred.var <- data_lst$X
n <- nrow(response.var)
p <- ncol(pred.var)
d <- ncol(response.var)

mean( abs(data_lst$beta) )

MVF.data <- list( n=n, p=p, d=d,
                  y=response.var, X=pred.var,
                  #lambda=0.3
                  a_lambda=1,
                  b_lambda=0.01
)


fit1 <- stan(
    file = "VMF LASSO_sampleLambda.stan",  # Stan program
    data = MVF.data,                       # named list of data
    chains = 1,                            # number of Markov chains
    warmup = 1000,                         # number of warmup iterations per chain
    iter = 2000,                           # total number of iterations per chain
    cores = 1,                             # number of cores (could use one per chain)
    refresh = 25
)


data_lst$beta
print(fit1, pars=c("lambda"), probs=c(.1,.5,.9))
print(fit1, pars=c("lp__"), probs=c(.1,.5,.9))
print(fit1, pars=c("beta"), probs=c(.1,.5,.9))


summary(fit1)$summary[1:(p*d),'mean']






library(RBVNF)
RBVNF::load_packages()
RBVNF::load_additional_packages()


R

MCMC_Sample_Size=2000#
lst_BLASSO_Beta_MCMC  =               MCMC_BLASSO_Dir_regression_sampler_V1( Y=data_lst$Y,
                                                                             X=data_lst$X,
                                                                             prior=NULL,
                                                                             beta_init = NULL,
                                                                             MCSamplerSize =2000,
                                                                             lasso_lambda_spec = list(
                                                                                 Type="SAMPLE",
                                                                                 lasso_lambda=0.01,
                                                                                 hyper_lambda_selector= NULL
                                                                             ))


lst=lst_BLASSO_Beta_MCMC
