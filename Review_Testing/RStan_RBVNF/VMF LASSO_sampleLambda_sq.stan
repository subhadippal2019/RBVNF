data {
    int<lower=1> n;          // number of observations
    int<lower=1> p;          // number of predictors
    int<lower=2> d;          // number of response dimensions
    matrix[n,d] y;               // response data
    matrix[n,p] X;  // predictor variable
    //real<lower=0> lambda_sq;   // shape
     real<lower=0> a_lambda;   // shape
     real<lower=0> b_lambda;   // scale
}
parameters {
    matrix[p,d] beta;
     real<lower=0> lambda_sq;
}
transformed parameters {
    matrix[n,d] theta;
    real<lower=0> nu;
    array[n] real<lower=0> norm_theta;
    
    theta = X * beta;
    nu = d/2.0 - 1;
    for (i in 1:n) {
        norm_theta[i] = sqrt(dot_self(theta[i,]));
    }
}
model {
    
    target += double_exponential_lpdf(to_vector(beta) | 0, sqrt(lambda_sq));
     target += inv_gamma_lpdf(lambda_sq | a_lambda, b_lambda);
    
    for( i in 1:n ){
        target += (nu) * log( norm_theta[i] ) + 
                dot_product(theta[i,], y[i,]) -
                // (d/2.0)*log(2*pi()) -
                log_modified_bessel_first_kind(nu, norm_theta[i]);
    }
}