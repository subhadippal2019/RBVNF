data {
    int<lower=1> n;          // number of observations
    int<lower=1> p;          // number of predictors
    int<lower=2> d;          // number of response dimensions
    matrix[n,d] y;               // response data
    matrix[n,p] X;  // predictor variable
    matrix[p,p] Sigma_row;   // row covariance (p x p), symmetric PD
    matrix[d,d] Sigma_col;   // column covariance (d x d), symmetric PD
}
transformed data {
    matrix[p,p] L_row = cholesky_decompose(Sigma_row);
    matrix[d,d] L_col = cholesky_decompose(Sigma_col);
}
parameters {
    matrix[p,d] Z;
}
transformed parameters {
    matrix[p,d] beta;
    matrix[n,d] theta;
    real<lower=0> nu;
    array[n] real<lower=0> norm_theta;
    
     beta = L_row * Z * L_col';
     theta = X * beta;
    nu = d/2.0 - 1;
    for (i in 1:n) {
        norm_theta[i] = sqrt(dot_self(theta[i,]));
    }
}
model {
    
    target += std_normal_lpdf(to_vector(Z)); 
    
    for( i in 1:n ){
        target += (nu) * log( norm_theta[i] ) + 
                dot_product(theta[i,], y[i,]) -
                // (d/2.0)*log(2*pi()) -
                log_modified_bessel_first_kind(nu, norm_theta[i]);
    }
}
