# ==============================================================================
# Regression Utilities for Association Testing
# ==============================================================================
#
# This module provides regression-based utilities for genetic association
# testing, including score tests, null model fitting, and residual computation.
#
# Based on: Zeggini & Morris, Chapters 5-7
# ==============================================================================

"""
    NullModel

Fitted null model (no genetic effect) for association testing.

# Fields
- `model_type::Symbol`: :linear or :logistic
- `y::Vector{Float64}`: Phenotype values
- `X::Matrix{Float64}`: Covariate matrix (including intercept)
- `fitted::Vector{Float64}`: Fitted values (Xβ for linear, p for logistic)
- `residuals::Vector{Float64}`: Residuals (y - fitted)
- `beta::Vector{Float64}`: Coefficient estimates
- `variance::Float64`: Residual variance (for linear model)
- `weights::Vector{Float64}`: Observation weights (for logistic: p(1-p))
- `V_inv::Matrix{Float64}`: Inverse of covariance matrix
- `sample_indices::Vector{Int}`: Indices of complete cases
"""
struct NullModel
    model_type::Symbol
    y::Vector{Float64}
    X::Matrix{Float64}
    fitted::Vector{Float64}
    residuals::Vector{Float64}
    beta::Vector{Float64}
    variance::Float64
    weights::Vector{Float64}
    V_inv::Matrix{Float64}
    sample_indices::Vector{Int}
end

"""
    fit_null_model(y::Vector{Float64}, X::Matrix{Float64};
                   model_type::Symbol=:auto) -> NullModel

Fit null model (covariates only, no genetic effect) for association testing.

# Arguments
- `y`: Phenotype vector (NaN for missing)
- `X`: Covariate matrix (should include intercept column)
- `model_type`: :linear, :logistic, or :auto (detect from phenotype)

# Returns
- `NullModel`: Fitted null model object

# Example
```julia
# Linear model with intercept and 2 covariates
X = hcat(ones(n), age, sex)
null_model = fit_null_model(bmi, X, model_type=:linear)

# Logistic model for binary outcome
null_model = fit_null_model(Float64.(case_status), X, model_type=:logistic)
```
"""
function fit_null_model(y::Vector{Float64}, X::Matrix{Float64};
                         model_type::Symbol=:auto)::NullModel
    # Find complete cases
    valid_y = .!isnan.(y)
    valid_X = vec(all(.!isnan.(X), dims=2))
    complete = valid_y .& valid_X
    sample_indices = findall(complete)

    y_complete = y[complete]
    X_complete = X[complete, :]

    n = length(y_complete)
    p = size(X_complete, 2)

    # Auto-detect model type
    if model_type == :auto
        unique_y = unique(filter(!isnan, y_complete))
        model_type = length(unique_y) <= 2 ? :logistic : :linear
    end

    if model_type == :linear
        return fit_linear_null(y_complete, X_complete, sample_indices)
    elseif model_type == :logistic
        return fit_logistic_null(y_complete, X_complete, sample_indices)
    else
        throw(ArgumentError("Unknown model type: $model_type"))
    end
end

"""
    fit_linear_null(y::Vector{Float64}, X::Matrix{Float64},
                    sample_indices::Vector{Int}) -> NullModel

Fit linear regression null model.
"""
function fit_linear_null(y::Vector{Float64}, X::Matrix{Float64},
                          sample_indices::Vector{Int})::NullModel
    n = length(y)
    p = size(X, 2)

    # OLS: β = (X'X)^(-1) X'y
    XtX = X' * X
    XtX_inv = pinv(XtX)
    beta = XtX_inv * (X' * y)

    # Fitted values and residuals
    fitted = X * beta
    residuals = y - fitted

    # Residual variance
    variance = sum(residuals.^2) / (n - p)

    # Equal weights for linear model
    weights = ones(n)

    # Inverse covariance (scaled identity for linear model)
    V_inv = Matrix{Float64}(I, n, n) / variance

    NullModel(:linear, y, X, fitted, residuals, beta, variance, weights, V_inv, sample_indices)
end

"""
    fit_logistic_null(y::Vector{Float64}, X::Matrix{Float64},
                      sample_indices::Vector{Int}) -> NullModel

Fit logistic regression null model using IRLS.
"""
function fit_logistic_null(y::Vector{Float64}, X::Matrix{Float64},
                            sample_indices::Vector{Int})::NullModel
    n = length(y)
    p = size(X, 2)

    # Initialize
    beta = zeros(p)
    max_iter = 25
    tol = 1e-8

    # IRLS iteration
    for _ in 1:max_iter
        # Linear predictor
        eta = X * beta

        # Probabilities (with bounds to avoid numerical issues)
        prob = 1.0 ./ (1.0 .+ exp.(-eta))
        prob = clamp.(prob, 1e-10, 1 - 1e-10)

        # Weights
        W = prob .* (1.0 .- prob)

        # Working response
        z = eta + (y - prob) ./ W

        # Weighted least squares update
        XtWX = X' * Diagonal(W) * X
        beta_new = pinv(XtWX) * (X' * Diagonal(W) * z)

        # Check convergence
        if maximum(abs.(beta_new - beta)) < tol
            beta = beta_new
            break
        end

        beta = beta_new
    end

    # Final computations
    eta = X * beta
    fitted = 1.0 ./ (1.0 .+ exp.(-eta))
    fitted = clamp.(fitted, 1e-10, 1 - 1e-10)

    residuals = y - fitted
    weights = fitted .* (1.0 .- fitted)

    # Variance set to 1 for logistic
    variance = 1.0

    # Inverse variance matrix
    V_inv = Diagonal(1.0 ./ weights)

    NullModel(:logistic, y, X, fitted, residuals, beta, variance, weights, V_inv, sample_indices)
end

"""
    add_intercept(X::Matrix{Float64}) -> Matrix{Float64}

Add intercept column to covariate matrix if not present.
"""
function add_intercept(X::Matrix{Float64})::Matrix{Float64}
    n = size(X, 1)

    # Check if intercept already present
    if size(X, 2) > 0 && all(X[:, 1] .≈ 1.0)
        return X
    end

    return hcat(ones(n), X)
end

# ==============================================================================
# Score Test Components
# ==============================================================================

"""
    compute_score_statistic(G::Matrix{Float64}, null_model::NullModel;
                            weights::Vector{Float64}=Float64[]) -> Float64

Compute score statistic for genetic association.

For burden test: S = (G'r)'W(G'r) / σ²
where r is residuals from null model.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `null_model`: Fitted null model
- `weights`: Optional variant weights

# Returns
- Score statistic value
"""
function compute_score_statistic(G::Matrix{Float64}, null_model::NullModel;
                                  weights::Vector{Float64}=Float64[])::Float64
    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]

    # Impute missing genotypes with mean
    n, p = size(G_complete)
    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Apply weights
    if !isempty(weights)
        G_imputed = G_imputed .* weights'
    end

    # Score = G'residuals
    score = G_imputed' * null_model.residuals

    return sum(score.^2) / null_model.variance
end

"""
    compute_burden_score(G::Matrix{Float64}, null_model::NullModel;
                          weights::Vector{Float64}=Float64[]) -> Tuple{Float64, Float64, Float64}

Compute burden test score and variance.

# Returns
- `(score, variance, statistic)`: Score, its variance, and test statistic
"""
function compute_burden_score(G::Matrix{Float64}, null_model::NullModel;
                               weights::Vector{Float64}=Float64[])::Tuple{Float64, Float64, Float64}
    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n, p = size(G_complete)

    # Impute missing genotypes
    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute burden score (weighted sum of genotypes)
    W = isempty(weights) ? ones(p) : weights
    burden = G_imputed * W

    # Adjust for covariates
    X = null_model.X
    P = I - X * pinv(X' * X) * X'
    burden_adj = P * burden

    # Score
    score = burden_adj' * null_model.residuals

    # Variance
    if null_model.model_type == :linear
        variance = null_model.variance * (burden_adj' * burden_adj)
    else
        variance = burden_adj' * Diagonal(null_model.weights) * burden_adj
    end

    variance = max(variance, 1e-10)

    # Test statistic
    statistic = score^2 / variance

    return (score, variance, statistic)
end

"""
    compute_score_test(G::Vector{Float64}, null_model::NullModel) -> Tuple{Float64, Float64, Float64}

Compute score test for a single variant.

# Returns
- `(beta, se, pvalue)`: Effect estimate, standard error, and p-value
"""
function compute_score_test(G::Vector{Float64}, null_model::NullModel)::Tuple{Float64, Float64, Float64}
    # Subset to complete cases and remove missing genotypes
    G_complete = G[null_model.sample_indices]
    valid = .!isnan.(G_complete)

    G_valid = G_complete[valid]
    r_valid = null_model.residuals[valid]
    X_valid = null_model.X[valid, :]

    n = length(G_valid)
    if n < 10 || var(G_valid) < 1e-10
        return (NaN, NaN, NaN)
    end

    # Adjust G for covariates
    P = I - X_valid * pinv(X_valid' * X_valid) * X_valid'
    G_adj = P * G_valid

    # Score and variance
    score = G_adj' * r_valid

    if null_model.model_type == :linear
        variance = null_model.variance * (G_adj' * G_adj)
    else
        weights_valid = null_model.weights[valid]
        variance = G_adj' * Diagonal(weights_valid) * G_adj
    end

    variance = max(variance, 1e-10)

    # Test statistic (chi-squared with 1 df)
    statistic = score^2 / variance
    pvalue = 1 - cdf(Chisq(1), statistic)

    # Effect size estimate
    beta = score / (G_adj' * G_adj)
    se = sqrt(variance) / (G_adj' * G_adj)

    return (beta, se, pvalue)
end

# ==============================================================================
# Covariance and Projection Matrices
# ==============================================================================

"""
    compute_adjusted_genotype_matrix(G::Matrix{Float64}, X::Matrix{Float64}) -> Matrix{Float64}

Adjust genotype matrix for covariates.

G_adj = (I - H) * G where H = X(X'X)^(-1)X' is the hat matrix.
"""
function compute_adjusted_genotype_matrix(G::Matrix{Float64}, X::Matrix{Float64})::Matrix{Float64}
    n = size(G, 1)
    H = X * pinv(X' * X) * X'
    P = Matrix{Float64}(I, n, n) - H
    return P * G
end

"""
    compute_score_covariance(G::Matrix{Float64}, null_model::NullModel) -> Matrix{Float64}

Compute covariance matrix of score vector.

Cov(S) = G' * V * G - G' * V * X * (X' * V * X)^(-1) * X' * V * G

where V is the variance matrix from the null model.
"""
function compute_score_covariance(G::Matrix{Float64}, null_model::NullModel)::Matrix{Float64}
    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n, p = size(G_complete)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    X = null_model.X

    if null_model.model_type == :linear
        # Linear: Cov = σ² * (G' * P * G) where P = I - H
        P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
        return null_model.variance * (G_imputed' * P * G_imputed)
    else
        # Logistic: Cov = G' * W * G - G' * W * X * (X' * W * X)^(-1) * X' * W * G
        W = Diagonal(null_model.weights)
        GtWG = G_imputed' * W * G_imputed
        GtWX = G_imputed' * W * X
        XtWX_inv = pinv(X' * W * X)
        return GtWG - GtWX * XtWX_inv * GtWX'
    end
end

"""
    wald_test(beta::Vector{Float64}, cov::Matrix{Float64};
              contrast::Vector{Float64}=Float64[]) -> Tuple{Float64, Float64}

Perform Wald test for coefficients.

# Arguments
- `beta`: Coefficient estimates
- `cov`: Covariance matrix of estimates
- `contrast`: Linear contrast (default: joint test of all coefficients)

# Returns
- `(statistic, pvalue)`: Wald statistic and p-value
"""
function wald_test(beta::Vector{Float64}, cov::Matrix{Float64};
                    contrast::Vector{Float64}=Float64[])::Tuple{Float64, Float64}
    if isempty(contrast)
        # Joint test
        df = length(beta)
        statistic = beta' * pinv(cov) * beta
    else
        # Linear contrast
        df = 1
        c = contrast
        statistic = (c' * beta)^2 / (c' * cov * c)
    end

    pvalue = 1 - cdf(Chisq(df), statistic)
    return (statistic, pvalue)
end

"""
    likelihood_ratio_test(loglik_full::Float64, loglik_null::Float64, df::Int) -> Float64

Compute likelihood ratio test p-value.
"""
function likelihood_ratio_test(loglik_full::Float64, loglik_null::Float64, df::Int)::Float64
    lr_stat = 2 * (loglik_full - loglik_null)
    return lr_stat > 0 ? 1 - cdf(Chisq(df), lr_stat) : 1.0
end

"""
    effect_size_from_score(score::Float64, variance::Float64,
                            G_squared::Float64) -> Tuple{Float64, Float64}

Convert score test results to effect size estimate and standard error.
"""
function effect_size_from_score(score::Float64, variance::Float64,
                                 G_squared::Float64)::Tuple{Float64, Float64}
    beta = score / G_squared
    se = sqrt(variance) / G_squared
    return (beta, se)
end
