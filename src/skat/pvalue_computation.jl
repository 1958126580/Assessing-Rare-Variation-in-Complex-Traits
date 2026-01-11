# ==============================================================================
# SKAT P-value Computation Methods
# ==============================================================================
#
# Implementation of methods for computing p-values for SKAT statistics.
#
# Reference:
# - Davies RB (1980). Algorithm AS 155: The distribution of a linear combination
#   of chi-squared random variables.
# - Liu H et al. (2009). A new chi-square approximation to the distribution of
#   non-negative definite quadratic forms in non-central normal variables.
# - Kuonen D (1999). Saddlepoint approximations for distributions of quadratic forms.
#
# Based on: Zeggini & Morris, Chapter 7
# ==============================================================================

"""
    compute_skat_pvalue(Q::Float64, lambda::Vector{Float64};
                        method::Symbol=:liu) -> Float64

Compute p-value for SKAT statistic Q using eigenvalues.

# Arguments
- `Q`: SKAT test statistic
- `lambda`: Eigenvalues of the kernel matrix under null
- `method`: Method for computing p-value (:davies, :liu, :saddlepoint)

# Returns
- P-value

# Methods
- `:davies`: Davies' exact method (Algorithm AS 155)
- `:liu`: Liu's moment-matching approximation
- `:saddlepoint`: Saddlepoint approximation
"""
function compute_skat_pvalue(Q::Float64, lambda::Vector{Float64};
                             method::Symbol=:liu)::Float64
    if isnan(Q) || Q < 0
        return NaN
    end

    # Filter positive eigenvalues
    lambda_pos = filter(l -> l > 1e-10, lambda)

    if isempty(lambda_pos)
        return 1.0
    end

    if method == :davies
        return davies_pvalue(Q, lambda_pos)
    elseif method == :liu
        return liu_pvalue(Q, lambda_pos)
    elseif method == :saddlepoint
        return saddlepoint_pvalue(Q, lambda_pos)
    else
        error("Unknown method: $method")
    end
end

"""
    davies_pvalue(Q::Float64, lambda::Vector{Float64};
                  acc::Float64=1e-6, lim::Int=10000) -> Float64

Davies' exact method for distribution of weighted chi-squared.

# Arguments
- `Q`: Test statistic
- `lambda`: Eigenvalues (weights)
- `acc`: Accuracy for numerical integration
- `lim`: Limit on number of integration terms

# Returns
- P-value P(Σ λ_j χ²_1 > Q)

# Reference
Davies RB (1980). Algorithm AS 155.
"""
function davies_pvalue(Q::Float64, lambda::Vector{Float64};
                       acc::Float64=1e-6, lim::Int=10000)::Float64
    # All eigenvalues are chi-squared(1) weighted
    n = length(lambda)

    # Integration function
    function integrand(u::Float64)
        rho = 0.0
        theta = 0.0

        for j in 1:n
            r = sqrt(1 + 4 * lambda[j]^2 * u^2)
            rho += 0.5 * log(r)
            theta += atan(2 * lambda[j] * u)
        end

        return sin(0.5 * (theta - Q * u)) * exp(-rho) / u
    end

    # Numerical integration using adaptive quadrature
    # P(Q' > Q) = 0.5 - (1/π) ∫₀^∞ sin(θ - Qu/2) * exp(-ρ) / u du

    # Use QuadGK for integration
    try
        result, _ = quadgk(integrand, 1e-10, Inf, rtol=acc, maxevals=lim)
        pvalue = 0.5 - result / π
        return clamp(pvalue, 0.0, 1.0)
    catch
        # Fall back to Liu method on integration failure
        return liu_pvalue(Q, lambda)
    end
end

"""
    liu_pvalue(Q::Float64, lambda::Vector{Float64}) -> Float64

Liu's moment-matching approximation for SKAT p-value.

# Arguments
- `Q`: SKAT test statistic
- `lambda`: Eigenvalues

# Returns
- P-value using scaled chi-squared approximation

# Reference
Liu H et al. (2009). A new chi-square approximation.
"""
function liu_pvalue(Q::Float64, lambda::Vector{Float64})::Float64
    # Compute cumulants
    c1 = sum(lambda)
    c2 = sum(lambda .^ 2)
    c3 = sum(lambda .^ 3)
    c4 = sum(lambda .^ 4)

    if c2 <= 0
        return 1.0
    end

    # Skewness and kurtosis
    s1 = c3 / c2^1.5
    s2 = c4 / c2^2

    # Parameters for approximation
    if s1^2 > s2
        # Match first three cumulants
        a = 1.0 / (s1 - sqrt(s1^2 - s2))
        delta = s1 * a^3 - a^2
        l = a^2 - 2 * delta
    else
        # Match first two cumulants
        l = 1.0 / s2
        a = sqrt(l)
        delta = 0.0
    end

    # Scale statistic
    muQ = c1
    sigmaQ = sqrt(2 * c2)
    Q_scaled = (Q - muQ) / sigmaQ

    # Transformed statistic
    Q_new = Q_scaled * sqrt(2 * l) + l + delta

    if Q_new <= 0
        return 1.0
    end

    # P-value from chi-squared distribution
    if delta > 0
        # Non-central chi-squared
        pvalue = 1.0 - cdf(NoncentralChisq(l, delta), Q_new)
    else
        # Central chi-squared
        pvalue = 1.0 - cdf(Chisq(l), Q_new)
    end

    return clamp(pvalue, 0.0, 1.0)
end

"""
    saddlepoint_pvalue(Q::Float64, lambda::Vector{Float64};
                       tol::Float64=1e-8) -> Float64

Saddlepoint approximation for SKAT p-value.

# Arguments
- `Q`: SKAT test statistic
- `lambda`: Eigenvalues
- `tol`: Tolerance for root finding

# Returns
- P-value using saddlepoint approximation

# Reference
Kuonen D (1999). Saddlepoint approximations.
"""
function saddlepoint_pvalue(Q::Float64, lambda::Vector{Float64};
                            tol::Float64=1e-8)::Float64
    n = length(lambda)

    # Cumulant generating function K(t) = -0.5 * Σ log(1 - 2*λ_j*t)
    # K'(t) = Σ λ_j / (1 - 2*λ_j*t)
    # K''(t) = 2 * Σ λ_j² / (1 - 2*λ_j*t)²

    function K(t)
        return -0.5 * sum(log.(1.0 .- 2 .* lambda .* t))
    end

    function K_prime(t)
        return sum(lambda ./ (1.0 .- 2 .* lambda .* t))
    end

    function K_double_prime(t)
        return 2.0 * sum(lambda.^2 ./ (1.0 .- 2 .* lambda .* t).^2)
    end

    # Find saddlepoint: solve K'(t_hat) = Q
    # Upper bound: t < 1/(2*max(lambda))
    t_max = 0.5 / maximum(lambda) - tol

    # Newton-Raphson iteration
    t_hat = 0.0
    for _ in 1:100
        f = K_prime(t_hat) - Q
        f_prime = K_double_prime(t_hat)

        if abs(f_prime) < tol
            break
        end

        t_new = t_hat - f / f_prime

        # Keep within bounds
        if t_new >= t_max
            t_new = (t_hat + t_max) / 2
        end
        if t_new <= -t_max
            t_new = (t_hat - t_max) / 2
        end

        if abs(t_new - t_hat) < tol
            t_hat = t_new
            break
        end

        t_hat = t_new
    end

    # Saddlepoint approximation
    w = sign(t_hat) * sqrt(2 * (t_hat * Q - K(t_hat)))
    v = t_hat * sqrt(K_double_prime(t_hat))

    if abs(v) < tol
        return liu_pvalue(Q, lambda)
    end

    # Lugannani-Rice formula
    Φ = cdf(Normal(), w)
    ϕ = pdf(Normal(), w)

    pvalue = 1.0 - Φ - ϕ * (1.0/w - 1.0/v)

    return clamp(pvalue, 0.0, 1.0)
end

"""
    liu_parameters(lambda::Vector{Float64}) -> NamedTuple

Compute Liu approximation parameters.

# Arguments
- `lambda`: Eigenvalues

# Returns
- NamedTuple with parameters: mu, sigma, l, delta
"""
function liu_parameters(lambda::Vector{Float64})
    c1 = sum(lambda)
    c2 = sum(lambda .^ 2)
    c3 = sum(lambda .^ 3)
    c4 = sum(lambda .^ 4)

    s1 = c3 / c2^1.5
    s2 = c4 / c2^2

    if s1^2 > s2
        a = 1.0 / (s1 - sqrt(s1^2 - s2))
        delta = s1 * a^3 - a^2
        l = a^2 - 2 * delta
    else
        l = 1.0 / s2
        delta = 0.0
    end

    return (mu = c1, sigma = sqrt(2 * c2), l = l, delta = delta)
end

"""
    mixture_chisq_pvalue(Q::Float64, lambda::Vector{Float64},
                         df::Vector{Int}) -> Float64

P-value for mixture of chi-squared with different degrees of freedom.

# Arguments
- `Q`: Test statistic
- `lambda`: Weights for each component
- `df`: Degrees of freedom for each component

# Returns
- P-value P(Σ λ_j χ²_{df_j} > Q)
"""
function mixture_chisq_pvalue(Q::Float64, lambda::Vector{Float64},
                              df::Vector{Int})::Float64
    # Expand to equivalent form with df=1 components
    lambda_expanded = Float64[]
    for (l, d) in zip(lambda, df)
        append!(lambda_expanded, fill(l, d))
    end

    return davies_pvalue(Q, lambda_expanded)
end

"""
    compute_pvalue_permutation(Q::Float64, G::Matrix{Float64}, y::Vector{Float64},
                               null_model::NullModel;
                               n_perm::Int=10000,
                               kernel::Symbol=:linear) -> Tuple{Float64, Float64}

Compute p-value using permutation test.

# Arguments
- `Q`: Observed SKAT statistic
- `G`: Genotype matrix
- `y`: Phenotype vector
- `null_model`: Fitted null model
- `n_perm`: Number of permutations
- `kernel`: Kernel type

# Returns
- Tuple of (permutation p-value, standard error)
"""
function compute_pvalue_permutation(Q::Float64, G::Matrix{Float64}, y::Vector{Float64},
                                    null_model::NullModel;
                                    n_perm::Int=10000,
                                    kernel::Symbol=:linear)::Tuple{Float64, Float64}
    n_samples = size(G, 1)
    Q_perm = zeros(n_perm)

    # Residuals under null
    r = null_model.residuals

    # Compute kernel
    K = compute_kernel(G, kernel)

    for b in 1:n_perm
        # Permute residuals
        r_perm = r[randperm(n_samples)]

        # Compute SKAT statistic with permuted residuals
        Q_perm[b] = r_perm' * K * r_perm
    end

    # P-value
    n_greater = sum(Q_perm .>= Q)
    pvalue = (n_greater + 1) / (n_perm + 1)

    # Standard error
    se = sqrt(pvalue * (1 - pvalue) / n_perm)

    return (pvalue, se)
end

"""
    adaptive_pvalue(Q::Float64, lambda::Vector{Float64}) -> Float64

Adaptively choose best p-value computation method.

# Arguments
- `Q`: Test statistic
- `lambda`: Eigenvalues

# Returns
- P-value using most appropriate method
"""
function adaptive_pvalue(Q::Float64, lambda::Vector{Float64})::Float64
    n_lambda = length(lambda)

    if n_lambda == 0 || all(lambda .≤ 0)
        return 1.0
    end

    # Try Davies first for accuracy
    p_davies = davies_pvalue(Q, lambda)

    # Check if Davies gave valid result
    if !isnan(p_davies) && p_davies > 0 && p_davies < 1
        return p_davies
    end

    # Fall back to Liu
    p_liu = liu_pvalue(Q, lambda)

    return p_liu
end

"""
    small_sample_pvalue(Q::Float64, G::Matrix{Float64}, null_model::NullModel;
                        method::Symbol=:bootstrap, n_resamples::Int=10000) -> Float64

P-value computation for small samples using resampling.

# Arguments
- `Q`: Test statistic
- `G`: Genotype matrix
- `null_model`: Null model
- `method`: Resampling method (:bootstrap, :permutation)
- `n_resamples`: Number of resamples

# Returns
- Resampling-based p-value
"""
function small_sample_pvalue(Q::Float64, G::Matrix{Float64}, null_model::NullModel;
                             method::Symbol=:bootstrap, n_resamples::Int=10000)::Float64
    n_samples = size(G, 1)
    r = null_model.residuals

    K = linear_kernel(G)
    Q_null = zeros(n_resamples)

    if method == :bootstrap
        # Wild bootstrap
        for b in 1:n_resamples
            # Rademacher weights
            w = rand([-1.0, 1.0], n_samples)
            r_boot = r .* w
            Q_null[b] = r_boot' * K * r_boot
        end
    else  # permutation
        for b in 1:n_resamples
            idx = randperm(n_samples)
            r_perm = r[idx]
            Q_null[b] = r_perm' * K * r_perm
        end
    end

    pvalue = (sum(Q_null .>= Q) + 1) / (n_resamples + 1)
    return pvalue
end

"""
    conditional_pvalue(Q::Float64, lambda::Vector{Float64},
                       conditioning_value::Float64) -> Float64

Compute conditional p-value given a specific value of auxiliary statistic.

# Arguments
- `Q`: Test statistic
- `lambda`: Eigenvalues
- `conditioning_value`: Value to condition on

# Returns
- Conditional p-value
"""
function conditional_pvalue(Q::Float64, lambda::Vector{Float64},
                            conditioning_value::Float64)::Float64
    # Adjust eigenvalues for conditioning
    lambda_adj = lambda .- conditioning_value
    lambda_pos = filter(l -> l > 0, lambda_adj)

    if isempty(lambda_pos)
        return 1.0
    end

    return liu_pvalue(Q, lambda_pos)
end

