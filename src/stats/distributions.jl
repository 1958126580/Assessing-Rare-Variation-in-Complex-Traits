# ==============================================================================
# Statistical Distribution Utilities
# ==============================================================================
#
# This module provides distribution functions and p-value computation methods
# for rare variant association testing, including Davies' method for computing
# p-values from weighted chi-squared distributions.
#
# Based on: Wu et al. (2011), Lee et al. (2012), Davies (1980)
# ==============================================================================

"""
    weighted_chisq_pvalue(Q::Float64, eigenvalues::Vector{Float64}; method::Symbol=:davies) -> Float64

Compute p-value for a quadratic form Q = Σ λᵢ χ²ᵢ where χ²ᵢ are independent
chi-squared(1) random variables.

This is the key computation for SKAT p-values.

# Arguments
- `Q`: Observed test statistic
- `eigenvalues`: Eigenvalues (λᵢ) of the kernel matrix
- `method`: P-value computation method
  - `:davies`: Davies' exact method (recommended)
  - `:liu`: Liu et al. moment-matching approximation
  - `:saddlepoint`: Saddlepoint approximation

# Returns
- P-value P(Q' ≥ Q) where Q' follows the mixture of chi-squared distribution

# References
- Davies RB (1980). Algorithm AS 155: The Distribution of a Linear
  Combination of χ² Random Variables.
- Wu MC et al. (2011). Rare-variant association testing for sequencing data.
- Liu H et al. (2009). A new chi-square approximation to the distribution
  of non-negative definite quadratic forms in non-central normal variables.
"""
function weighted_chisq_pvalue(Q::Float64, eigenvalues::Vector{Float64};
                                method::Symbol=:davies)::Float64
    # Remove zero/negative eigenvalues
    λ = filter(x -> x > 1e-10, eigenvalues)

    isempty(λ) && return 1.0
    Q ≤ 0 && return 1.0

    if method == :davies
        return davies_pvalue(Q, λ)
    elseif method == :liu
        return liu_pvalue(Q, λ)
    elseif method == :saddlepoint
        return saddlepoint_pvalue(Q, λ)
    else
        throw(ArgumentError("Unknown method: $method"))
    end
end

"""
    davies_pvalue(Q::Float64, λ::Vector{Float64}) -> Float64

Davies' exact method for computing P(Q' ≥ Q) where Q' = Σ λᵢ χ²ᵢ.

Implementation based on Algorithm AS 155.
"""
function davies_pvalue(Q::Float64, λ::Vector{Float64})::Float64
    n = length(λ)
    n == 0 && return 1.0

    # Handle single eigenvalue case
    if n == 1
        return 1.0 - cdf(Chisq(1), Q / λ[1])
    end

    # Sort eigenvalues in descending order
    λ_sorted = sort(λ, rev=true)

    # Parameters for integration
    lim = 10000  # Integration limit
    acc = 1e-6   # Accuracy

    # Use numerical integration
    result = davies_integrate(Q, λ_sorted, lim, acc)

    # Ensure valid probability
    return clamp(result, 0.0, 1.0)
end

"""
    davies_integrate(Q::Float64, λ::Vector{Float64}, lim::Int, acc::Float64) -> Float64

Numerical integration for Davies' method using the characteristic function.
"""
function davies_integrate(Q::Float64, λ::Vector{Float64}, lim::Int, acc::Float64)::Float64
    n = length(λ)

    # Compute integration bounds
    λ_max = maximum(λ)
    upper = π / (2 * minimum(filter(x -> x > 1e-10, λ)))

    # Characteristic function of Q' - Q
    function integrand(u::Float64)
        if abs(u) < 1e-10
            return 0.0
        end

        # Product of (1 - 2iuλⱼ)^(-1/2)
        log_prod = 0.0
        theta = 0.0

        for λⱼ in λ
            denom = 1.0 + 4.0 * u^2 * λⱼ^2
            log_prod -= 0.25 * log(denom)
            theta -= 0.5 * atan(2 * u * λⱼ)
        end

        theta += u * Q

        # sin(theta) / (π * u) * exp(log_prod)
        return sin(theta) * exp(log_prod) / (π * u)
    end

    # Numerical integration using adaptive quadrature
    try
        integral, _ = quadgk(integrand, 0.0, upper, rtol=acc, maxevals=lim)
        return 0.5 - integral
    catch
        # Fall back to Liu's method if integration fails
        return liu_pvalue(Q, λ)
    end
end

"""
    liu_pvalue(Q::Float64, λ::Vector{Float64}) -> Float64

Liu et al. moment-matching approximation for weighted chi-squared distribution.

Uses a scaled chi-squared approximation: Q ≈ c₁χ²ₐ + c₂
where the parameters are matched using the first 4 moments.
"""
function liu_pvalue(Q::Float64, λ::Vector{Float64})::Float64
    # Compute cumulants
    c1 = sum(λ)           # κ₁ = E[Q]
    c2 = 2 * sum(λ.^2)    # κ₂ = 2Σλ²
    c3 = 8 * sum(λ.^3)    # κ₃ = 8Σλ³
    c4 = 48 * sum(λ.^4)   # κ₄ = 48Σλ⁴

    # Standardized cumulants
    s1 = c3 / c2^1.5
    s2 = c4 / c2^2

    # Determine approximation parameters
    if s1^2 > s2
        # Match 3 moments
        a = 1 / (s1 - sqrt(s1^2 - s2))
        δ = s1 * a^3 - a^2
        l = a^2 - 2 * δ
    else
        # Match 4 moments (use non-central chi-squared)
        a = 1 / s1
        δ = 0.0
        l = 1 / (s1^2)
    end

    # Location and scale
    μ_Q = c1
    σ_Q = sqrt(c2)

    # Degrees of freedom
    df = l

    if δ > 0
        # Non-central chi-squared
        ncp = δ
        Q_standardized = (Q - μ_Q) / σ_Q
        Q_approx = Q_standardized * sqrt(2 * l) + l

        # Ensure positive
        if Q_approx < 0
            return 1.0
        end

        return 1.0 - cdf(NoncentralChisq(df, ncp), Q_approx)
    else
        # Central chi-squared
        Q_standardized = (Q - μ_Q) / σ_Q
        Q_approx = Q_standardized * sqrt(2 * df) + df

        if Q_approx < 0
            return 1.0
        end

        return 1.0 - cdf(Chisq(df), Q_approx)
    end
end

"""
    saddlepoint_pvalue(Q::Float64, λ::Vector{Float64}) -> Float64

Saddlepoint approximation for weighted chi-squared distribution.

More accurate than Liu's method for extreme p-values.
"""
function saddlepoint_pvalue(Q::Float64, λ::Vector{Float64})::Float64
    n = length(λ)
    n == 0 && return 1.0

    # Mean of the distribution
    μ = sum(λ)

    if Q <= μ
        return 1.0
    end

    # Find saddlepoint using Newton-Raphson
    function K(t)
        # Cumulant generating function
        -0.5 * sum(log.(1.0 .- 2 * t * λ))
    end

    function K_prime(t)
        # First derivative
        sum(λ ./ (1.0 .- 2 * t * λ))
    end

    function K_double_prime(t)
        # Second derivative
        2 * sum(λ.^2 ./ (1.0 .- 2 * t * λ).^2)
    end

    # Find saddlepoint t̂ such that K'(t̂) = Q
    t_hat = 0.0
    t_max = 0.5 / maximum(λ) - 1e-6

    for _ in 1:50
        f = K_prime(t_hat) - Q
        f_prime = K_double_prime(t_hat)

        if abs(f) < 1e-10
            break
        end

        step = f / f_prime
        t_new = t_hat - step

        # Ensure we stay in valid domain
        t_hat = clamp(t_new, 0.0, t_max)
    end

    # Compute saddlepoint approximation
    if t_hat <= 0 || t_hat >= t_max
        # Fall back to Liu's method
        return liu_pvalue(Q, λ)
    end

    w = sign(t_hat) * sqrt(2 * (t_hat * Q - K(t_hat)))
    v = t_hat * sqrt(K_double_prime(t_hat))

    # Lugannani-Rice approximation
    if abs(w) < 1e-6
        return 0.5
    end

    p = 1.0 - cdf(Normal(), w) - pdf(Normal(), w) * (1/w - 1/v)

    return clamp(p, 0.0, 1.0)
end

"""
    chi_squared_mixture_quantile(prob::Float64, λ::Vector{Float64}) -> Float64

Compute quantile of weighted chi-squared distribution.

Used for computing critical values.
"""
function chi_squared_mixture_quantile(prob::Float64, λ::Vector{Float64})::Float64
    # Use bisection search
    function target(Q)
        weighted_chisq_pvalue(Q, λ) - (1 - prob)
    end

    # Initial bounds
    lower = 0.0
    upper = sum(λ) * 100

    # Bisection
    for _ in 1:100
        mid = (lower + upper) / 2
        if target(mid) > 0
            lower = mid
        else
            upper = mid
        end

        if upper - lower < 1e-6
            break
        end
    end

    return (lower + upper) / 2
end

"""
    moment_chi_squared(λ::Vector{Float64}, n::Int) -> Float64

Compute nth moment of weighted chi-squared distribution.
E[Q^n] where Q = Σ λᵢ χ²ᵢ
"""
function moment_chi_squared(λ::Vector{Float64}, n::Int)::Float64
    if n == 1
        return sum(λ)
    elseif n == 2
        return sum(λ.^2) * 3 + sum(λ)^2
    else
        # General formula using cumulants would go here
        error("Only first two moments implemented")
    end
end

"""
    skewness_chi_squared(λ::Vector{Float64}) -> Float64

Compute skewness of weighted chi-squared distribution.
"""
function skewness_chi_squared(λ::Vector{Float64})::Float64
    c2 = 2 * sum(λ.^2)
    c3 = 8 * sum(λ.^3)
    return c3 / c2^1.5
end

"""
    kurtosis_chi_squared(λ::Vector{Float64}) -> Float64

Compute excess kurtosis of weighted chi-squared distribution.
"""
function kurtosis_chi_squared(λ::Vector{Float64})::Float64
    c2 = 2 * sum(λ.^2)
    c4 = 48 * sum(λ.^4)
    return c4 / c2^2
end

# ==============================================================================
# Specialized Distributions
# ==============================================================================

"""
    cauchy_cdf(x::Float64) -> Float64

CDF of standard Cauchy distribution. Used in ACAT.
"""
cauchy_cdf(x::Float64) = 0.5 + atan(x) / π

"""
    cauchy_quantile(p::Float64) -> Float64

Quantile of standard Cauchy distribution.
"""
cauchy_quantile(p::Float64) = tan(π * (p - 0.5))

"""
    acat_pvalue(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> Float64

Compute ACAT (Aggregated Cauchy Association Test) combined p-value.

ACAT transforms p-values to Cauchy statistics, takes weighted sum,
and transforms back to p-value. Robust to correlation.

# Arguments
- `pvalues`: Vector of p-values to combine
- `weights`: Optional weights (default: equal weights)

# Returns
- Combined p-value

# Reference
Liu Y et al. (2019). ACAT: A Fast and Powerful P Value Combination Method.
"""
function acat_pvalue(pvalues::Vector{Float64};
                      weights::Vector{Float64}=Float64[])::Float64
    n = length(pvalues)
    n == 0 && return NaN

    # Handle edge cases
    if any(p -> p <= 0, pvalues)
        # P-value of 0 dominates
        return 0.0
    end

    if all(p -> p >= 1, pvalues)
        return 1.0
    end

    # Default equal weights
    w = isempty(weights) ? fill(1.0/n, n) : weights ./ sum(weights)

    # Transform p-values to Cauchy statistics
    # T_j = tan((0.5 - p_j) * π)
    cauchy_stats = [tan((0.5 - p) * π) for p in pvalues]

    # Weighted sum
    T = sum(w .* cauchy_stats)

    # Transform back to p-value
    # Using standard Cauchy survival function
    p_combined = 1.0 - cauchy_cdf(T)

    return clamp(p_combined, 0.0, 1.0)
end

"""
    fisher_method_pvalue(pvalues::Vector{Float64}) -> Float64

Fisher's method for combining p-values.

Test statistic: -2 Σ log(pᵢ) ~ χ²(2n) under H₀
"""
function fisher_method_pvalue(pvalues::Vector{Float64})::Float64
    n = length(pvalues)
    n == 0 && return NaN

    # Handle edge cases
    valid_p = filter(p -> 0 < p < 1, pvalues)
    isempty(valid_p) && return NaN

    if any(p -> p <= 0, pvalues)
        return 0.0
    end

    # Fisher's statistic
    X = -2 * sum(log.(valid_p))

    # P-value from chi-squared distribution
    return 1.0 - cdf(Chisq(2 * length(valid_p)), X)
end

"""
    stouffer_method_pvalue(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> Float64

Stouffer's method (weighted Z-score combination).
"""
function stouffer_method_pvalue(pvalues::Vector{Float64};
                                 weights::Vector{Float64}=Float64[])::Float64
    n = length(pvalues)
    n == 0 && return NaN

    # Convert p-values to z-scores
    z_scores = [quantile(Normal(), 1 - p) for p in pvalues if 0 < p < 1]
    isempty(z_scores) && return NaN

    # Default weights
    w = isempty(weights) ? ones(length(z_scores)) : weights[1:length(z_scores)]

    # Combined Z
    Z = sum(w .* z_scores) / sqrt(sum(w.^2))

    return 1.0 - cdf(Normal(), Z)
end

"""
    harmonic_mean_pvalue(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> Float64

Harmonic mean p-value (HMP) combination.

Reference: Wilson DJ (2019). The harmonic mean p-value for combining dependent tests.
"""
function harmonic_mean_pvalue(pvalues::Vector{Float64};
                               weights::Vector{Float64}=Float64[])::Float64
    n = length(pvalues)
    n == 0 && return NaN

    # Filter valid p-values
    valid_p = filter(p -> 0 < p <= 1, pvalues)
    isempty(valid_p) && return NaN

    # Default equal weights
    w = isempty(weights) ? ones(length(valid_p)) ./ length(valid_p) :
        weights[1:length(valid_p)] ./ sum(weights[1:length(valid_p)])

    # Harmonic mean
    hmp = sum(w) / sum(w ./ valid_p)

    # Adjust for multiple testing (Landau's approximation)
    L = length(valid_p)
    p_corrected = hmp * L * log(L)

    return clamp(p_corrected, 0.0, 1.0)
end
