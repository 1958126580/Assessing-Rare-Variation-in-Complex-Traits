# ==============================================================================
# Fisher's Method and Related P-Value Combination Methods
# ==============================================================================
#
# Implementation of Fisher's method, Stouffer's method, and related approaches
# for combining p-values from multiple rare variant tests.
#
# Reference: Fisher RA (1932). Statistical Methods for Research Workers.
#
# Based on: Zeggini & Morris, Chapter 8 - Combined Tests
# ==============================================================================

"""
    FisherMethod

Fisher's method for combining p-values.

# Parameters
- `log_transform::Bool`: Use log transformation (default: true)
- `weights::Vector{Float64}`: Optional weights for weighted variants
"""
struct FisherMethod
    log_transform::Bool
    weights::Vector{Float64}

    FisherMethod(; log_transform::Bool=true,
                   weights::Vector{Float64}=Float64[]) = new(log_transform, weights)
end

"""
    fisher_combined(pvalues::Vector{Float64}) -> ACATResult

Combine p-values using Fisher's method.

Fisher's method computes the test statistic:
    χ² = -2 * Σ log(pᵢ)

Under the null hypothesis (all null hypotheses true), this follows
a chi-squared distribution with 2k degrees of freedom.

# Arguments
- `pvalues`: Vector of p-values to combine

# Returns
- `ACATResult`: Combined test result

# Method
1. Compute test statistic: χ² = -2 * Σ log(pᵢ)
2. Compute p-value from χ²(2k) distribution

# Example
```julia
pvals = [0.05, 0.001, 0.1, 0.2]
result = fisher_combined(pvals)
```

# Notes
- Assumes p-values are independent
- Sensitive to small p-values
- Not robust to correlation between tests

# References
- Fisher RA. (1932). Statistical Methods for Research Workers.
"""
function fisher_combined(pvalues::Vector{Float64})::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "Fisher",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Filter valid p-values
    valid_pvals = filter(p -> !isnan(p) && p > 0 && p <= 1, pvalues)

    if isempty(valid_pvals)
        return ACATResult(
            test_name = "Fisher",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = pvalues
        )
    end

    k = length(valid_pvals)

    # Clamp to avoid log(0)
    p_clamped = clamp.(valid_pvals, 1e-300, 1.0)

    # Fisher statistic: χ² = -2 * Σ log(pᵢ)
    chi_sq = -2.0 * sum(log.(p_clamped))

    # P-value from chi-squared distribution with 2k degrees of freedom
    df = 2 * k
    p_combined = ccdf(Chisq(df), chi_sq)

    ACATResult(
        test_name = "Fisher",
        region_id = "combined",
        statistic = chi_sq,
        pvalue = clamp(p_combined, 0.0, 1.0),
        component_pvalues = pvalues,
        component_weights = fill(1.0 / k, k),
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}(
            "method" => "fisher",
            "degrees_of_freedom" => df,
            "n_valid_pvalues" => k
        )
    )
end

"""
    stouffer_combined(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> ACATResult

Combine p-values using Stouffer's method (also known as Z-score method).

Stouffer's method converts p-values to z-scores and combines:
    Z = Σ wᵢ * Φ⁻¹(1 - pᵢ) / √(Σ wᵢ²)

Under the null, Z follows a standard normal distribution.

# Arguments
- `pvalues`: Vector of p-values to combine
- `weights`: Optional weights (default: equal weights)

# Returns
- `ACATResult`: Combined test result

# Example
```julia
pvals = [0.05, 0.001, 0.1]
result = stouffer_combined(pvals)

# Weighted version
result = stouffer_combined(pvals, weights=[1.0, 2.0, 1.0])
```

# References
- Stouffer SA et al. (1949). The American Soldier.
"""
function stouffer_combined(pvalues::Vector{Float64};
                           weights::Vector{Float64}=Float64[])::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "Stouffer",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Filter valid p-values
    valid_idx = [i for i in 1:n if !isnan(pvalues[i]) && pvalues[i] > 0 && pvalues[i] <= 1]

    if isempty(valid_idx)
        return ACATResult(
            test_name = "Stouffer",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = pvalues
        )
    end

    valid_pvals = pvalues[valid_idx]
    k = length(valid_pvals)

    # Set weights
    w = if isempty(weights)
        ones(k)
    else
        weights[valid_idx]
    end

    # Normalize weights
    w = w ./ sqrt(sum(w.^2))

    # Clamp p-values to avoid infinite z-scores
    p_clamped = clamp.(valid_pvals, 1e-300, 1 - 1e-15)

    # Convert to z-scores (one-sided: smaller p = larger z)
    z_scores = quantile.(Normal(), 1.0 .- p_clamped)

    # Weighted sum
    Z = sum(w .* z_scores)

    # P-value (two-sided)
    p_combined = 2.0 * (1.0 - cdf(Normal(), abs(Z)))

    ACATResult(
        test_name = "Stouffer",
        region_id = "combined",
        statistic = Z,
        pvalue = clamp(p_combined, 0.0, 1.0),
        component_pvalues = pvalues,
        component_weights = w,
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}(
            "method" => "stouffer",
            "n_valid_pvalues" => k
        )
    )
end

"""
    minp_combined(pvalues::Vector{Float64}) -> ACATResult

Combine p-values using minimum p-value method (Tippett's method).

The test statistic is the minimum p-value, adjusted for multiple testing:
    p_combined = 1 - (1 - min(pᵢ))^k

# Arguments
- `pvalues`: Vector of p-values

# Returns
- `ACATResult`: Combined test result

# References
- Tippett LHC. (1931). The Methods of Statistics.
"""
function minp_combined(pvalues::Vector{Float64})::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "MinP",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Filter valid p-values
    valid_pvals = filter(p -> !isnan(p) && p > 0 && p <= 1, pvalues)

    if isempty(valid_pvals)
        return ACATResult(
            test_name = "MinP",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = pvalues
        )
    end

    k = length(valid_pvals)

    # Minimum p-value
    min_p = minimum(valid_pvals)

    # Sidak correction (assumes independence)
    p_combined = 1.0 - (1.0 - min_p)^k

    ACATResult(
        test_name = "MinP",
        region_id = "combined",
        statistic = -log10(min_p),
        pvalue = clamp(p_combined, 0.0, 1.0),
        component_pvalues = pvalues,
        component_weights = Float64[],
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}(
            "method" => "minp",
            "min_pvalue" => min_p,
            "n_valid_pvalues" => k
        )
    )
end

"""
    harmonic_mean_pvalue(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> ACATResult

Compute the harmonic mean p-value (HMP) for combining tests.

The HMP is defined as:
    HMP = Σwᵢ / Σ(wᵢ/pᵢ)

And the adjusted p-value for L tests is approximately:
    p_adjusted = min(1, L * HMP)

# Arguments
- `pvalues`: Vector of p-values
- `weights`: Optional weights

# Returns
- `ACATResult`: Combined test result

# References
- Wilson DJ. (2019). The harmonic mean p-value for combining dependent tests.
  PNAS. 116(4):1195-1200.
"""
function harmonic_mean_pvalue(pvalues::Vector{Float64};
                               weights::Vector{Float64}=Float64[])::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "HMP",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Filter valid p-values
    valid_idx = [i for i in 1:n if !isnan(pvalues[i]) && pvalues[i] > 0 && pvalues[i] <= 1]

    if isempty(valid_idx)
        return ACATResult(
            test_name = "HMP",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = pvalues
        )
    end

    valid_pvals = pvalues[valid_idx]
    k = length(valid_pvals)

    # Set weights
    w = if isempty(weights)
        fill(1.0 / k, k)
    else
        w_valid = weights[valid_idx]
        w_valid ./ sum(w_valid)
    end

    # Clamp to avoid division by zero
    p_clamped = clamp.(valid_pvals, 1e-300, 1.0)

    # Harmonic mean
    hmp = sum(w) / sum(w ./ p_clamped)

    # Adjusted p-value (Landau approximation)
    # For large L, use asymptotic formula
    L = k
    p_combined = min(1.0, L * hmp)

    ACATResult(
        test_name = "HMP",
        region_id = "combined",
        statistic = 1.0 / hmp,
        pvalue = p_combined,
        component_pvalues = pvalues,
        component_weights = w,
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}(
            "method" => "harmonic_mean",
            "hmp" => hmp,
            "n_valid_pvalues" => k
        )
    )
end

"""
    simes_combined(pvalues::Vector{Float64}) -> ACATResult

Combine p-values using Simes' method.

Simes' method uses the minimum of adjusted p-values:
    p_combined = min_j { k * p_(j) / j }

where p_(j) is the j-th ordered p-value.

# Arguments
- `pvalues`: Vector of p-values

# Returns
- `ACATResult`: Combined test result

# Notes
- Controls the Type I error rate under certain positive dependencies
- Less conservative than Bonferroni

# References
- Simes RJ. (1986). An improved Bonferroni procedure for multiple tests of
  significance. Biometrika. 73(3):751-754.
"""
function simes_combined(pvalues::Vector{Float64})::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "Simes",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Filter valid p-values
    valid_pvals = filter(p -> !isnan(p) && p > 0 && p <= 1, pvalues)

    if isempty(valid_pvals)
        return ACATResult(
            test_name = "Simes",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = pvalues
        )
    end

    k = length(valid_pvals)

    # Sort p-values
    sorted_p = sort(valid_pvals)

    # Compute adjusted p-values
    adjusted = [k * sorted_p[j] / j for j in 1:k]

    # Simes p-value is the minimum
    p_combined = minimum(adjusted)

    ACATResult(
        test_name = "Simes",
        region_id = "combined",
        statistic = -log10(minimum(sorted_p)),
        pvalue = clamp(p_combined, 0.0, 1.0),
        component_pvalues = pvalues,
        component_weights = Float64[],
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}(
            "method" => "simes",
            "n_valid_pvalues" => k
        )
    )
end

"""
    cct_combined(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> ACATResult

Cauchy Combination Test (CCT) - an alias for ACAT.

# Arguments
- `pvalues`: Vector of p-values
- `weights`: Optional weights

# Returns
- `ACATResult`: Combined test result

# References
- Liu Y, Xie J. (2020). Cauchy Combination Test: A Powerful Test With
  Analytic P-Value Calculation Under Arbitrary Dependency Structures.
"""
function cct_combined(pvalues::Vector{Float64};
                       weights::Vector{Float64}=Float64[])::ACATResult
    # CCT is equivalent to ACAT
    result = acat(pvalues, weights=weights)

    ACATResult(
        test_name = "CCT",
        region_id = result.region_id,
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = result.component_pvalues,
        component_weights = result.component_weights,
        component_names = result.component_names,
        parameters = Dict{String,Any}("method" => "cauchy")
    )
end

"""
    combine_pvalues(pvalues::Vector{Float64}; method::Symbol=:acat,
                    weights::Vector{Float64}=Float64[]) -> ACATResult

Unified interface for p-value combination methods.

# Arguments
- `pvalues`: Vector of p-values
- `method`: Combination method (:fisher, :stouffer, :acat, :minp, :simes, :hmp, :cct)
- `weights`: Optional weights (for methods that support it)

# Returns
- `ACATResult`: Combined test result

# Example
```julia
pvals = [0.01, 0.05, 0.001]

# Fisher's method
result_fisher = combine_pvalues(pvals, method=:fisher)

# ACAT (robust to correlation)
result_acat = combine_pvalues(pvals, method=:acat)

# Weighted Stouffer
result_stouffer = combine_pvalues(pvals, method=:stouffer, weights=[1.0, 2.0, 1.0])
```
"""
function combine_pvalues(pvalues::Vector{Float64};
                          method::Symbol=:acat,
                          weights::Vector{Float64}=Float64[])::ACATResult
    if method == :fisher
        return fisher_combined(pvalues)
    elseif method == :stouffer
        return stouffer_combined(pvalues, weights=weights)
    elseif method == :acat
        return acat(pvalues, weights=weights)
    elseif method == :minp
        return minp_combined(pvalues)
    elseif method == :simes
        return simes_combined(pvalues)
    elseif method == :hmp
        return harmonic_mean_pvalue(pvalues, weights=weights)
    elseif method == :cct
        return cct_combined(pvalues, weights=weights)
    else
        throw(ArgumentError("Unknown combination method: $method. " *
                           "Use :fisher, :stouffer, :acat, :minp, :simes, :hmp, or :cct"))
    end
end

"""
    robust_combine(pvalues::Vector{Float64}; correlation::Matrix{Float64}=Matrix{Float64}(undef,0,0)) -> ACATResult

Robust p-value combination that adapts to correlation structure.

Uses ACAT when tests may be correlated, or Fisher when independent.

# Arguments
- `pvalues`: Vector of p-values
- `correlation`: Optional correlation matrix between tests

# Returns
- `ACATResult`: Combined test result
"""
function robust_combine(pvalues::Vector{Float64};
                         correlation::Matrix{Float64}=Matrix{Float64}(undef,0,0))::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "RobustCombine",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # If correlation matrix provided, check if tests are correlated
    if !isempty(correlation)
        # Check average absolute off-diagonal correlation
        off_diag = Float64[]
        for i in 1:size(correlation, 1)
            for j in (i+1):size(correlation, 2)
                push!(off_diag, abs(correlation[i, j]))
            end
        end

        avg_corr = isempty(off_diag) ? 0.0 : mean(off_diag)

        # If high correlation, use ACAT; otherwise use Fisher
        if avg_corr > 0.3
            result = acat(pvalues)
            return ACATResult(
                test_name = "RobustCombine",
                region_id = result.region_id,
                statistic = result.statistic,
                pvalue = result.pvalue,
                component_pvalues = result.component_pvalues,
                component_weights = result.component_weights,
                component_names = result.component_names,
                parameters = Dict{String,Any}(
                    "method_used" => "acat",
                    "avg_correlation" => avg_corr
                )
            )
        end
    end

    # Default to Fisher for independent tests
    result = fisher_combined(pvalues)

    ACATResult(
        test_name = "RobustCombine",
        region_id = result.region_id,
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = result.component_pvalues,
        component_weights = result.component_weights,
        component_names = result.component_names,
        parameters = Dict{String,Any}("method_used" => "fisher")
    )
end

"""
    combine_test_results(results::Vector{<:Union{BurdenResult, SKATResult}}; method::Symbol=:acat) -> ACATResult

Combine multiple test results using specified method.

# Arguments
- `results`: Vector of test results
- `method`: Combination method

# Returns
- `ACATResult`: Combined result
"""
function combine_test_results(results::Vector{<:Union{BurdenResult, SKATResult}};
                               method::Symbol=:acat)::ACATResult
    pvalues = Float64[]
    names = String[]

    for r in results
        if r isa BurdenResult
            if !isnan(r.pvalue) && r.pvalue > 0
                push!(pvalues, r.pvalue)
                push!(names, "$(r.test_name)_$(r.region_id)")
            end
        elseif r isa SKATResult
            if !isnan(r.pvalue) && r.pvalue > 0
                push!(pvalues, r.pvalue)
                push!(names, "$(r.test_name)_$(r.region_id)")
            end
        end
    end

    result = combine_pvalues(pvalues, method=method)

    ACATResult(
        test_name = "Combined",
        region_id = "multi_test",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = names,
        parameters = Dict{String,Any}(
            "combination_method" => string(method),
            "n_tests_combined" => length(pvalues)
        )
    )
end

