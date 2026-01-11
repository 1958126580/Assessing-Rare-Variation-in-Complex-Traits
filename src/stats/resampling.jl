# ==============================================================================
# Resampling Methods for P-value Computation
# ==============================================================================
#
# This module implements permutation testing and bootstrap methods for
# computing empirical p-values in rare variant association tests.
#
# Based on: Zeggini & Morris, Chapter 5 - Permutation-Based Tests
# ==============================================================================

"""
    PermutationResult

Result of permutation testing.

# Fields
- `observed_statistic::Float64`: Observed test statistic
- `null_distribution::Vector{Float64}`: Null distribution from permutations
- `pvalue::Float64`: Empirical p-value
- `n_permutations::Int`: Number of permutations performed
- `n_extreme::Int`: Count of permuted statistics >= observed
"""
struct PermutationResult
    observed_statistic::Float64
    null_distribution::Vector{Float64}
    pvalue::Float64
    n_permutations::Int
    n_extreme::Int
end

"""
    permutation_test(test_function::Function, y::Vector{Float64},
                      n_perm::Int=1000; seed::Int=42) -> PermutationResult

Perform permutation test by randomly permuting phenotype values.

# Arguments
- `test_function`: Function that computes test statistic from phenotype
- `y`: Phenotype vector
- `n_perm`: Number of permutations
- `seed`: Random seed for reproducibility

# Returns
- `PermutationResult`: Permutation test results

# Example
```julia
# Define test statistic function
function compute_stat(y_perm)
    # Recompute null model and test statistic
    null_perm = fit_null_model(y_perm, X)
    return compute_score_statistic(G, null_perm)
end

result = permutation_test(compute_stat, y, 10000)
```
"""
function permutation_test(test_function::Function, y::Vector{Float64},
                           n_perm::Int=1000; seed::Int=42)::PermutationResult
    Random.seed!(seed)

    # Compute observed statistic
    observed = test_function(y)

    # Generate null distribution
    null_stats = zeros(n_perm)
    n_extreme = 0

    for i in 1:n_perm
        # Permute phenotype
        y_perm = shuffle(y)

        # Compute statistic
        null_stats[i] = test_function(y_perm)

        # Count extreme values
        if null_stats[i] >= observed
            n_extreme += 1
        end
    end

    # Empirical p-value with continuity correction
    pvalue = (n_extreme + 1) / (n_perm + 1)

    PermutationResult(observed, null_stats, pvalue, n_perm, n_extreme)
end

"""
    adaptive_permutation_test(test_function::Function, y::Vector{Float64};
                               min_perm::Int=100, max_perm::Int=100000,
                               early_stop_count::Int=10,
                               seed::Int=42) -> PermutationResult

Perform adaptive permutation test that stops early if enough extreme values observed.

This is more efficient for non-significant tests while maintaining accuracy
for significant results.

# Arguments
- `test_function`: Function computing test statistic
- `y`: Phenotype vector
- `min_perm`: Minimum number of permutations
- `max_perm`: Maximum number of permutations
- `early_stop_count`: Stop when this many extreme values observed (ensures precision)
- `seed`: Random seed

# Returns
- `PermutationResult`: Permutation test results
"""
function adaptive_permutation_test(test_function::Function, y::Vector{Float64};
                                    min_perm::Int=100, max_perm::Int=100000,
                                    early_stop_count::Int=10,
                                    seed::Int=42)::PermutationResult
    Random.seed!(seed)

    observed = test_function(y)
    null_stats = Float64[]
    n_extreme = 0

    for i in 1:max_perm
        y_perm = shuffle(y)
        stat = test_function(y_perm)
        push!(null_stats, stat)

        if stat >= observed
            n_extreme += 1
        end

        # Early stopping conditions
        if i >= min_perm && n_extreme >= early_stop_count
            # Have enough extreme values for accurate p-value
            break
        end
    end

    n_perm = length(null_stats)
    pvalue = (n_extreme + 1) / (n_perm + 1)

    PermutationResult(observed, null_stats, pvalue, n_perm, n_extreme)
end

"""
    residual_permutation_test(G::Matrix{Float64}, null_model::NullModel,
                               test_function::Function, n_perm::Int=1000;
                               seed::Int=42) -> PermutationResult

Permutation test using residual permutation (preserves covariate structure).

Instead of permuting the phenotype, permute the residuals from the null model.
This maintains the covariate-phenotype relationship.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `test_function`: Function(G, residuals) -> statistic
- `n_perm`: Number of permutations
- `seed`: Random seed

# Returns
- `PermutationResult`: Permutation test results
"""
function residual_permutation_test(G::Matrix{Float64}, null_model::NullModel,
                                    test_function::Function, n_perm::Int=1000;
                                    seed::Int=42)::PermutationResult
    Random.seed!(seed)

    residuals = null_model.residuals

    # Observed statistic
    observed = test_function(G, residuals)

    # Null distribution
    null_stats = zeros(n_perm)
    n_extreme = 0

    for i in 1:n_perm
        # Permute residuals
        r_perm = shuffle(residuals)

        # Compute statistic
        null_stats[i] = test_function(G, r_perm)

        if null_stats[i] >= observed
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    PermutationResult(observed, null_stats, pvalue, n_perm, n_extreme)
end

"""
    bootstrap_variance(statistic_function::Function, data, n_boot::Int=1000;
                        seed::Int=42) -> Tuple{Float64, Float64, Vector{Float64}}

Estimate variance of a statistic using bootstrap.

# Arguments
- `statistic_function`: Function computing statistic from data
- `data`: Input data
- `n_boot`: Number of bootstrap samples
- `seed`: Random seed

# Returns
- `(variance, se, bootstrap_samples)`: Variance estimate, standard error, and bootstrap distribution
"""
function bootstrap_variance(statistic_function::Function, data, n_boot::Int=1000;
                             seed::Int=42)::Tuple{Float64, Float64, Vector{Float64}}
    Random.seed!(seed)

    n = length(data)
    boot_stats = zeros(n_boot)

    for i in 1:n_boot
        # Bootstrap sample (sample with replacement)
        indices = rand(1:n, n)
        boot_data = data[indices]

        boot_stats[i] = statistic_function(boot_data)
    end

    variance = var(boot_stats)
    se = std(boot_stats)

    return (variance, se, boot_stats)
end

"""
    bootstrap_ci(statistic_function::Function, data, n_boot::Int=1000;
                  alpha::Float64=0.05, method::Symbol=:percentile,
                  seed::Int=42) -> Tuple{Float64, Float64}

Compute bootstrap confidence interval.

# Arguments
- `statistic_function`: Function computing statistic
- `data`: Input data
- `n_boot`: Number of bootstrap samples
- `alpha`: Significance level (1-alpha CI)
- `method`: CI method (:percentile, :bca, :basic)
- `seed`: Random seed

# Returns
- `(lower, upper)`: Confidence interval bounds
"""
function bootstrap_ci(statistic_function::Function, data, n_boot::Int=1000;
                       alpha::Float64=0.05, method::Symbol=:percentile,
                       seed::Int=42)::Tuple{Float64, Float64}
    Random.seed!(seed)

    n = length(data)
    theta_hat = statistic_function(data)
    boot_stats = zeros(n_boot)

    for i in 1:n_boot
        indices = rand(1:n, n)
        boot_data = data[indices]
        boot_stats[i] = statistic_function(boot_data)
    end

    if method == :percentile
        lower = quantile(boot_stats, alpha / 2)
        upper = quantile(boot_stats, 1 - alpha / 2)
    elseif method == :basic
        lower = 2 * theta_hat - quantile(boot_stats, 1 - alpha / 2)
        upper = 2 * theta_hat - quantile(boot_stats, alpha / 2)
    elseif method == :bca
        # BCa (bias-corrected and accelerated)
        z0 = quantile(Normal(), mean(boot_stats .< theta_hat))

        # Jackknife for acceleration
        jack_stats = zeros(n)
        for i in 1:n
            jack_data = data[setdiff(1:n, i)]
            jack_stats[i] = statistic_function(jack_data)
        end
        jack_mean = mean(jack_stats)
        a = sum((jack_mean .- jack_stats).^3) / (6 * sum((jack_mean .- jack_stats).^2)^1.5)

        # Adjusted quantiles
        z_alpha_low = quantile(Normal(), alpha / 2)
        z_alpha_high = quantile(Normal(), 1 - alpha / 2)

        alpha1 = cdf(Normal(), z0 + (z0 + z_alpha_low) / (1 - a * (z0 + z_alpha_low)))
        alpha2 = cdf(Normal(), z0 + (z0 + z_alpha_high) / (1 - a * (z0 + z_alpha_high)))

        lower = quantile(boot_stats, alpha1)
        upper = quantile(boot_stats, alpha2)
    else
        throw(ArgumentError("Unknown method: $method"))
    end

    return (lower, upper)
end

# ==============================================================================
# SKAT-Specific Permutation
# ==============================================================================

"""
    skat_permutation_pvalue(Q::Float64, G::Matrix{Float64}, null_model::NullModel;
                            weights::Vector{Float64}=Float64[],
                            n_perm::Int=10000,
                            seed::Int=42) -> Float64

Compute SKAT p-value using permutation when analytical method fails.

# Arguments
- `Q`: Observed SKAT Q statistic
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `n_perm`: Number of permutations
- `seed`: Random seed

# Returns
- Empirical p-value
"""
function skat_permutation_pvalue(Q::Float64, G::Matrix{Float64}, null_model::NullModel;
                                  weights::Vector{Float64}=Float64[],
                                  n_perm::Int=10000,
                                  seed::Int=42)::Float64
    Random.seed!(seed)

    # Subset and impute genotypes
    G_complete = G[null_model.sample_indices, :]
    n, p = size(G_complete)

    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Apply weights
    W = isempty(weights) ? ones(p) : weights
    GW = G_imputed .* sqrt.(W)'

    residuals = null_model.residuals

    # Count extreme values
    n_extreme = 0

    for _ in 1:n_perm
        r_perm = shuffle(residuals)
        Q_perm = sum((GW' * r_perm).^2)

        if Q_perm >= Q
            n_extreme += 1
        end
    end

    return (n_extreme + 1) / (n_perm + 1)
end

"""
    burden_permutation_pvalue(statistic::Float64, G::Matrix{Float64},
                               null_model::NullModel;
                               weights::Vector{Float64}=Float64[],
                               n_perm::Int=10000,
                               seed::Int=42) -> Float64

Compute burden test p-value using permutation.
"""
function burden_permutation_pvalue(statistic::Float64, G::Matrix{Float64},
                                    null_model::NullModel;
                                    weights::Vector{Float64}=Float64[],
                                    n_perm::Int=10000,
                                    seed::Int=42)::Float64
    Random.seed!(seed)

    # Compute burden scores
    G_complete = G[null_model.sample_indices, :]
    n, p = size(G_complete)

    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    W = isempty(weights) ? ones(p) : weights
    burden = G_imputed * W

    # Adjust for covariates
    X = null_model.X
    P = I - X * pinv(X' * X) * X'
    burden_adj = P * burden

    residuals = null_model.residuals

    n_extreme = 0

    for _ in 1:n_perm
        r_perm = shuffle(residuals)
        score_perm = burden_adj' * r_perm

        if null_model.model_type == :linear
            var_perm = null_model.variance * (burden_adj' * burden_adj)
        else
            var_perm = burden_adj' * Diagonal(null_model.weights) * burden_adj
        end

        stat_perm = score_perm^2 / max(var_perm, 1e-10)

        if stat_perm >= statistic
            n_extreme += 1
        end
    end

    return (n_extreme + 1) / (n_perm + 1)
end

# ==============================================================================
# Monte Carlo Simulation
# ==============================================================================

"""
    monte_carlo_pvalue(Q::Float64, eigenvalues::Vector{Float64},
                        n_sim::Int=100000; seed::Int=42) -> Float64

Compute p-value using Monte Carlo simulation of weighted chi-squared distribution.

# Arguments
- `Q`: Observed statistic
- `eigenvalues`: Eigenvalues of kernel matrix
- `n_sim`: Number of simulations
- `seed`: Random seed

# Returns
- Monte Carlo p-value estimate
"""
function monte_carlo_pvalue(Q::Float64, eigenvalues::Vector{Float64},
                             n_sim::Int=100000; seed::Int=42)::Float64
    Random.seed!(seed)

    λ = filter(x -> x > 1e-10, eigenvalues)
    isempty(λ) && return 1.0
    Q ≤ 0 && return 1.0

    # Generate chi-squared(1) samples
    k = length(λ)
    n_extreme = 0

    for _ in 1:n_sim
        # Q_sim = Σ λᵢ χ²ᵢ
        Q_sim = sum(λ .* rand(Chisq(1), k))

        if Q_sim >= Q
            n_extreme += 1
        end
    end

    return n_extreme / n_sim
end
