# ==============================================================================
# Power Analysis for Rare Variant Association Studies
# ==============================================================================
#
# Methods for calculating power under various genetic architectures
# and study designs.
#
# Based on: Zeggini & Morris, Chapter 12 - Study Design and Power
# ==============================================================================

"""
    PowerResult

Result of power calculation.

# Fields
- `power::Float64`: Calculated power
- `n_samples::Int`: Sample size used
- `alpha::Float64`: Significance level
- `effect_size::Float64`: Effect size used
- `test_type::String`: Type of test
- `parameters::Dict{String,Any}`: Additional parameters
"""
struct PowerResult
    power::Float64
    n_samples::Int
    alpha::Float64
    effect_size::Float64
    test_type::String
    parameters::Dict{String, Any}
end

"""
    power_burden(; n_samples::Int, alpha::Float64=5e-8,
                  cumulative_maf::Float64=0.01,
                  effect_size::Float64=0.5) -> PowerResult

Calculate power for burden test.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `cumulative_maf`: Combined MAF of causal variants
- `effect_size`: Effect size (beta)

# Returns
- `PowerResult`: Power calculation result

# Method
Power = Φ(√(NCP) - z_α)
where NCP = n × β² × Var(burden)
"""
function power_burden(; n_samples::Int,
                        alpha::Float64=5e-8,
                        cumulative_maf::Float64=0.01,
                        effect_size::Float64=0.5)::PowerResult
    # Critical value
    z_alpha = quantile(Normal(), 1 - alpha / 2)

    # Variance of burden score
    var_burden = 2 * cumulative_maf * (1 - cumulative_maf)

    # Non-centrality parameter
    ncp = n_samples * effect_size^2 * var_burden

    # Power
    power = cdf(Normal(), sqrt(ncp) - z_alpha) +
            cdf(Normal(), -sqrt(ncp) - z_alpha)

    PowerResult(
        power, n_samples, alpha, effect_size, "Burden",
        Dict{String,Any}(
            "cumulative_maf" => cumulative_maf,
            "ncp" => ncp
        )
    )
end

"""
    power_burden_binary(; n_cases::Int, n_controls::Int,
                         alpha::Float64=5e-8,
                         cumulative_maf::Float64=0.01,
                         odds_ratio::Float64=2.0) -> PowerResult

Calculate power for binary trait burden test.

# Arguments
- `n_cases`: Number of cases
- `n_controls`: Number of controls
- `alpha`: Significance level
- `cumulative_maf`: Combined MAF in population
- `odds_ratio`: Odds ratio for burden carriers

# Returns
- `PowerResult`: Power calculation result
"""
function power_burden_binary(; n_cases::Int,
                               n_controls::Int,
                               alpha::Float64=5e-8,
                               cumulative_maf::Float64=0.01,
                               odds_ratio::Float64=2.0)::PowerResult
    z_alpha = quantile(Normal(), 1 - alpha / 2)

    # Total sample
    n_total = n_cases + n_controls
    r = n_cases / n_total  # Proportion cases

    # MAF in cases and controls
    p0 = cumulative_maf  # Controls
    p1 = p0 * odds_ratio / (1 + p0 * (odds_ratio - 1))  # Cases

    # Log-OR
    log_or = log(odds_ratio)

    # Average MAF
    p_bar = r * p1 + (1 - r) * p0

    # Variance under null
    var_h0 = p_bar * (1 - p_bar) * (1 / r + 1 / (1 - r))

    # Variance under alternative
    var_h1 = p1 * (1 - p1) / r + p0 * (1 - p0) / (1 - r)

    # Non-centrality parameter
    ncp = (log_or^2) * n_total / var_h1

    # Power
    power = cdf(Normal(), sqrt(ncp) - z_alpha * sqrt(var_h0 / var_h1))

    PowerResult(
        power, n_total, alpha, log_or, "Burden_Binary",
        Dict{String,Any}(
            "n_cases" => n_cases,
            "n_controls" => n_controls,
            "maf_cases" => p1,
            "maf_controls" => p0,
            "ncp" => ncp
        )
    )
end

"""
    power_skat(; n_samples::Int, alpha::Float64=5e-8,
                n_variants::Int=50, maf_mean::Float64=0.005,
                effect_variance::Float64=0.1,
                prop_causal::Float64=0.2) -> PowerResult

Calculate power for SKAT.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `n_variants`: Number of variants in region
- `maf_mean`: Mean MAF
- `effect_variance`: Variance of effect sizes
- `prop_causal`: Proportion of causal variants

# Returns
- `PowerResult`: Power calculation result

# Method
Uses chi-squared distribution approximation for SKAT Q statistic.
"""
function power_skat(; n_samples::Int,
                     alpha::Float64=5e-8,
                     n_variants::Int=50,
                     maf_mean::Float64=0.005,
                     effect_variance::Float64=0.1,
                     prop_causal::Float64=0.2)::PowerResult
    # Number of causal variants
    m = ceil(Int, n_variants * prop_causal)

    if m == 0
        return PowerResult(0.0, n_samples, alpha, 0.0, "SKAT",
                          Dict{String,Any}("error" => "No causal variants"))
    end

    # Variance of genotype
    var_g = 2 * maf_mean * (1 - maf_mean)

    # Non-centrality parameter (approximation)
    # λ = n × Σ β²ⱼ × Var(Gⱼ) ≈ n × m × σ²_β × Var(G)
    ncp = n_samples * m * effect_variance * var_g

    # Critical value (chi-squared)
    chisq_crit = quantile(Chisq(1), 1 - alpha)

    # Power from non-central chi-squared
    # Using normal approximation for simplicity
    power = 1 - cdf(NoncentralChisq(1, ncp), chisq_crit)

    PowerResult(
        power, n_samples, alpha, sqrt(effect_variance), "SKAT",
        Dict{String,Any}(
            "n_variants" => n_variants,
            "n_causal" => m,
            "maf_mean" => maf_mean,
            "ncp" => ncp
        )
    )
end

"""
    power_skat_o(; n_samples::Int, alpha::Float64=5e-8,
                  n_variants::Int=50, maf_mean::Float64=0.005,
                  effect_variance::Float64=0.1,
                  prop_causal::Float64=0.2,
                  direction_consistency::Float64=0.5) -> PowerResult

Calculate power for SKAT-O.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `n_variants`: Number of variants
- `maf_mean`: Mean MAF
- `effect_variance`: Variance of effects
- `prop_causal`: Proportion causal
- `direction_consistency`: Proportion of effects in same direction

# Returns
- `PowerResult`: Power calculation result

# Notes
SKAT-O power is approximately the maximum of burden and SKAT power,
minus a small penalty for the rho optimization.
"""
function power_skat_o(; n_samples::Int,
                        alpha::Float64=5e-8,
                        n_variants::Int=50,
                        maf_mean::Float64=0.005,
                        effect_variance::Float64=0.1,
                        prop_causal::Float64=0.2,
                        direction_consistency::Float64=0.5)::PowerResult
    # Cumulative MAF
    cumulative_maf = maf_mean * n_variants * prop_causal

    # Effective effect size depends on direction consistency
    # If all same direction: burden effect = sqrt(m × σ²_β)
    # If mixed: effects cancel, use SKAT
    effective_effect = sqrt(effect_variance) * direction_consistency * sqrt(n_variants * prop_causal)

    # Power for burden
    power_b = power_burden(
        n_samples=n_samples, alpha=alpha,
        cumulative_maf=cumulative_maf,
        effect_size=effective_effect
    )

    # Power for SKAT
    power_s = power_skat(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal
    )

    # SKAT-O power (approximate)
    # Take maximum with slight penalty for optimization
    power_skato = max(power_b.power, power_s.power) * 0.95 +
                   min(power_b.power, power_s.power) * 0.05

    PowerResult(
        power_skato, n_samples, alpha, sqrt(effect_variance), "SKAT-O",
        Dict{String,Any}(
            "n_variants" => n_variants,
            "maf_mean" => maf_mean,
            "prop_causal" => prop_causal,
            "direction_consistency" => direction_consistency,
            "power_burden" => power_b.power,
            "power_skat" => power_s.power
        )
    )
end

"""
    power_acat_o(; n_samples::Int, alpha::Float64=5e-8,
                  n_variants::Int=50, maf_mean::Float64=0.005,
                  effect_variance::Float64=0.1,
                  prop_causal::Float64=0.2) -> PowerResult

Calculate power for ACAT-O (combining burden, SKAT, and single-variant tests).

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `n_variants`: Number of variants
- `maf_mean`: Mean MAF
- `effect_variance`: Effect variance
- `prop_causal`: Proportion causal

# Returns
- `PowerResult`: Power calculation result
"""
function power_acat_o(; n_samples::Int,
                        alpha::Float64=5e-8,
                        n_variants::Int=50,
                        maf_mean::Float64=0.005,
                        effect_variance::Float64=0.1,
                        prop_causal::Float64=0.2)::PowerResult
    # Power for component tests
    power_b = power_burden(
        n_samples=n_samples, alpha=alpha,
        cumulative_maf=maf_mean * n_variants * prop_causal,
        effect_size=sqrt(effect_variance * n_variants * prop_causal)
    )

    power_s = power_skat(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal
    )

    # Single-variant power (for strongest signal)
    # Assume one variant with larger effect
    power_sv = power_single_variant(
        n_samples=n_samples, alpha=alpha/n_variants,  # Bonferroni-like
        maf=maf_mean,
        effect_size=sqrt(effect_variance) * 2  # Assume larger effect
    )

    # ACAT combination preserves power of best test
    power_acat = 1 - (1 - power_b.power) * (1 - power_s.power) * (1 - power_sv.power)

    PowerResult(
        power_acat, n_samples, alpha, sqrt(effect_variance), "ACAT-O",
        Dict{String,Any}(
            "n_variants" => n_variants,
            "maf_mean" => maf_mean,
            "prop_causal" => prop_causal,
            "power_burden" => power_b.power,
            "power_skat" => power_s.power,
            "power_single_variant" => power_sv.power
        )
    )
end

"""
    power_single_variant(; n_samples::Int, alpha::Float64=5e-8,
                          maf::Float64=0.01,
                          effect_size::Float64=0.5) -> PowerResult

Calculate power for single-variant test.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `maf`: Minor allele frequency
- `effect_size`: Effect size (beta)

# Returns
- `PowerResult`: Power calculation result
"""
function power_single_variant(; n_samples::Int,
                                alpha::Float64=5e-8,
                                maf::Float64=0.01,
                                effect_size::Float64=0.5)::PowerResult
    z_alpha = quantile(Normal(), 1 - alpha / 2)

    # Variance of genotype
    var_g = 2 * maf * (1 - maf)

    # NCP
    ncp = n_samples * effect_size^2 * var_g

    # Power
    power = cdf(Normal(), sqrt(ncp) - z_alpha) +
            cdf(Normal(), -sqrt(ncp) - z_alpha)

    PowerResult(
        power, n_samples, alpha, effect_size, "SingleVariant",
        Dict{String,Any}(
            "maf" => maf,
            "ncp" => ncp
        )
    )
end

"""
    power_meta_analysis(; study_sizes::Vector{Int},
                          alpha::Float64=5e-8,
                          effect_size::Float64=0.3,
                          effect_variance::Float64=0.1,
                          heterogeneity::Float64=0.0) -> PowerResult

Calculate power for meta-analysis.

# Arguments
- `study_sizes`: Sample sizes for each study
- `alpha`: Significance level
- `effect_size`: True effect size
- `effect_variance`: Within-study variance
- `heterogeneity`: Between-study variance (τ²)

# Returns
- `PowerResult`: Power calculation result
"""
function power_meta_analysis(; study_sizes::Vector{Int},
                               alpha::Float64=5e-8,
                               effect_size::Float64=0.3,
                               effect_variance::Float64=0.1,
                               heterogeneity::Float64=0.0)::PowerResult
    k = length(study_sizes)
    n_total = sum(study_sizes)

    if k == 0
        return PowerResult(0.0, 0, alpha, effect_size, "MetaAnalysis",
                          Dict{String,Any}("error" => "No studies"))
    end

    # Study-level variances (assuming equal effect variance)
    study_variances = effect_variance ./ study_sizes

    # Inverse-variance weights
    if heterogeneity > 0
        # Random effects
        total_variances = study_variances .+ heterogeneity
        weights = 1.0 ./ total_variances
    else
        # Fixed effects
        weights = 1.0 ./ study_variances
    end

    # Combined variance
    combined_variance = 1.0 / sum(weights)
    combined_se = sqrt(combined_variance)

    # NCP
    ncp = effect_size^2 / combined_variance

    # Power
    z_alpha = quantile(Normal(), 1 - alpha / 2)
    power = cdf(Normal(), sqrt(ncp) - z_alpha)

    PowerResult(
        power, n_total, alpha, effect_size, "MetaAnalysis",
        Dict{String,Any}(
            "n_studies" => k,
            "study_sizes" => study_sizes,
            "heterogeneity" => heterogeneity,
            "combined_se" => combined_se,
            "ncp" => ncp
        )
    )
end

"""
    power_curve(; n_range::UnitRange{Int}=1000:1000:50000,
                 test_type::Symbol=:burden,
                 params::Dict{String,Any}=Dict{String,Any}()) -> Vector{PowerResult}

Generate power curve for range of sample sizes.

# Arguments
- `n_range`: Range of sample sizes
- `test_type`: Type of test (:burden, :skat, :skat_o, :acat_o)
- `params`: Test-specific parameters

# Returns
- Vector of PowerResult objects
"""
function power_curve(; n_range::UnitRange{Int}=1000:1000:50000,
                      test_type::Symbol=:burden,
                      params::Dict{String,Any}=Dict{String,Any}())::Vector{PowerResult}
    results = PowerResult[]

    alpha = get(params, "alpha", 5e-8)
    effect_size = get(params, "effect_size", 0.5)
    maf = get(params, "maf", 0.01)
    n_variants = get(params, "n_variants", 50)
    prop_causal = get(params, "prop_causal", 0.2)
    maf_mean = get(params, "maf_mean", 0.005)

    for n in n_range
        result = if test_type == :burden
            power_burden(
                n_samples=n, alpha=alpha,
                cumulative_maf=maf * n_variants * prop_causal,
                effect_size=effect_size
            )
        elseif test_type == :skat
            power_skat(
                n_samples=n, alpha=alpha,
                n_variants=n_variants, maf_mean=maf_mean,
                effect_variance=effect_size^2,
                prop_causal=prop_causal
            )
        elseif test_type == :skat_o
            power_skat_o(
                n_samples=n, alpha=alpha,
                n_variants=n_variants, maf_mean=maf_mean,
                effect_variance=effect_size^2,
                prop_causal=prop_causal
            )
        elseif test_type == :acat_o
            power_acat_o(
                n_samples=n, alpha=alpha,
                n_variants=n_variants, maf_mean=maf_mean,
                effect_variance=effect_size^2,
                prop_causal=prop_causal
            )
        else
            power_burden(n_samples=n, alpha=alpha, effect_size=effect_size)
        end

        push!(results, result)
    end

    return results
end

"""
    compare_test_power(; n_samples::Int, alpha::Float64=5e-8,
                        n_variants::Int=50, maf_mean::Float64=0.005,
                        effect_variance::Float64=0.1,
                        prop_causal::Float64=0.2) -> Dict{String, PowerResult}

Compare power across different test types.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- Other parameters for power calculations

# Returns
- Dictionary mapping test name to PowerResult
"""
function compare_test_power(; n_samples::Int,
                              alpha::Float64=5e-8,
                              n_variants::Int=50,
                              maf_mean::Float64=0.005,
                              effect_variance::Float64=0.1,
                              prop_causal::Float64=0.2)::Dict{String, PowerResult}
    cumulative_maf = maf_mean * n_variants * prop_causal

    results = Dict{String, PowerResult}()

    # Burden
    results["Burden"] = power_burden(
        n_samples=n_samples, alpha=alpha,
        cumulative_maf=cumulative_maf,
        effect_size=sqrt(effect_variance * n_variants * prop_causal)
    )

    # SKAT
    results["SKAT"] = power_skat(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal
    )

    # SKAT-O (unidirectional)
    results["SKAT-O_uni"] = power_skat_o(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal,
        direction_consistency=1.0
    )

    # SKAT-O (mixed)
    results["SKAT-O_mixed"] = power_skat_o(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal,
        direction_consistency=0.5
    )

    # ACAT-O
    results["ACAT-O"] = power_acat_o(
        n_samples=n_samples, alpha=alpha,
        n_variants=n_variants, maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal
    )

    return results
end

"""
    power_by_architecture(; n_samples::Int, alpha::Float64=5e-8,
                           n_variants::Int=50,
                           architectures::Vector{Symbol}=[:unidirectional, :mixed, :sparse]) -> Dict{Symbol, Dict{String, PowerResult}}

Calculate power for different genetic architectures.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `n_variants`: Number of variants
- `architectures`: Genetic architectures to evaluate

# Returns
- Nested dictionary: architecture → test type → power
"""
function power_by_architecture(; n_samples::Int,
                                 alpha::Float64=5e-8,
                                 n_variants::Int=50,
                                 architectures::Vector{Symbol}=[:unidirectional, :mixed, :sparse])::Dict{Symbol, Dict{String, PowerResult}}
    results = Dict{Symbol, Dict{String, PowerResult}}()

    for arch in architectures
        # Define architecture parameters
        effect_variance, prop_causal, direction = if arch == :unidirectional
            (0.1, 0.3, 1.0)
        elseif arch == :mixed
            (0.1, 0.3, 0.5)
        elseif arch == :sparse
            (0.3, 0.1, 0.5)
        elseif arch == :oligogenic
            (0.5, 0.05, 1.0)
        else
            (0.1, 0.2, 0.5)
        end

        results[arch] = Dict{String, PowerResult}()

        # Test each method
        results[arch]["Burden"] = power_burden(
            n_samples=n_samples, alpha=alpha,
            cumulative_maf=0.005 * n_variants * prop_causal,
            effect_size=sqrt(effect_variance) * direction * sqrt(n_variants * prop_causal)
        )

        results[arch]["SKAT"] = power_skat(
            n_samples=n_samples, alpha=alpha,
            n_variants=n_variants, maf_mean=0.005,
            effect_variance=effect_variance,
            prop_causal=prop_causal
        )

        results[arch]["SKAT-O"] = power_skat_o(
            n_samples=n_samples, alpha=alpha,
            n_variants=n_variants, maf_mean=0.005,
            effect_variance=effect_variance,
            prop_causal=prop_causal,
            direction_consistency=direction
        )
    end

    return results
end

