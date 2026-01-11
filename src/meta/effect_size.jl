# ==============================================================================
# Effect Size Estimation for Meta-Analysis
# ==============================================================================
#
# Methods for estimating and combining effect sizes across studies in
# rare variant meta-analysis.
#
# Based on: Zeggini & Morris, Chapter 10 - Meta-Analysis
# ==============================================================================

"""
    EffectSizeMethod

Abstract type for effect size combination methods.
"""
abstract type EffectSizeMethod end

"""
    FixedEffectMethod

Fixed-effect meta-analysis method (inverse-variance weighting).
"""
struct FixedEffectMethod <: EffectSizeMethod end

"""
    RandomEffectMethod

Random-effects meta-analysis method (DerSimonian-Laird).
"""
struct RandomEffectMethod <: EffectSizeMethod end

"""
    VarianceWeightedMethod

Variance-weighted combination method.
"""
struct VarianceWeightedMethod <: EffectSizeMethod end

"""
    fixed_effect_meta(betas::Vector{Float64}, ses::Vector{Float64}) -> Tuple{Float64, Float64, Float64}

Fixed-effect meta-analysis using inverse-variance weighting.

# Arguments
- `betas`: Effect size estimates from each study
- `ses`: Standard errors from each study

# Returns
- Tuple of (combined beta, combined SE, p-value)

# Method
β_meta = Σ(βᵢ/σᵢ²) / Σ(1/σᵢ²)
SE_meta = √(1 / Σ(1/σᵢ²))
"""
function fixed_effect_meta(betas::Vector{Float64}, ses::Vector{Float64})::Tuple{Float64, Float64, Float64}
    n = length(betas)

    if n == 0 || n != length(ses)
        return (NaN, NaN, NaN)
    end

    # Filter valid entries
    valid_idx = [i for i in 1:n if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if isempty(valid_idx)
        return (NaN, NaN, NaN)
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]

    # Inverse-variance weights
    weights = 1.0 ./ (valid_ses.^2)

    # Combined estimate
    beta_meta = sum(weights .* valid_betas) / sum(weights)
    se_meta = sqrt(1.0 / sum(weights))

    # Z-test
    z = beta_meta / se_meta
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z)))

    return (beta_meta, se_meta, pvalue)
end

"""
    random_effect_meta(betas::Vector{Float64}, ses::Vector{Float64}) -> Tuple{Float64, Float64, Float64, Float64}

Random-effects meta-analysis using DerSimonian-Laird method.

# Arguments
- `betas`: Effect size estimates from each study
- `ses`: Standard errors from each study

# Returns
- Tuple of (combined beta, combined SE, p-value, tau-squared)

# Method
Incorporates between-study heterogeneity (τ²) into the analysis.
"""
function random_effect_meta(betas::Vector{Float64}, ses::Vector{Float64})::Tuple{Float64, Float64, Float64, Float64}
    n = length(betas)

    if n == 0 || n != length(ses)
        return (NaN, NaN, NaN, NaN)
    end

    # Filter valid entries
    valid_idx = [i for i in 1:n if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if isempty(valid_idx)
        return (NaN, NaN, NaN, NaN)
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)

    if k == 1
        # Single study - return fixed effect
        return (valid_betas[1], valid_ses[1], 2.0 * (1.0 - cdf(Normal(), abs(valid_betas[1] / valid_ses[1]))), 0.0)
    end

    # Fixed-effect weights
    w = 1.0 ./ (valid_ses.^2)

    # Fixed-effect estimate
    beta_fe = sum(w .* valid_betas) / sum(w)

    # Cochran's Q statistic
    Q = sum(w .* (valid_betas .- beta_fe).^2)

    # Degrees of freedom
    df = k - 1

    # Estimate tau-squared (between-study variance)
    C = sum(w) - sum(w.^2) / sum(w)

    tau_sq = max(0.0, (Q - df) / C)

    # Random-effect weights
    w_re = 1.0 ./ (valid_ses.^2 .+ tau_sq)

    # Combined estimate
    beta_meta = sum(w_re .* valid_betas) / sum(w_re)
    se_meta = sqrt(1.0 / sum(w_re))

    # Z-test
    z = beta_meta / se_meta
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z)))

    return (beta_meta, se_meta, pvalue, tau_sq)
end

"""
    compute_heterogeneity(betas::Vector{Float64}, ses::Vector{Float64}) -> Tuple{Float64, Float64, Float64}

Compute heterogeneity statistics for meta-analysis.

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- Tuple of (I², Q statistic, Q p-value)
"""
function compute_heterogeneity(betas::Vector{Float64}, ses::Vector{Float64})::Tuple{Float64, Float64, Float64}
    n = length(betas)

    if n <= 1 || n != length(ses)
        return (NaN, NaN, NaN)
    end

    # Filter valid entries
    valid_idx = [i for i in 1:n if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 1
        return (NaN, NaN, NaN)
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)

    # Weights
    w = 1.0 ./ (valid_ses.^2)

    # Fixed-effect estimate
    beta_fe = sum(w .* valid_betas) / sum(w)

    # Cochran's Q
    Q = sum(w .* (valid_betas .- beta_fe).^2)

    # Degrees of freedom
    df = k - 1

    # I² (percentage of variance due to heterogeneity)
    i_squared = max(0.0, (Q - df) / Q * 100.0)

    # Q p-value
    q_pvalue = ccdf(Chisq(df), Q)

    return (i_squared, Q, q_pvalue)
end

"""
    sample_size_weighted_meta(betas::Vector{Float64}, ns::Vector{Int}) -> Tuple{Float64, Float64}

Sample-size weighted meta-analysis (z-score based).

# Arguments
- `betas`: Effect size estimates (or z-scores)
- `ns`: Sample sizes

# Returns
- Tuple of (combined z-score, p-value)

# Notes
Used when standard errors are not available but sample sizes are known.
"""
function sample_size_weighted_meta(betas::Vector{Float64}, ns::Vector{Int})::Tuple{Float64, Float64}
    n = length(betas)

    if n == 0 || n != length(ns)
        return (NaN, NaN)
    end

    # Filter valid
    valid_idx = [i for i in 1:n if !isnan(betas[i]) && ns[i] > 0]

    if isempty(valid_idx)
        return (NaN, NaN)
    end

    valid_betas = betas[valid_idx]
    valid_ns = ns[valid_idx]

    # Weights proportional to sqrt(sample size)
    w = sqrt.(Float64.(valid_ns))
    w = w ./ sum(w)

    # Weighted z-score
    z_meta = sum(w .* valid_betas) / sqrt(sum(w.^2))

    # P-value
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z_meta)))

    return (z_meta, pvalue)
end

"""
    stouffer_meta(zscores::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> Tuple{Float64, Float64}

Stouffer's method for combining z-scores.

# Arguments
- `zscores`: Z-scores from each study
- `weights`: Optional weights (default: equal weights)

# Returns
- Tuple of (combined z-score, p-value)
"""
function stouffer_meta(zscores::Vector{Float64}; weights::Vector{Float64}=Float64[])::Tuple{Float64, Float64}
    n = length(zscores)

    if n == 0
        return (NaN, NaN)
    end

    valid_idx = [i for i in 1:n if !isnan(zscores[i])]

    if isempty(valid_idx)
        return (NaN, NaN)
    end

    valid_z = zscores[valid_idx]
    k = length(valid_z)

    # Weights
    w = if isempty(weights)
        ones(k)
    else
        weights[valid_idx]
    end

    # Normalize
    w = w ./ sqrt(sum(w.^2))

    # Combined z
    z_meta = sum(w .* valid_z)

    # P-value
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z_meta)))

    return (z_meta, pvalue)
end

"""
    combine_effect_sizes(study_results::Vector{<:Union{BurdenResult, MetaAnalysisResult}};
                          method::Symbol=:random) -> MetaAnalysisResult

Combine effect sizes from multiple study results.

# Arguments
- `study_results`: Results from individual studies
- `method`: Combination method (:fixed, :random, :sample_size)

# Returns
- `MetaAnalysisResult`: Combined result
"""
function combine_effect_sizes(study_results::Vector{<:Union{BurdenResult, MetaAnalysisResult}};
                               method::Symbol=:random)::MetaAnalysisResult
    betas = Float64[]
    ses = Float64[]
    ns = Int[]

    for result in study_results
        if result isa BurdenResult
            if !isnan(result.beta) && !isnan(result.se) && result.se > 0
                push!(betas, result.beta)
                push!(ses, result.se)
                push!(ns, result.n_samples)
            end
        elseif result isa MetaAnalysisResult
            if !isnan(result.beta_meta) && !isnan(result.se_meta) && result.se_meta > 0
                push!(betas, result.beta_meta)
                push!(ses, result.se_meta)
                push!(ns, result.n_samples_total)
            end
        end
    end

    if isempty(betas)
        return MetaAnalysisResult(
            test_name = "EffectSize_Meta",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    # Compute heterogeneity
    i_squared, q_stat, q_pvalue = compute_heterogeneity(betas, ses)

    # Combine
    beta_meta, se_meta, pvalue, tau_sq = if method == :fixed
        b, s, p = fixed_effect_meta(betas, ses)
        (b, s, p, 0.0)
    elseif method == :random
        random_effect_meta(betas, ses)
    else
        z, p = sample_size_weighted_meta(betas, ns)
        (NaN, NaN, p, 0.0)
    end

    # Z-statistic
    z_stat = if !isnan(beta_meta) && !isnan(se_meta) && se_meta > 0
        beta_meta / se_meta
    else
        NaN
    end

    MetaAnalysisResult(
        test_name = "EffectSize_Meta",
        region_id = "combined",
        statistic = isnan(z_stat) ? NaN : z_stat^2,
        pvalue = pvalue,
        beta_meta = beta_meta,
        se_meta = se_meta,
        n_studies = length(betas),
        n_variants = 0,
        n_samples_total = sum(ns),
        i_squared = i_squared,
        q_statistic = q_stat,
        q_pvalue = q_pvalue,
        study_betas = betas,
        study_ses = ses,
        parameters = Dict{String,Any}(
            "method" => string(method),
            "tau_squared" => tau_sq
        )
    )
end

"""
    convert_or_to_beta(or::Float64, se_or::Float64) -> Tuple{Float64, Float64}

Convert odds ratio to log-odds (beta) scale.

# Arguments
- `or`: Odds ratio
- `se_or`: Standard error of OR (on OR scale)

# Returns
- Tuple of (beta, SE on log-odds scale)
"""
function convert_or_to_beta(or::Float64, se_or::Float64)::Tuple{Float64, Float64}
    if or <= 0 || se_or <= 0
        return (NaN, NaN)
    end

    beta = log(or)

    # SE on log scale (delta method)
    se_beta = se_or / or

    return (beta, se_beta)
end

"""
    convert_beta_to_or(beta::Float64, se::Float64) -> Tuple{Float64, Float64, Float64, Float64}

Convert beta (log-odds) to odds ratio with confidence interval.

# Arguments
- `beta`: Log odds
- `se`: Standard error of log odds

# Returns
- Tuple of (OR, OR_lower, OR_upper, SE_OR)
"""
function convert_beta_to_or(beta::Float64, se::Float64)::Tuple{Float64, Float64, Float64, Float64}
    or = exp(beta)
    or_lower = exp(beta - 1.96 * se)
    or_upper = exp(beta + 1.96 * se)
    se_or = or * se  # Delta method approximation

    return (or, or_lower, or_upper, se_or)
end

"""
    standardize_effect(beta::Float64, se::Float64, maf::Float64, n::Int) -> Tuple{Float64, Float64}

Standardize effect size to per-allele scale.

# Arguments
- `beta`: Raw effect size
- `se`: Standard error
- `maf`: Minor allele frequency
- `n`: Sample size

# Returns
- Tuple of (standardized beta, standardized SE)
"""
function standardize_effect(beta::Float64, se::Float64, maf::Float64, n::Int)::Tuple{Float64, Float64}
    if maf <= 0 || maf >= 0.5 || n <= 0
        return (beta, se)
    end

    # Variance of genotype under HWE
    var_g = 2 * maf * (1 - maf)

    # Scale factor
    scale = sqrt(var_g)

    return (beta * scale, se * scale)
end

"""
    forest_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                      study_names::Vector{String};
                      method::Symbol=:random) -> Dict{String, Any}

Prepare data for forest plot visualization.

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `study_names`: Study identifiers
- `method`: Meta-analysis method

# Returns
- Dictionary with plot data
"""
function forest_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                           study_names::Vector{String};
                           method::Symbol=:random)::Dict{String, Any}
    n = length(betas)

    # Study-level data
    study_data = []

    for i in 1:n
        if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0
            ci_lower = betas[i] - 1.96 * ses[i]
            ci_upper = betas[i] + 1.96 * ses[i]
            weight = 1.0 / ses[i]^2

            push!(study_data, Dict(
                "name" => study_names[i],
                "beta" => betas[i],
                "se" => ses[i],
                "ci_lower" => ci_lower,
                "ci_upper" => ci_upper,
                "weight" => weight
            ))
        end
    end

    # Combined estimate
    beta_meta, se_meta, pvalue, tau_sq = if method == :random
        random_effect_meta(betas, ses)
    else
        b, s, p = fixed_effect_meta(betas, ses)
        (b, s, p, 0.0)
    end

    combined = Dict(
        "beta" => beta_meta,
        "se" => se_meta,
        "ci_lower" => beta_meta - 1.96 * se_meta,
        "ci_upper" => beta_meta + 1.96 * se_meta,
        "pvalue" => pvalue
    )

    # Heterogeneity
    i_squared, q_stat, q_pvalue = compute_heterogeneity(betas, ses)

    Dict{String, Any}(
        "studies" => study_data,
        "combined" => combined,
        "heterogeneity" => Dict(
            "i_squared" => i_squared,
            "q_statistic" => q_stat,
            "q_pvalue" => q_pvalue,
            "tau_squared" => tau_sq
        ),
        "method" => string(method)
    )
end

