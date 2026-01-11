# ==============================================================================
# Sample Size Calculations for Rare Variant Studies
# ==============================================================================
#
# Methods for calculating required sample sizes to achieve desired power
# in rare variant association studies.
#
# Based on: Zeggini & Morris, Chapter 12 - Study Design and Power
# ==============================================================================

"""
    SampleSizeParams

Parameters for sample size calculation.

# Fields
- `alpha::Float64`: Significance level
- `power::Float64`: Desired power
- `maf_range::Tuple{Float64,Float64}`: MAF range for rare variants
- `n_variants::Int`: Expected number of variants in region
- `effect_size::Float64`: Expected effect size (OR or beta)
- `prop_causal::Float64`: Proportion of causal variants
- `case_control_ratio::Float64`: Ratio of cases to controls
"""
struct SampleSizeParams
    alpha::Float64
    power::Float64
    maf_range::Tuple{Float64, Float64}
    n_variants::Int
    effect_size::Float64
    prop_causal::Float64
    case_control_ratio::Float64

    SampleSizeParams(; alpha::Float64=5e-8,
                      power::Float64=0.8,
                      maf_range::Tuple{Float64,Float64}=(0.0001, 0.01),
                      n_variants::Int=50,
                      effect_size::Float64=2.0,
                      prop_causal::Float64=0.1,
                      case_control_ratio::Float64=1.0) =
        new(alpha, power, maf_range, n_variants, effect_size, prop_causal, case_control_ratio)
end

"""
    sample_size_burden(; alpha::Float64=5e-8, power::Float64=0.8,
                        cumulative_maf::Float64=0.01,
                        effect_size::Float64=0.5,
                        variance_explained::Float64=0.01) -> Int

Calculate sample size for burden test.

# Arguments
- `alpha`: Significance level
- `power`: Desired power
- `cumulative_maf`: Combined MAF of causal variants
- `effect_size`: Effect size (beta for continuous, log-OR for binary)
- `variance_explained`: Proportion of variance explained

# Returns
- Required sample size

# Method
For continuous traits:
    n = (z_α + z_β)² × σ² / (β² × 2 × MAF_cum × (1 - MAF_cum))

For binary traits, uses case-control formula.
"""
function sample_size_burden(; alpha::Float64=5e-8,
                              power::Float64=0.8,
                              cumulative_maf::Float64=0.01,
                              effect_size::Float64=0.5,
                              variance_explained::Float64=0.01)::Int
    # Critical values
    z_alpha = quantile(Normal(), 1 - alpha / 2)
    z_beta = quantile(Normal(), power)

    # Variance of genotype burden under HWE
    var_burden = 2 * cumulative_maf * (1 - cumulative_maf)

    # Non-centrality parameter
    # NCP = n × β² × Var(G) / σ²
    # For power = Φ(√NCP - z_α), solve for n

    # Required NCP
    ncp_required = (z_alpha + z_beta)^2

    # n = NCP × σ² / (β² × Var(G))
    # Assuming standardized phenotype (σ² = 1)
    n = ncp_required / (effect_size^2 * var_burden)

    return ceil(Int, n)
end

"""
    sample_size_burden_binary(; alpha::Float64=5e-8, power::Float64=0.8,
                               cumulative_maf::Float64=0.01,
                               odds_ratio::Float64=2.0,
                               prevalence::Float64=0.01,
                               case_control_ratio::Float64=1.0) -> Tuple{Int, Int}

Calculate sample size for binary trait burden test.

# Arguments
- `alpha`: Significance level
- `power`: Desired power
- `cumulative_maf`: Combined MAF
- `odds_ratio`: Effect size as odds ratio
- `prevalence`: Disease prevalence
- `case_control_ratio`: Ratio of cases to controls

# Returns
- Tuple of (n_cases, n_controls)
"""
function sample_size_burden_binary(; alpha::Float64=5e-8,
                                     power::Float64=0.8,
                                     cumulative_maf::Float64=0.01,
                                     odds_ratio::Float64=2.0,
                                     prevalence::Float64=0.01,
                                     case_control_ratio::Float64=1.0)::Tuple{Int, Int}
    # Critical values
    z_alpha = quantile(Normal(), 1 - alpha / 2)
    z_beta = quantile(Normal(), power)

    # Log-OR
    log_or = log(odds_ratio)

    # MAF in cases and controls under OR
    p0 = cumulative_maf  # MAF in controls
    p1 = p0 * odds_ratio / (1 + p0 * (odds_ratio - 1))  # MAF in cases (approx)

    # Average MAF under equal allocation
    r = case_control_ratio / (1 + case_control_ratio)  # Proportion cases
    p_bar = r * p1 + (1 - r) * p0

    # Variance under H0
    var_h0 = p_bar * (1 - p_bar) * (1 / r + 1 / (1 - r))

    # Variance under H1
    var_h1 = p1 * (1 - p1) / r + p0 * (1 - p0) / (1 - r)

    # Sample size formula
    numerator = (z_alpha * sqrt(var_h0) + z_beta * sqrt(var_h1))^2
    denominator = log_or^2

    n_total = ceil(Int, numerator / denominator)

    n_cases = ceil(Int, n_total * r)
    n_controls = n_total - n_cases

    return (n_cases, n_controls)
end

"""
    sample_size_skat(; alpha::Float64=5e-8, power::Float64=0.8,
                      n_variants::Int=50,
                      maf_mean::Float64=0.005,
                      effect_variance::Float64=0.1,
                      prop_causal::Float64=0.2) -> Int

Calculate sample size for SKAT.

# Arguments
- `alpha`: Significance level
- `power`: Desired power
- `n_variants`: Number of variants in region
- `maf_mean`: Mean MAF
- `effect_variance`: Variance of effect sizes
- `prop_causal`: Proportion of causal variants

# Returns
- Required sample size

# Notes
Based on non-centrality parameter approximation for SKAT.
"""
function sample_size_skat(; alpha::Float64=5e-8,
                            power::Float64=0.8,
                            n_variants::Int=50,
                            maf_mean::Float64=0.005,
                            effect_variance::Float64=0.1,
                            prop_causal::Float64=0.2)::Int
    # Number of causal variants
    m = ceil(Int, n_variants * prop_causal)

    if m == 0
        return Inf
    end

    # Chi-squared quantile for alpha
    chisq_alpha = quantile(Chisq(1), 1 - alpha)

    # Target non-centrality for power
    # For chi-squared with ncp λ, power ≈ P(χ²(1, λ) > χ²_α)
    # Approximate: λ ≈ n × m × σ²_β × Var(G)

    # Variance of genotype
    var_g = 2 * maf_mean * (1 - maf_mean)

    # Required NCP (approximate from non-central chi-squared)
    # Using normal approximation: √(2λ) ≈ z_α + z_β
    z_alpha = quantile(Normal(), 1 - alpha)
    z_beta = quantile(Normal(), power)

    lambda_required = ((z_alpha + z_beta)^2) / 2

    # n = λ / (m × σ²_β × Var(G))
    n = lambda_required / (m * effect_variance * var_g)

    return ceil(Int, n)
end

"""
    sample_size_skat_o(; alpha::Float64=5e-8, power::Float64=0.8,
                        n_variants::Int=50,
                        maf_mean::Float64=0.005,
                        effect_variance::Float64=0.1,
                        prop_causal::Float64=0.2,
                        direction_consistency::Float64=0.5) -> Int

Calculate sample size for SKAT-O.

# Arguments
- `alpha`: Significance level
- `power`: Desired power
- `n_variants`: Number of variants
- `maf_mean`: Mean MAF
- `effect_variance`: Variance of effects
- `prop_causal`: Proportion causal
- `direction_consistency`: Proportion of effects in same direction (0.5 = mixed, 1.0 = all same)

# Returns
- Required sample size

# Notes
SKAT-O adapts between burden and SKAT, generally requiring sample sizes
between the two.
"""
function sample_size_skat_o(; alpha::Float64=5e-8,
                              power::Float64=0.8,
                              n_variants::Int=50,
                              maf_mean::Float64=0.005,
                              effect_variance::Float64=0.1,
                              prop_causal::Float64=0.2,
                              direction_consistency::Float64=0.5)::Int
    # Get both sample size estimates
    n_burden = sample_size_burden(
        alpha=alpha, power=power,
        cumulative_maf=maf_mean * n_variants * prop_causal,
        effect_size=sqrt(effect_variance)
    )

    n_skat = sample_size_skat(
        alpha=alpha, power=power,
        n_variants=n_variants,
        maf_mean=maf_mean,
        effect_variance=effect_variance,
        prop_causal=prop_causal
    )

    # Interpolate based on direction consistency
    # direction_consistency = 1 → use burden (smaller n if unidirectional)
    # direction_consistency = 0.5 → use SKAT (mixed directions)

    # Weight toward the more appropriate test
    weight_burden = (direction_consistency - 0.5) * 2  # 0 to 1
    weight_burden = max(0.0, min(1.0, weight_burden))

    n_skato = weight_burden * n_burden + (1 - weight_burden) * n_skat

    # Apply correction for rho optimization (slight power loss)
    correction_factor = 1.1

    return ceil(Int, n_skato * correction_factor)
end

"""
    sample_size_meta(; alpha::Float64=5e-8, power::Float64=0.8,
                      n_studies::Int=5,
                      effect_size::Float64=0.3,
                      effect_variance::Float64=0.1,
                      heterogeneity::Float64=0.0) -> Vector{Int}

Calculate sample sizes for meta-analysis studies.

# Arguments
- `alpha`: Significance level
- `power`: Desired combined power
- `n_studies`: Number of studies
- `effect_size`: Expected effect size
- `effect_variance`: Within-study variance
- `heterogeneity`: Between-study variance (τ²)

# Returns
- Vector of sample sizes for each study

# Notes
Assumes equal allocation across studies.
"""
function sample_size_meta(; alpha::Float64=5e-8,
                            power::Float64=0.8,
                            n_studies::Int=5,
                            effect_size::Float64=0.3,
                            effect_variance::Float64=0.1,
                            heterogeneity::Float64=0.0)::Vector{Int}
    z_alpha = quantile(Normal(), 1 - alpha / 2)
    z_beta = quantile(Normal(), power)

    # Required NCP for combined analysis
    ncp_required = (z_alpha + z_beta)^2

    # Under fixed effects with equal n:
    # Combined SE ≈ σ / √(k × n)
    # NCP = β² × k × n / σ²

    # Under random effects:
    # Combined variance ≈ σ²/(k×n) + τ²
    # Need to solve iteratively

    if heterogeneity ≈ 0.0
        # Fixed effects
        n_per_study = ceil(Int, ncp_required * effect_variance / (effect_size^2 * n_studies))
    else
        # Random effects - iterative solution
        n_per_study = 100  # Initial guess

        for _ in 1:100
            # Combined variance
            within_var = effect_variance / (n_studies * n_per_study)
            total_var = within_var + heterogeneity

            # NCP
            ncp = effect_size^2 / total_var

            # Update n
            n_new = ceil(Int, ncp_required * effect_variance / (effect_size^2 * n_studies))

            if abs(n_new - n_per_study) < 1
                break
            end

            n_per_study = n_new
        end
    end

    return fill(n_per_study, n_studies)
end

"""
    sample_size_sequencing(; alpha::Float64=5e-8, power::Float64=0.8,
                            region_size::Int=5000,
                            mutation_rate::Float64=1e-8,
                            effect_size::Float64=0.5,
                            enrichment::Float64=2.0) -> Int

Calculate sample size for exome/genome sequencing study.

# Arguments
- `alpha`: Significance level
- `power`: Desired power
- `region_size`: Size of target region in base pairs
- `mutation_rate`: Per-base per-generation mutation rate
- `effect_size`: Expected effect size
- `enrichment`: Expected enrichment of causal variants vs. neutral

# Returns
- Required sample size
"""
function sample_size_sequencing(; alpha::Float64=5e-8,
                                  power::Float64=0.8,
                                  region_size::Int=5000,
                                  mutation_rate::Float64=1e-8,
                                  effect_size::Float64=0.5,
                                  enrichment::Float64=2.0)::Int
    # Expected number of rare variants
    # Using coalescent expectation: E[S] ≈ θ × L × sum(1/i for i in 1:n-1)
    # where θ = 4 × Ne × μ

    # Approximate cumulative MAF per individual
    # For rare variants: cumulative MAF ≈ θ × L / n

    ne = 10000  # Effective population size
    theta = 4 * ne * mutation_rate

    # Initial sample size estimate
    n_initial = sample_size_burden(
        alpha=alpha, power=power,
        cumulative_maf=theta * region_size * enrichment * 0.1,  # Rough estimate
        effect_size=effect_size
    )

    # Refine based on expected variant discovery
    # More samples → more variants discovered → more power

    n = n_initial
    for _ in 1:10
        # Expected variants at this n
        harmonic = sum(1.0 / i for i in 1:(n-1))
        expected_variants = theta * region_size * harmonic

        # Expected cumulative MAF of causal variants
        expected_cmaf = theta * region_size * enrichment * 0.1 * log(n) / n

        # Update sample size
        n_new = sample_size_burden(
            alpha=alpha, power=power,
            cumulative_maf=expected_cmaf,
            effect_size=effect_size
        )

        if abs(n_new - n) < n * 0.01
            break
        end

        n = ceil(Int, (n + n_new) / 2)
    end

    return n
end

"""
    optimal_case_control_ratio(; maf::Float64=0.01, odds_ratio::Float64=2.0,
                                prevalence::Float64=0.01,
                                cost_ratio::Float64=1.0) -> Float64

Calculate optimal case-to-control ratio.

# Arguments
- `maf`: Minor allele frequency
- `odds_ratio`: Expected odds ratio
- `prevalence`: Disease prevalence
- `cost_ratio`: Cost of recruiting a case relative to a control

# Returns
- Optimal ratio (cases/controls)

# Notes
When cases are more expensive, use more controls (ratio < 1).
"""
function optimal_case_control_ratio(; maf::Float64=0.01,
                                      odds_ratio::Float64=2.0,
                                      prevalence::Float64=0.01,
                                      cost_ratio::Float64=1.0)::Float64
    # MAF in cases and controls
    p0 = maf
    p1 = p0 * odds_ratio / (1 + p0 * (odds_ratio - 1))

    # Variance in cases and controls
    var0 = p0 * (1 - p0)
    var1 = p1 * (1 - p1)

    # Optimal ratio for equal costs: √(var1/var0)
    optimal_equal_cost = sqrt(var1 / var0)

    # Adjust for cost ratio
    optimal_ratio = optimal_equal_cost / sqrt(cost_ratio)

    return optimal_ratio
end

"""
    minimum_detectable_effect(; n_samples::Int=10000, alpha::Float64=5e-8,
                               power::Float64=0.8, maf::Float64=0.01) -> Float64

Calculate minimum detectable effect size.

# Arguments
- `n_samples`: Sample size
- `alpha`: Significance level
- `power`: Desired power
- `maf`: Minor allele frequency

# Returns
- Minimum detectable beta (effect size)
"""
function minimum_detectable_effect(; n_samples::Int=10000,
                                     alpha::Float64=5e-8,
                                     power::Float64=0.8,
                                     maf::Float64=0.01)::Float64
    z_alpha = quantile(Normal(), 1 - alpha / 2)
    z_beta = quantile(Normal(), power)

    # Variance of genotype
    var_g = 2 * maf * (1 - maf)

    # Solve for beta from n = (z_α + z_β)² / (β² × n × Var(G))
    beta = (z_alpha + z_beta) / sqrt(n_samples * var_g)

    return beta
end

"""
    sample_size_table(params::SampleSizeParams;
                       n_range::UnitRange{Int}=1000:1000:50000) -> Dict{String, Any}

Generate sample size/power table for various scenarios.

# Arguments
- `params`: Sample size parameters
- `n_range`: Range of sample sizes to evaluate

# Returns
- Dictionary with power calculations for each sample size
"""
function sample_size_table(params::SampleSizeParams;
                            n_range::UnitRange{Int}=1000:1000:50000)::Dict{String, Any}
    results = Dict{String, Any}[]

    maf_mean = (params.maf_range[1] + params.maf_range[2]) / 2
    cumulative_maf = maf_mean * params.n_variants * params.prop_causal

    for n in n_range
        # Power for burden
        z_alpha = quantile(Normal(), 1 - params.alpha / 2)
        var_g = 2 * cumulative_maf * (1 - cumulative_maf)
        ncp_burden = n * params.effect_size^2 * var_g
        power_burden = cdf(Normal(), sqrt(ncp_burden) - z_alpha)

        # Power for SKAT (approximate)
        m = ceil(Int, params.n_variants * params.prop_causal)
        ncp_skat = n * m * params.effect_size^2 * 2 * maf_mean * (1 - maf_mean)
        power_skat = cdf(Normal(), sqrt(ncp_skat / 2) - z_alpha)

        push!(results, Dict(
            "n" => n,
            "power_burden" => power_burden,
            "power_skat" => power_skat,
            "power_skato" => max(power_burden, power_skat) * 0.95  # Approximate
        ))
    end

    Dict{String, Any}(
        "parameters" => Dict(
            "alpha" => params.alpha,
            "target_power" => params.power,
            "maf_range" => params.maf_range,
            "n_variants" => params.n_variants,
            "effect_size" => params.effect_size,
            "prop_causal" => params.prop_causal
        ),
        "results" => results
    )
end

