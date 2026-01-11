# ==============================================================================
# Effect Size Estimation for Rare Variant Studies
# ==============================================================================
#
# Methods for estimating and interpreting effect sizes in rare variant analyses.
#
# Reference: Zeggini & Morris, Chapter 9 - Power and Sample Size
# ==============================================================================

"""
    EffectSizeResult

Result of effect size estimation.

# Fields
- `estimate::Float64`: Point estimate
- `se::Float64`: Standard error
- `ci_lower::Float64`: Lower confidence interval
- `ci_upper::Float64`: Upper confidence interval
- `method::String`: Estimation method
- `units::String`: Units of the effect size
"""
struct EffectSizeResult
    estimate::Float64
    se::Float64
    ci_lower::Float64
    ci_upper::Float64
    method::String
    units::String
end

"""
    estimate_burden_effect(G::Matrix{Float64}, y::Vector{Float64},
                           covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0);
                           binary::Bool=false) -> EffectSizeResult

Estimate effect size for burden test.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `y`: Phenotype vector
- `covariates`: Optional covariate matrix
- `binary`: Whether phenotype is binary

# Returns
- Effect size result (beta for continuous, log-OR for binary)
"""
function estimate_burden_effect(G::Matrix{Float64}, y::Vector{Float64},
                                covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0);
                                binary::Bool=false)::EffectSizeResult
    n_samples = size(G, 1)

    # Compute burden score
    burden = vec(sum(G, dims=2))

    # Replace NaN with 0
    burden[isnan.(burden)] .= 0.0

    # Build design matrix
    if isempty(covariates)
        X = hcat(ones(n_samples), burden)
    else
        X = hcat(ones(n_samples), covariates, burden)
    end

    if binary
        # Logistic regression for effect size
        beta, se = logistic_effect(X, y)
        effect_idx = size(X, 2)  # Last coefficient is burden

        return EffectSizeResult(
            beta[effect_idx],
            se[effect_idx],
            beta[effect_idx] - 1.96 * se[effect_idx],
            beta[effect_idx] + 1.96 * se[effect_idx],
            "logistic regression",
            "log-odds ratio"
        )
    else
        # Linear regression
        beta = X \ y
        residuals = y .- X * beta
        sigma2 = sum(residuals.^2) / (n_samples - size(X, 2))
        var_beta = sigma2 * inv(X' * X)
        se = sqrt.(diag(var_beta))
        effect_idx = size(X, 2)

        return EffectSizeResult(
            beta[effect_idx],
            se[effect_idx],
            beta[effect_idx] - 1.96 * se[effect_idx],
            beta[effect_idx] + 1.96 * se[effect_idx],
            "linear regression",
            "beta coefficient"
        )
    end
end

"""
    logistic_effect(X::Matrix{Float64}, y::Vector{Float64};
                    max_iter::Int=100, tol::Float64=1e-6) -> Tuple{Vector{Float64}, Vector{Float64}}

Estimate logistic regression coefficients using IRLS.

# Arguments
- `X`: Design matrix
- `y`: Binary outcome
- `max_iter`: Maximum iterations
- `tol`: Convergence tolerance

# Returns
- Tuple of (coefficients, standard errors)
"""
function logistic_effect(X::Matrix{Float64}, y::Vector{Float64};
                         max_iter::Int=100, tol::Float64=1e-6)::Tuple{Vector{Float64}, Vector{Float64}}
    n, p = size(X)
    beta = zeros(p)

    for iter in 1:max_iter
        eta = X * beta
        mu = 1.0 ./ (1.0 .+ exp.(-eta))
        mu = clamp.(mu, 1e-10, 1 - 1e-10)

        W = Diagonal(mu .* (1.0 .- mu))
        z = eta .+ (y .- mu) ./ (mu .* (1.0 .- mu))

        XtWX = X' * W * X
        XtWz = X' * W * z

        beta_new = XtWX \ XtWz

        if maximum(abs.(beta_new .- beta)) < tol
            beta = beta_new
            break
        end
        beta = beta_new
    end

    # Standard errors
    eta = X * beta
    mu = 1.0 ./ (1.0 .+ exp.(-eta))
    mu = clamp.(mu, 1e-10, 1 - 1e-10)
    W = Diagonal(mu .* (1.0 .- mu))

    var_beta = inv(X' * W * X)
    se = sqrt.(diag(var_beta))

    return (beta, se)
end

"""
    estimate_variance_explained(Q::Float64, n_samples::Int, n_variants::Int) -> Float64

Estimate variance explained by genetic region from SKAT statistic.

# Arguments
- `Q`: SKAT statistic
- `n_samples`: Number of samples
- `n_variants`: Number of variants

# Returns
- Estimated proportion of variance explained
"""
function estimate_variance_explained(Q::Float64, n_samples::Int, n_variants::Int)::Float64
    # Approximate variance explained
    # R² ≈ Q / (n_samples * n_variants)
    return Q / (n_samples * n_variants)
end

"""
    cohens_d(group1::Vector{Float64}, group2::Vector{Float64}) -> Float64

Compute Cohen's d effect size for group comparison.

# Arguments
- `group1`: Values for group 1
- `group2`: Values for group 2

# Returns
- Cohen's d
"""
function cohens_d(group1::Vector{Float64}, group2::Vector{Float64})::Float64
    n1 = length(group1)
    n2 = length(group2)

    mean1 = mean(group1)
    mean2 = mean(group2)

    var1 = var(group1)
    var2 = var(group2)

    # Pooled standard deviation
    pooled_sd = sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))

    if pooled_sd ≈ 0
        return 0.0
    end

    return (mean1 - mean2) / pooled_sd
end

"""
    hedges_g(group1::Vector{Float64}, group2::Vector{Float64}) -> Float64

Compute Hedges' g (bias-corrected effect size).

# Arguments
- `group1`: Values for group 1
- `group2`: Values for group 2

# Returns
- Hedges' g
"""
function hedges_g(group1::Vector{Float64}, group2::Vector{Float64})::Float64
    d = cohens_d(group1, group2)
    n = length(group1) + length(group2)

    # Bias correction factor
    J = 1 - 3 / (4 * (n - 2) - 1)

    return J * d
end

"""
    odds_ratio(a::Int, b::Int, c::Int, d::Int) -> NamedTuple

Compute odds ratio from 2x2 contingency table.

# Arguments
- `a`: Cases with exposure
- `b`: Controls with exposure
- `c`: Cases without exposure
- `d`: Controls without exposure

# Returns
- NamedTuple with OR, CI, and p-value
"""
function odds_ratio(a::Int, b::Int, c::Int, d::Int)
    or = (a * d) / (b * c)

    # Log odds ratio SE
    se_log_or = sqrt(1/a + 1/b + 1/c + 1/d)

    # Confidence interval
    log_or = log(or)
    ci_lower = exp(log_or - 1.96 * se_log_or)
    ci_upper = exp(log_or + 1.96 * se_log_or)

    # P-value (Wald test)
    z = log_or / se_log_or
    pvalue = 2 * (1 - cdf(Normal(), abs(z)))

    return (or=or, se=se_log_or, ci_lower=ci_lower, ci_upper=ci_upper, pvalue=pvalue)
end

"""
    relative_risk(a::Int, b::Int, c::Int, d::Int) -> NamedTuple

Compute relative risk from 2x2 contingency table.

# Arguments
- `a`: Cases with exposure
- `b`: Non-cases with exposure
- `c`: Cases without exposure
- `d`: Non-cases without exposure

# Returns
- NamedTuple with RR, CI, and p-value
"""
function relative_risk(a::Int, b::Int, c::Int, d::Int)
    n1 = a + b
    n2 = c + d

    p1 = a / n1
    p2 = c / n2

    rr = p1 / p2

    # Log RR SE
    se_log_rr = sqrt(1/a - 1/n1 + 1/c - 1/n2)

    # Confidence interval
    log_rr = log(rr)
    ci_lower = exp(log_rr - 1.96 * se_log_rr)
    ci_upper = exp(log_rr + 1.96 * se_log_rr)

    # P-value
    z = log_rr / se_log_rr
    pvalue = 2 * (1 - cdf(Normal(), abs(z)))

    return (rr=rr, se=se_log_rr, ci_lower=ci_lower, ci_upper=ci_upper, pvalue=pvalue)
end

"""
    attributable_risk(p_exposed::Float64, p_unexposed::Float64) -> Float64

Compute attributable risk (risk difference).

# Arguments
- `p_exposed`: Risk in exposed group
- `p_unexposed`: Risk in unexposed group

# Returns
- Attributable risk
"""
function attributable_risk(p_exposed::Float64, p_unexposed::Float64)::Float64
    return p_exposed - p_unexposed
end

"""
    population_attributable_fraction(rr::Float64, p_exposure::Float64) -> Float64

Compute population attributable fraction.

# Arguments
- `rr`: Relative risk
- `p_exposure`: Prevalence of exposure in population

# Returns
- PAF
"""
function population_attributable_fraction(rr::Float64, p_exposure::Float64)::Float64
    return p_exposure * (rr - 1) / (1 + p_exposure * (rr - 1))
end

"""
    effect_size_to_power(effect_size::Float64, n::Int, alpha::Float64;
                         test::Symbol=:two_sided) -> Float64

Convert effect size to statistical power.

# Arguments
- `effect_size`: Cohen's d or similar
- `n`: Sample size per group
- `alpha`: Significance level
- `test`: Type of test (:two_sided, :one_sided)

# Returns
- Power
"""
function effect_size_to_power(effect_size::Float64, n::Int, alpha::Float64;
                              test::Symbol=:two_sided)::Float64
    if test == :two_sided
        z_alpha = quantile(Normal(), 1 - alpha/2)
    else
        z_alpha = quantile(Normal(), 1 - alpha)
    end

    # Non-centrality parameter
    ncp = effect_size * sqrt(n / 2)

    # Power
    power = 1 - cdf(Normal(), z_alpha - ncp) + cdf(Normal(), -z_alpha - ncp)

    return power
end

"""
    minimum_detectable_effect(n::Int, alpha::Float64, power::Float64;
                              test::Symbol=:two_sided) -> Float64

Compute minimum detectable effect size.

# Arguments
- `n`: Sample size per group
- `alpha`: Significance level
- `power`: Desired power
- `test`: Type of test

# Returns
- Minimum detectable effect size (Cohen's d)
"""
function minimum_detectable_effect(n::Int, alpha::Float64, power::Float64;
                                   test::Symbol=:two_sided)::Float64
    if test == :two_sided
        z_alpha = quantile(Normal(), 1 - alpha/2)
    else
        z_alpha = quantile(Normal(), 1 - alpha)
    end

    z_beta = quantile(Normal(), power)

    return (z_alpha + z_beta) * sqrt(2 / n)
end

"""
    convert_effect_size(effect::Float64, from::Symbol, to::Symbol;
                        baseline_risk::Float64=0.1) -> Float64

Convert between different effect size measures.

# Arguments
- `effect`: Effect size value
- `from`: Source measure (:or, :rr, :hr, :d)
- `to`: Target measure
- `baseline_risk`: Baseline risk for OR/RR conversions

# Returns
- Converted effect size
"""
function convert_effect_size(effect::Float64, from::Symbol, to::Symbol;
                             baseline_risk::Float64=0.1)::Float64
    if from == to
        return effect
    end

    # Convert to log-odds ratio as intermediate
    log_or = if from == :or
        log(effect)
    elseif from == :rr
        # Approximate RR to OR conversion
        log(effect * (1 - baseline_risk) / (1 - baseline_risk * effect))
    elseif from == :d
        # Cohen's d to log-OR
        effect * π / sqrt(3)
    else
        error("Unknown source measure: $from")
    end

    # Convert from log-OR to target
    if to == :or
        return exp(log_or)
    elseif to == :rr
        # Approximate OR to RR
        or = exp(log_or)
        return or / (1 - baseline_risk + baseline_risk * or)
    elseif to == :d
        return log_or * sqrt(3) / π
    else
        error("Unknown target measure: $to")
    end
end

"""
    effect_size_interpretation(d::Float64) -> String

Interpret effect size magnitude.

# Arguments
- `d`: Effect size (Cohen's d scale)

# Returns
- Interpretation string
"""
function effect_size_interpretation(d::Float64)::String
    d_abs = abs(d)

    if d_abs < 0.2
        return "negligible"
    elseif d_abs < 0.5
        return "small"
    elseif d_abs < 0.8
        return "medium"
    else
        return "large"
    end
end

