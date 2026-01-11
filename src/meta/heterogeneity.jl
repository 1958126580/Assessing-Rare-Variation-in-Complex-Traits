# ==============================================================================
# Heterogeneity Assessment for Rare Variant Meta-Analysis
# ==============================================================================
#
# Methods for detecting and quantifying between-study heterogeneity
# in rare variant association studies.
#
# Based on: Zeggini & Morris, Chapter 10 - Meta-Analysis
# ==============================================================================

"""
    HeterogeneityResult

Results from heterogeneity assessment.

# Fields
- `q_statistic::Float64`: Cochran's Q statistic
- `q_pvalue::Float64`: P-value for Q
- `i_squared::Float64`: I² percentage
- `tau_squared::Float64`: Between-study variance
- `h_squared::Float64`: H² statistic
- `prediction_interval::Tuple{Float64,Float64}`: 95% prediction interval
"""
struct HeterogeneityResult
    q_statistic::Float64
    q_pvalue::Float64
    i_squared::Float64
    tau_squared::Float64
    h_squared::Float64
    prediction_interval::Tuple{Float64, Float64}
end

"""
    cochran_q_test(betas::Vector{Float64}, ses::Vector{Float64}) -> Tuple{Float64, Float64, Int}

Cochran's Q test for heterogeneity.

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- Tuple of (Q statistic, p-value, degrees of freedom)

# Method
Q = Σ wᵢ(βᵢ - β̂)²

where β̂ is the fixed-effect combined estimate and wᵢ = 1/σᵢ².
Under homogeneity, Q ~ χ²(k-1).
"""
function cochran_q_test(betas::Vector{Float64}, ses::Vector{Float64})::Tuple{Float64, Float64, Int}
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 1
        return (NaN, NaN, 0)
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)

    # Weights
    w = 1.0 ./ (valid_ses.^2)

    # Fixed-effect estimate
    beta_fe = sum(w .* valid_betas) / sum(w)

    # Q statistic
    Q = sum(w .* (valid_betas .- beta_fe).^2)

    # Degrees of freedom
    df = k - 1

    # P-value
    pvalue = ccdf(Chisq(df), Q)

    return (Q, pvalue, df)
end

"""
    i_squared(betas::Vector{Float64}, ses::Vector{Float64}) -> Float64

Compute I² statistic (percentage of variance due to heterogeneity).

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- I² value (0-100%)

# Interpretation
- 0-25%: Low heterogeneity
- 25-50%: Moderate heterogeneity
- 50-75%: Substantial heterogeneity
- >75%: Considerable heterogeneity
"""
function i_squared(betas::Vector{Float64}, ses::Vector{Float64})::Float64
    Q, _, df = cochran_q_test(betas, ses)

    if isnan(Q) || df <= 0
        return NaN
    end

    # I² = max(0, (Q - df) / Q × 100%)
    return max(0.0, (Q - df) / Q * 100.0)
end

"""
    h_squared(betas::Vector{Float64}, ses::Vector{Float64}) -> Float64

Compute H² statistic (Q/df ratio).

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- H² value

# Notes
H² ≥ 1 always. Values close to 1 indicate homogeneity.
"""
function h_squared(betas::Vector{Float64}, ses::Vector{Float64})::Float64
    Q, _, df = cochran_q_test(betas, ses)

    if isnan(Q) || df <= 0
        return NaN
    end

    return max(1.0, Q / df)
end

"""
    tau_squared_dl(betas::Vector{Float64}, ses::Vector{Float64}) -> Float64

Estimate τ² using DerSimonian-Laird method.

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- τ² (between-study variance)
"""
function tau_squared_dl(betas::Vector{Float64}, ses::Vector{Float64})::Float64
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 1
        return 0.0
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]

    # Weights
    w = 1.0 ./ (valid_ses.^2)

    # Fixed-effect estimate
    beta_fe = sum(w .* valid_betas) / sum(w)

    # Q
    Q = sum(w .* (valid_betas .- beta_fe).^2)
    df = length(valid_betas) - 1

    # C factor
    C = sum(w) - sum(w.^2) / sum(w)

    # τ²
    tau_sq = max(0.0, (Q - df) / C)

    return tau_sq
end

"""
    tau_squared_reml(betas::Vector{Float64}, ses::Vector{Float64};
                      max_iter::Int=100, tol::Float64=1e-8) -> Float64

Estimate τ² using Restricted Maximum Likelihood (REML).

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors
- `max_iter`: Maximum iterations
- `tol`: Convergence tolerance

# Returns
- τ² estimate

# Notes
REML is less biased than DL, especially for small samples.
"""
function tau_squared_reml(betas::Vector{Float64}, ses::Vector{Float64};
                           max_iter::Int=100, tol::Float64=1e-8)::Float64
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 1
        return 0.0
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)
    variances = valid_ses.^2

    # Initialize with DL estimate
    tau_sq = tau_squared_dl(betas, ses)

    for _ in 1:max_iter
        tau_sq_old = tau_sq

        # Total variances
        v_total = variances .+ tau_sq

        # Weights
        w = 1.0 ./ v_total

        # Combined estimate
        beta_hat = sum(w .* valid_betas) / sum(w)

        # REML update
        numerator = sum(w.^2 .* (valid_betas .- beta_hat).^2) - sum(w) + sum(w.^2) / sum(w)
        denominator = sum(w.^2)

        tau_sq = max(0.0, tau_sq + numerator / denominator)

        if abs(tau_sq - tau_sq_old) < tol
            break
        end
    end

    return tau_sq
end

"""
    tau_squared_pm(betas::Vector{Float64}, ses::Vector{Float64}) -> Float64

Estimate τ² using Paule-Mandel method.

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors

# Returns
- τ² estimate

# Notes
Iterative method that is robust to outliers.
"""
function tau_squared_pm(betas::Vector{Float64}, ses::Vector{Float64};
                         max_iter::Int=100, tol::Float64=1e-8)::Float64
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 1
        return 0.0
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)
    variances = valid_ses.^2

    # Initialize
    tau_sq = tau_squared_dl(betas, ses)

    for _ in 1:max_iter
        tau_sq_old = tau_sq

        # Total variances
        v_total = variances .+ tau_sq

        # Weights
        w = 1.0 ./ v_total

        # Combined estimate
        beta_hat = sum(w .* valid_betas) / sum(w)

        # Generalized Q
        Q_gen = sum(w .* (valid_betas .- beta_hat).^2)

        # PM update (solve Q_gen = k - 1)
        if Q_gen > k - 1
            # Increase tau_sq
            delta = (Q_gen - (k - 1)) / sum(w.^2)
            tau_sq = tau_sq + delta
        else
            # Decrease tau_sq (but not below 0)
            delta = ((k - 1) - Q_gen) / sum(w.^2)
            tau_sq = max(0.0, tau_sq - delta)
        end

        if abs(tau_sq - tau_sq_old) < tol
            break
        end
    end

    return tau_sq
end

"""
    prediction_interval(beta_meta::Float64, se_meta::Float64, tau_sq::Float64, k::Int) -> Tuple{Float64, Float64}

Compute 95% prediction interval for true effect in a new study.

# Arguments
- `beta_meta`: Combined effect estimate
- `se_meta`: Standard error of combined estimate
- `tau_sq`: Between-study variance
- `k`: Number of studies

# Returns
- Tuple of (lower, upper) bounds

# Notes
The prediction interval accounts for heterogeneity and is always
wider than the confidence interval.
"""
function prediction_interval(beta_meta::Float64, se_meta::Float64,
                              tau_sq::Float64, k::Int)::Tuple{Float64, Float64}
    if isnan(beta_meta) || isnan(se_meta) || k <= 1
        return (NaN, NaN)
    end

    # Prediction SE includes tau_sq
    se_pred = sqrt(se_meta^2 + tau_sq)

    # Use t-distribution with k-2 degrees of freedom
    df = max(1, k - 2)
    t_crit = quantile(TDist(df), 0.975)

    lower = beta_meta - t_crit * se_pred
    upper = beta_meta + t_crit * se_pred

    return (lower, upper)
end

"""
    assess_heterogeneity(betas::Vector{Float64}, ses::Vector{Float64};
                          tau_method::Symbol=:dl) -> HeterogeneityResult

Comprehensive heterogeneity assessment.

# Arguments
- `betas`: Effect size estimates
- `ses`: Standard errors
- `tau_method`: Method for τ² estimation (:dl, :reml, :pm)

# Returns
- `HeterogeneityResult`: Complete heterogeneity assessment
"""
function assess_heterogeneity(betas::Vector{Float64}, ses::Vector{Float64};
                               tau_method::Symbol=:dl)::HeterogeneityResult
    Q, q_pvalue, df = cochran_q_test(betas, ses)
    I2 = i_squared(betas, ses)
    H2 = h_squared(betas, ses)

    # Estimate tau_squared
    tau_sq = if tau_method == :reml
        tau_squared_reml(betas, ses)
    elseif tau_method == :pm
        tau_squared_pm(betas, ses)
    else
        tau_squared_dl(betas, ses)
    end

    # Combined estimate for prediction interval
    beta_meta, se_meta, _ = fixed_effect_meta(betas, ses)
    k = count(i -> !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0, 1:length(betas))
    pred_int = prediction_interval(beta_meta, se_meta, tau_sq, k)

    HeterogeneityResult(Q, q_pvalue, I2, tau_sq, H2, pred_int)
end

"""
    galbraith_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                         study_names::Vector{String}) -> Dict{String, Any}

Prepare data for Galbraith (radial) plot.

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `study_names`: Study identifiers

# Returns
- Dictionary with plot data
"""
function galbraith_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                              study_names::Vector{String})::Dict{String, Any}
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if isempty(valid_idx)
        return Dict{String, Any}()
    end

    # Precision (1/SE)
    precisions = 1.0 ./ ses[valid_idx]

    # Z-scores (β/SE)
    z_scores = betas[valid_idx] ./ ses[valid_idx]

    # Combined estimate line
    beta_meta, se_meta, _ = fixed_effect_meta(betas, ses)

    Dict{String, Any}(
        "x" => precisions,
        "y" => z_scores,
        "names" => study_names[valid_idx],
        "regression_slope" => beta_meta,
        "lower_bound_slope" => beta_meta - 1.96 * se_meta,
        "upper_bound_slope" => beta_meta + 1.96 * se_meta
    )
end

"""
    baujat_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                      study_names::Vector{String}) -> Dict{String, Any}

Prepare data for Baujat plot (contribution to Q vs. influence).

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `study_names`: Study identifiers

# Returns
- Dictionary with plot data
"""
function baujat_plot_data(betas::Vector{Float64}, ses::Vector{Float64},
                           study_names::Vector{String})::Dict{String, Any}
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if isempty(valid_idx)
        return Dict{String, Any}()
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    k = length(valid_betas)

    # Weights
    w = 1.0 ./ (valid_ses.^2)
    W = sum(w)

    # Combined estimate
    beta_fe = sum(w .* valid_betas) / W

    # Contribution to Q
    q_contrib = w .* (valid_betas .- beta_fe).^2

    # Influence on combined estimate (leave-one-out)
    influence = Float64[]
    for i in 1:k
        # Estimate without study i
        mask = trues(k)
        mask[i] = false

        w_loo = w[mask]
        beta_loo = betas[valid_idx[mask]]

        beta_fe_loo = sum(w_loo .* beta_loo) / sum(w_loo)

        push!(influence, abs(beta_fe - beta_fe_loo))
    end

    Dict{String, Any}(
        "x" => q_contrib,
        "y" => influence,
        "names" => study_names[valid_idx],
        "total_Q" => sum(q_contrib)
    )
end

"""
    sensitivity_analysis(betas::Vector{Float64}, ses::Vector{Float64},
                          study_names::Vector{String}) -> Dict{String, Any}

Leave-one-out sensitivity analysis.

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `study_names`: Study identifiers

# Returns
- Dictionary with sensitivity analysis results
"""
function sensitivity_analysis(betas::Vector{Float64}, ses::Vector{Float64},
                               study_names::Vector{String})::Dict{String, Any}
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0]

    if length(valid_idx) <= 2
        return Dict{String, Any}()
    end

    valid_betas = betas[valid_idx]
    valid_ses = ses[valid_idx]
    valid_names = study_names[valid_idx]
    k = length(valid_betas)

    # Full analysis
    beta_full, se_full, p_full = fixed_effect_meta(valid_betas, valid_ses)
    I2_full = i_squared(valid_betas, valid_ses)

    # Leave-one-out
    loo_results = []

    for i in 1:k
        mask = trues(k)
        mask[i] = false

        beta_loo, se_loo, p_loo = fixed_effect_meta(valid_betas[mask], valid_ses[mask])
        I2_loo = i_squared(valid_betas[mask], valid_ses[mask])

        push!(loo_results, Dict(
            "excluded" => valid_names[i],
            "beta" => beta_loo,
            "se" => se_loo,
            "pvalue" => p_loo,
            "i_squared" => I2_loo,
            "beta_change" => beta_loo - beta_full,
            "i_squared_change" => I2_loo - I2_full
        ))
    end

    Dict{String, Any}(
        "full_analysis" => Dict(
            "beta" => beta_full,
            "se" => se_full,
            "pvalue" => p_full,
            "i_squared" => I2_full
        ),
        "leave_one_out" => loo_results
    )
end

"""
    subgroup_analysis(betas::Vector{Float64}, ses::Vector{Float64},
                       groups::Vector{String}) -> Dict{String, MetaAnalysisResult}

Subgroup meta-analysis.

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `groups`: Subgroup assignments

# Returns
- Dictionary of results by subgroup
"""
function subgroup_analysis(betas::Vector{Float64}, ses::Vector{Float64},
                            groups::Vector{String})::Dict{String, MetaAnalysisResult}
    results = Dict{String, MetaAnalysisResult}()
    unique_groups = unique(groups)

    for group in unique_groups
        idx = findall(g -> g == group, groups)

        if length(idx) < 2
            continue
        end

        group_betas = betas[idx]
        group_ses = ses[idx]

        beta_meta, se_meta, pvalue, tau_sq = random_effect_meta(group_betas, group_ses)
        I2, Q, q_pvalue = compute_heterogeneity(group_betas, group_ses)

        results[group] = MetaAnalysisResult(
            test_name = "Subgroup_$group",
            region_id = group,
            statistic = isnan(beta_meta) ? NaN : (beta_meta / se_meta)^2,
            pvalue = pvalue,
            beta_meta = beta_meta,
            se_meta = se_meta,
            n_studies = length(idx),
            n_variants = 0,
            n_samples_total = 0,
            i_squared = I2,
            q_statistic = Q,
            q_pvalue = q_pvalue,
            study_betas = group_betas,
            study_ses = group_ses,
            parameters = Dict{String,Any}(
                "subgroup" => group,
                "tau_squared" => tau_sq
            )
        )
    end

    return results
end

"""
    meta_regression(betas::Vector{Float64}, ses::Vector{Float64},
                     covariate::Vector{Float64}) -> Dict{String, Float64}

Random-effects meta-regression.

# Arguments
- `betas`: Effect estimates
- `ses`: Standard errors
- `covariate`: Study-level covariate

# Returns
- Dictionary with regression results
"""
function meta_regression(betas::Vector{Float64}, ses::Vector{Float64},
                          covariate::Vector{Float64})::Dict{String, Float64}
    valid_idx = [i for i in 1:length(betas)
                 if !isnan(betas[i]) && !isnan(ses[i]) && ses[i] > 0 && !isnan(covariate[i])]

    if length(valid_idx) < 3
        return Dict{String, Float64}()
    end

    y = betas[valid_idx]
    x = covariate[valid_idx]
    variances = ses[valid_idx].^2
    k = length(y)

    # Estimate tau_squared
    tau_sq = tau_squared_dl(y, ses[valid_idx])

    # Total variances
    v_total = variances .+ tau_sq

    # Weighted regression
    W = Diagonal(1.0 ./ v_total)
    X = hcat(ones(k), x)

    # (X'WX)^-1 X'Wy
    XWX = X' * W * X
    XWy = X' * W * y

    # Check invertibility
    if det(XWX) ≈ 0
        return Dict{String, Float64}()
    end

    coeffs = XWX \ XWy
    intercept = coeffs[1]
    slope = coeffs[2]

    # Standard errors
    cov_matrix = inv(XWX)
    se_intercept = sqrt(cov_matrix[1, 1])
    se_slope = sqrt(cov_matrix[2, 2])

    # Z-tests
    z_intercept = intercept / se_intercept
    z_slope = slope / se_slope

    p_intercept = 2.0 * (1.0 - cdf(Normal(), abs(z_intercept)))
    p_slope = 2.0 * (1.0 - cdf(Normal(), abs(z_slope)))

    # R² analog
    fitted = X * coeffs
    ss_total = sum((y .- mean(y)).^2 ./ v_total)
    ss_resid = sum((y .- fitted).^2 ./ v_total)
    r_squared = 1.0 - ss_resid / ss_total

    Dict{String, Float64}(
        "intercept" => intercept,
        "se_intercept" => se_intercept,
        "p_intercept" => p_intercept,
        "slope" => slope,
        "se_slope" => se_slope,
        "p_slope" => p_slope,
        "tau_squared" => tau_sq,
        "r_squared" => max(0.0, r_squared)
    )
end

