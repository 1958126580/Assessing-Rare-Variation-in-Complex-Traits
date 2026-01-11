# ==============================================================================
# Forest Plot Generation
# ==============================================================================
#
# Methods for generating forest plot data for meta-analysis results.
#
# Based on: Zeggini & Morris, Chapter 8 - Meta-Analysis
# ==============================================================================

"""
    ForestPlotData

Data for generating a forest plot.

# Fields
- `study_names::Vector{String}`: Study names
- `effect_sizes::Vector{Float64}`: Effect size estimates
- `lower_ci::Vector{Float64}`: Lower confidence intervals
- `upper_ci::Vector{Float64}`: Upper confidence intervals
- `weights::Vector{Float64}`: Study weights
- `combined_effect::Float64`: Combined effect estimate
- `combined_lower::Float64`: Combined lower CI
- `combined_upper::Float64`: Combined upper CI
- `i_squared::Float64`: I² heterogeneity
- `effect_label::String`: Label for effect size axis
"""
struct ForestPlotData
    study_names::Vector{String}
    effect_sizes::Vector{Float64}
    lower_ci::Vector{Float64}
    upper_ci::Vector{Float64}
    weights::Vector{Float64}
    combined_effect::Float64
    combined_lower::Float64
    combined_upper::Float64
    i_squared::Float64
    effect_label::String
end

"""
    forest_plot_data(studies::Vector{NamedTuple};
                     method::Symbol=:fixed,
                     effect_type::Symbol=:beta) -> ForestPlotData

Generate forest plot data from study results.

# Arguments
- `studies`: Vector of study results with effect, se fields
- `method`: Meta-analysis method (:fixed, :random)
- `effect_type`: Type of effect (:beta, :or, :rr)

# Returns
- ForestPlotData
"""
function forest_plot_data(studies::Vector{NamedTuple};
                          method::Symbol=:fixed,
                          effect_type::Symbol=:beta)::ForestPlotData
    n_studies = length(studies)

    names = String[]
    effects = Float64[]
    lower = Float64[]
    upper = Float64[]
    variances = Float64[]

    for study in studies
        name = get(study, :name, get(study, :study_id, "Study"))
        effect = get(study, :effect, get(study, :beta, NaN))
        se = get(study, :se, get(study, :standard_error, NaN))

        push!(names, string(name))
        push!(effects, effect)
        push!(variances, se^2)

        # 95% CI
        push!(lower, effect - 1.96 * se)
        push!(upper, effect + 1.96 * se)
    end

    # Compute weights
    if method == :fixed
        weights = 1.0 ./ variances
    else  # random effects
        # Estimate tau² using DerSimonian-Laird
        w = 1.0 ./ variances
        w_sum = sum(w)
        theta_fe = sum(w .* effects) / w_sum

        Q = sum(w .* (effects .- theta_fe).^2)
        df = n_studies - 1
        c = w_sum - sum(w.^2) / w_sum

        tau_sq = max(0, (Q - df) / c)
        weights = 1.0 ./ (variances .+ tau_sq)
    end

    # Normalize weights
    weights ./= sum(weights)

    # Combined estimate
    combined = sum(weights .* effects)
    combined_var = 1.0 / sum(1.0 ./ variances)

    if method == :random
        w = 1.0 ./ variances
        w_sum = sum(w)
        theta_fe = sum(w .* effects) / w_sum
        Q = sum(w .* (effects .- theta_fe).^2)
        df = n_studies - 1
        c = w_sum - sum(w.^2) / w_sum
        tau_sq = max(0, (Q - df) / c)
        combined_var = 1.0 / sum(1.0 ./ (variances .+ tau_sq))
    end

    combined_se = sqrt(combined_var)
    combined_lower = combined - 1.96 * combined_se
    combined_upper = combined + 1.96 * combined_se

    # I² heterogeneity
    w = 1.0 ./ variances
    w_sum = sum(w)
    theta_fe = sum(w .* effects) / w_sum
    Q = sum(w .* (effects .- theta_fe).^2)
    i_sq = max(0, 100 * (Q - (n_studies - 1)) / Q)

    # Effect label
    effect_label = if effect_type == :or
        "Odds Ratio"
    elseif effect_type == :rr
        "Relative Risk"
    else
        "Effect Size (β)"
    end

    return ForestPlotData(
        names, effects, lower, upper, weights .* 100,  # weights as percentages
        combined, combined_lower, combined_upper,
        i_sq, effect_label
    )
end

"""
    forest_plot_data(effects::Vector{Float64}, ses::Vector{Float64};
                     study_names::Vector{String}=String[],
                     method::Symbol=:fixed) -> ForestPlotData

Generate forest plot data from effect sizes and standard errors.

# Arguments
- `effects`: Effect size estimates
- `ses`: Standard errors
- `study_names`: Study names
- `method`: Meta-analysis method

# Returns
- ForestPlotData
"""
function forest_plot_data(effects::Vector{Float64}, ses::Vector{Float64};
                          study_names::Vector{String}=String[],
                          method::Symbol=:fixed)::ForestPlotData
    n = length(effects)

    if isempty(study_names)
        study_names = ["Study $i" for i in 1:n]
    end

    studies = [(name=study_names[i], effect=effects[i], se=ses[i]) for i in 1:n]
    return forest_plot_data(studies, method=method)
end

"""
    export_forest_json(data::ForestPlotData, filename::String)

Export forest plot data to JSON.

# Arguments
- `data`: Forest plot data
- `filename`: Output filename
"""
function export_forest_json(data::ForestPlotData, filename::String)
    studies = []
    for i in eachindex(data.study_names)
        push!(studies, Dict(
            "name" => data.study_names[i],
            "effect" => data.effect_sizes[i],
            "lower_ci" => data.lower_ci[i],
            "upper_ci" => data.upper_ci[i],
            "weight" => data.weights[i]
        ))
    end

    result = Dict(
        "studies" => studies,
        "combined" => Dict(
            "effect" => data.combined_effect,
            "lower_ci" => data.combined_lower,
            "upper_ci" => data.combined_upper
        ),
        "heterogeneity" => Dict(
            "i_squared" => data.i_squared
        ),
        "effect_label" => data.effect_label
    )

    open(filename, "w") do f
        JSON.print(f, result, 2)
    end
end

"""
    export_forest_tsv(data::ForestPlotData, filename::String)

Export forest plot data to TSV.

# Arguments
- `data`: Forest plot data
- `filename`: Output filename
"""
function export_forest_tsv(data::ForestPlotData, filename::String)
    open(filename, "w") do f
        println(f, "study\teffect\tlower_ci\tupper_ci\tweight")

        for i in eachindex(data.study_names)
            println(f, "$(data.study_names[i])\t$(data.effect_sizes[i])\t$(data.lower_ci[i])\t$(data.upper_ci[i])\t$(data.weights[i])")
        end

        println(f, "Combined\t$(data.combined_effect)\t$(data.combined_lower)\t$(data.combined_upper)\t100.0")
    end
end

"""
    add_subgroup(data::ForestPlotData, subgroup_name::String,
                 indices::Vector{Int}) -> ForestPlotData

Create forest plot for subgroup analysis.

# Arguments
- `data`: Original forest plot data
- `subgroup_name`: Name for subgroup
- `indices`: Indices of studies in subgroup

# Returns
- ForestPlotData for subgroup
"""
function add_subgroup(data::ForestPlotData, subgroup_name::String,
                      indices::Vector{Int})::ForestPlotData
    sub_names = data.study_names[indices]
    sub_effects = data.effect_sizes[indices]
    sub_lower = data.lower_ci[indices]
    sub_upper = data.upper_ci[indices]

    # Recompute weights and combined for subgroup
    ses = (sub_upper .- sub_lower) ./ (2 * 1.96)
    return forest_plot_data(sub_effects, ses, study_names=sub_names)
end

"""
    forest_with_or_scale(data::ForestPlotData) -> ForestPlotData

Convert forest plot to OR scale (exponential).

# Arguments
- `data`: Forest plot data on log scale

# Returns
- ForestPlotData on OR scale
"""
function forest_with_or_scale(data::ForestPlotData)::ForestPlotData
    return ForestPlotData(
        data.study_names,
        exp.(data.effect_sizes),
        exp.(data.lower_ci),
        exp.(data.upper_ci),
        data.weights,
        exp(data.combined_effect),
        exp(data.combined_lower),
        exp(data.combined_upper),
        data.i_squared,
        "Odds Ratio"
    )
end

"""
    funnel_plot_data(data::ForestPlotData) -> NamedTuple

Generate funnel plot data for publication bias assessment.

# Arguments
- `data`: Forest plot data

# Returns
- NamedTuple with funnel plot coordinates
"""
function funnel_plot_data(data::ForestPlotData)
    # Standard errors (from CI width)
    ses = (data.upper_ci .- data.lower_ci) ./ (2 * 1.96)

    # Pseudo 95% CI funnel
    se_range = range(0, maximum(ses) * 1.1, length=50)
    funnel_lower = data.combined_effect .- 1.96 .* se_range
    funnel_upper = data.combined_effect .+ 1.96 .* se_range

    return (
        effects = data.effect_sizes,
        standard_errors = ses,
        combined_effect = data.combined_effect,
        funnel_se = collect(se_range),
        funnel_lower = funnel_lower,
        funnel_upper = funnel_upper
    )
end

"""
    forest_summary(data::ForestPlotData) -> Dict{String, Any}

Summarize forest plot data.

# Arguments
- `data`: Forest plot data

# Returns
- Summary statistics
"""
function forest_summary(data::ForestPlotData)::Dict{String, Any}
    n_studies = length(data.study_names)

    # Count studies consistent with combined
    n_consistent = 0
    for i in 1:n_studies
        # Check if combined effect is within study CI
        if data.combined_effect >= data.lower_ci[i] && data.combined_effect <= data.upper_ci[i]
            n_consistent += 1
        end
    end

    # Direction consistency
    n_positive = count(e -> e > 0, data.effect_sizes)
    n_negative = n_studies - n_positive
    direction_consistent = (n_positive == n_studies) || (n_negative == n_studies)

    return Dict{String, Any}(
        "n_studies" => n_studies,
        "combined_effect" => data.combined_effect,
        "combined_ci" => (data.combined_lower, data.combined_upper),
        "i_squared" => data.i_squared,
        "heterogeneity" => data.i_squared > 75 ? "high" : (data.i_squared > 50 ? "moderate" : "low"),
        "n_consistent_with_combined" => n_consistent,
        "direction_consistent" => direction_consistent,
        "significant" => data.combined_lower > 0 || data.combined_upper < 0,
        "effect_label" => data.effect_label
    )
end

"""
    egger_test(data::ForestPlotData) -> NamedTuple

Egger's test for publication bias.

# Arguments
- `data`: Forest plot data

# Returns
- NamedTuple with Egger's test results
"""
function egger_test(data::ForestPlotData)
    ses = (data.upper_ci .- data.lower_ci) ./ (2 * 1.96)

    # Precision (1/SE)
    precision = 1.0 ./ ses

    # Standardized effect (effect / SE)
    std_effect = data.effect_sizes ./ ses

    # Linear regression: std_effect ~ precision
    n = length(data.effect_sizes)
    X = hcat(ones(n), precision)
    beta = X \ std_effect

    # Intercept test
    residuals = std_effect .- X * beta
    mse = sum(residuals.^2) / (n - 2)
    var_beta = mse * inv(X' * X)
    se_intercept = sqrt(var_beta[1, 1])

    t_stat = beta[1] / se_intercept
    pvalue = 2 * (1 - cdf(TDist(n - 2), abs(t_stat)))

    return (
        intercept = beta[1],
        se = se_intercept,
        t_statistic = t_stat,
        pvalue = pvalue,
        bias_detected = pvalue < 0.1
    )
end

