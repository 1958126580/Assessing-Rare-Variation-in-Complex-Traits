# ==============================================================================
# Power Estimation Through Simulation
# ==============================================================================
#
# Methods for estimating power through Monte Carlo simulation of rare variant
# studies under various genetic architectures.
#
# Based on: Zeggini & Morris, Chapter 12 - Study Design and Power
# ==============================================================================

"""
    SimulationParams

Parameters for power simulation.

# Fields
- `n_samples::Int`: Sample size
- `n_variants::Int`: Number of variants
- `maf_distribution::Symbol`: MAF distribution (:uniform, :exponential)
- `maf_range::Tuple{Float64,Float64}`: MAF range
- `prop_causal::Float64`: Proportion of causal variants
- `effect_distribution::Symbol`: Effect size distribution
- `effect_params::Tuple{Float64,Float64}`: Effect distribution parameters
- `direction_prop::Float64`: Proportion of protective effects
- `heritability::Float64`: Target heritability
- `prevalence::Float64`: Disease prevalence (for binary)
- `n_simulations::Int`: Number of simulations
"""
struct SimulationParams
    n_samples::Int
    n_variants::Int
    maf_distribution::Symbol
    maf_range::Tuple{Float64, Float64}
    prop_causal::Float64
    effect_distribution::Symbol
    effect_params::Tuple{Float64, Float64}
    direction_prop::Float64
    heritability::Float64
    prevalence::Float64
    n_simulations::Int

    SimulationParams(; n_samples::Int=5000,
                      n_variants::Int=50,
                      maf_distribution::Symbol=:uniform,
                      maf_range::Tuple{Float64,Float64}=(0.0001, 0.01),
                      prop_causal::Float64=0.2,
                      effect_distribution::Symbol=:normal,
                      effect_params::Tuple{Float64,Float64}=(0.0, 0.3),
                      direction_prop::Float64=0.5,
                      heritability::Float64=0.01,
                      prevalence::Float64=0.01,
                      n_simulations::Int=1000) =
        new(n_samples, n_variants, maf_distribution, maf_range, prop_causal,
            effect_distribution, effect_params, direction_prop, heritability,
            prevalence, n_simulations)
end

"""
    simulate_mafs(n_variants::Int, distribution::Symbol,
                   range::Tuple{Float64,Float64}) -> Vector{Float64}

Simulate minor allele frequencies.

# Arguments
- `n_variants`: Number of variants
- `distribution`: Distribution type (:uniform, :exponential, :beta)
- `range`: MAF range

# Returns
- Vector of simulated MAFs
"""
function simulate_mafs(n_variants::Int, distribution::Symbol,
                        range::Tuple{Float64, Float64})::Vector{Float64}
    min_maf, max_maf = range

    mafs = if distribution == :uniform
        rand(Uniform(min_maf, max_maf), n_variants)
    elseif distribution == :exponential
        # Exponential with more rare variants
        raw = rand(Exponential(0.003), n_variants)
        clamp.(raw, min_maf, max_maf)
    elseif distribution == :beta
        # Beta distribution skewed toward rare
        raw = rand(Beta(0.5, 50), n_variants)
        min_maf .+ raw .* (max_maf - min_maf)
    else
        rand(Uniform(min_maf, max_maf), n_variants)
    end

    return mafs
end

"""
    simulate_effects(n_variants::Int, prop_causal::Float64,
                      distribution::Symbol, params::Tuple{Float64,Float64},
                      direction_prop::Float64) -> Vector{Float64}

Simulate effect sizes.

# Arguments
- `n_variants`: Number of variants
- `prop_causal`: Proportion of causal variants
- `distribution`: Effect distribution (:normal, :uniform, :point_mass)
- `params`: Distribution parameters (mean, variance/width)
- `direction_prop`: Proportion with positive effects

# Returns
- Vector of effect sizes (0 for non-causal)
"""
function simulate_effects(n_variants::Int, prop_causal::Float64,
                           distribution::Symbol, params::Tuple{Float64, Float64},
                           direction_prop::Float64)::Vector{Float64}
    effects = zeros(n_variants)

    # Determine which variants are causal
    n_causal = ceil(Int, n_variants * prop_causal)
    causal_idx = sample(1:n_variants, n_causal, replace=false)

    # Simulate effect sizes for causal variants
    for j in causal_idx
        effect = if distribution == :normal
            abs(randn() * params[2])  # Take absolute value
        elseif distribution == :uniform
            rand(Uniform(params[1], params[2]))
        elseif distribution == :point_mass
            params[2]
        elseif distribution == :laplace
            rand(Laplace(0, params[2]))
        else
            abs(randn() * params[2])
        end

        # Assign direction
        if rand() > direction_prop
            effect = -effect
        end

        effects[j] = effect
    end

    return effects
end

"""
    simulate_genotypes(n_samples::Int, mafs::Vector{Float64}) -> Matrix{Float64}

Simulate genotype matrix under Hardy-Weinberg equilibrium.

# Arguments
- `n_samples`: Number of individuals
- `mafs`: Minor allele frequencies

# Returns
- Genotype matrix (n_samples × n_variants)
"""
function simulate_genotypes(n_samples::Int, mafs::Vector{Float64})::Matrix{Float64}
    n_variants = length(mafs)
    G = zeros(n_samples, n_variants)

    for j in 1:n_variants
        p = mafs[j]
        # Sample genotypes: 0, 1, or 2 copies of minor allele
        # P(G=0) = (1-p)², P(G=1) = 2p(1-p), P(G=2) = p²
        for i in 1:n_samples
            G[i, j] = sum(rand(2) .< p)
        end
    end

    return G
end

"""
    simulate_phenotype_continuous(G::Matrix{Float64}, effects::Vector{Float64},
                                   heritability::Float64) -> Vector{Float64}

Simulate continuous phenotype.

# Arguments
- `G`: Genotype matrix
- `effects`: Effect sizes
- `heritability`: Target heritability

# Returns
- Vector of phenotype values
"""
function simulate_phenotype_continuous(G::Matrix{Float64}, effects::Vector{Float64},
                                        heritability::Float64)::Vector{Float64}
    n_samples = size(G, 1)

    # Genetic component
    genetic = G * effects

    # Scale to achieve target heritability
    var_genetic = var(genetic)

    if var_genetic > 0
        var_error = var_genetic * (1 - heritability) / heritability
    else
        var_error = 1.0
    end

    # Environmental component
    error = randn(n_samples) * sqrt(var_error)

    # Phenotype
    y = genetic .+ error

    # Standardize
    y = (y .- mean(y)) ./ std(y)

    return y
end

"""
    simulate_phenotype_binary(G::Matrix{Float64}, effects::Vector{Float64},
                               prevalence::Float64) -> Vector{Int}

Simulate binary phenotype (case-control).

# Arguments
- `G`: Genotype matrix
- `effects`: Effect sizes (log-OR)
- `prevalence`: Target disease prevalence

# Returns
- Vector of case/control status (1/0)
"""
function simulate_phenotype_binary(G::Matrix{Float64}, effects::Vector{Float64},
                                    prevalence::Float64)::Vector{Int}
    n_samples = size(G, 1)

    # Liability
    liability = G * effects

    # Add environmental component
    liability = liability .+ randn(n_samples)

    # Convert to probability via logistic
    prob = 1.0 ./ (1.0 .+ exp.(-liability))

    # Adjust intercept for prevalence
    # Find threshold that gives desired prevalence
    threshold = quantile(liability, 1 - prevalence)

    # Case/control status
    y = Int.(liability .> threshold)

    return y
end

"""
    power_simulation(params::SimulationParams;
                      test_types::Vector{Symbol}=[:burden, :skat, :skat_o],
                      alpha::Float64=0.05,
                      trait_type::Symbol=:continuous) -> Dict{Symbol, Float64}

Estimate power through simulation.

# Arguments
- `params`: Simulation parameters
- `test_types`: Tests to evaluate
- `alpha`: Significance level
- `trait_type`: Type of trait (:continuous, :binary)

# Returns
- Dictionary mapping test type to estimated power
"""
function power_simulation(params::SimulationParams;
                           test_types::Vector{Symbol}=[:burden, :skat, :skat_o],
                           alpha::Float64=0.05,
                           trait_type::Symbol=:continuous)::Dict{Symbol, Float64}
    # Count rejections
    rejections = Dict{Symbol, Int}()
    for test in test_types
        rejections[test] = 0
    end

    for _ in 1:params.n_simulations
        # Simulate data
        mafs = simulate_mafs(params.n_variants, params.maf_distribution, params.maf_range)
        effects = simulate_effects(params.n_variants, params.prop_causal,
                                   params.effect_distribution, params.effect_params,
                                   params.direction_prop)
        G = simulate_genotypes(params.n_samples, mafs)

        if trait_type == :continuous
            y = simulate_phenotype_continuous(G, effects, params.heritability)
        else
            y_binary = simulate_phenotype_binary(G, effects, params.prevalence)
            y = Float64.(y_binary)
        end

        # Fit null model
        X = ones(params.n_samples, 1)
        null_model = fit_null_model(y, X)

        # Compute weights
        w = beta_weights(mafs)

        # Run tests
        for test in test_types
            pvalue = try
                if test == :burden
                    result = burden_test(G, null_model, weights=w)
                    result.pvalue
                elseif test == :skat
                    result = skat(G, null_model, weights=w)
                    result.pvalue
                elseif test == :skat_o
                    result = skat_o(G, null_model, weights=w)
                    result.pvalue
                elseif test == :acat_o
                    result = acat_o(G, null_model, weights=w)
                    result.pvalue
                else
                    1.0
                end
            catch
                1.0
            end

            if !isnan(pvalue) && pvalue < alpha
                rejections[test] += 1
            end
        end
    end

    # Calculate power
    power = Dict{Symbol, Float64}()
    for test in test_types
        power[test] = rejections[test] / params.n_simulations
    end

    return power
end

"""
    type1_error_simulation(; n_samples::Int=5000, n_variants::Int=50,
                            n_simulations::Int=10000, alpha::Float64=0.05,
                            test_types::Vector{Symbol}=[:burden, :skat]) -> Dict{Symbol, Float64}

Estimate Type I error rate through simulation.

# Arguments
- `n_samples`: Sample size
- `n_variants`: Number of variants
- `n_simulations`: Number of simulations
- `alpha`: Nominal significance level
- `test_types`: Tests to evaluate

# Returns
- Dictionary mapping test type to estimated Type I error rate
"""
function type1_error_simulation(; n_samples::Int=5000,
                                  n_variants::Int=50,
                                  n_simulations::Int=10000,
                                  alpha::Float64=0.05,
                                  test_types::Vector{Symbol}=[:burden, :skat])::Dict{Symbol, Float64}
    # Use simulation with no causal variants
    params = SimulationParams(
        n_samples=n_samples,
        n_variants=n_variants,
        prop_causal=0.0,  # No causal variants
        n_simulations=n_simulations
    )

    power_simulation(params, test_types=test_types, alpha=alpha)
end

"""
    calibration_check(; n_samples::Int=5000, n_variants::Int=50,
                       n_simulations::Int=10000,
                       test_type::Symbol=:skat) -> Dict{String, Any}

Check calibration of p-values under the null.

# Arguments
- `n_samples`: Sample size
- `n_variants`: Number of variants
- `n_simulations`: Number of simulations
- `test_type`: Test to check

# Returns
- Dictionary with calibration statistics
"""
function calibration_check(; n_samples::Int=5000,
                             n_variants::Int=50,
                             n_simulations::Int=10000,
                             test_type::Symbol=:skat)::Dict{String, Any}
    pvalues = Float64[]

    for _ in 1:n_simulations
        # Simulate null data
        mafs = simulate_mafs(n_variants, :uniform, (0.001, 0.01))
        G = simulate_genotypes(n_samples, mafs)
        y = randn(n_samples)  # Pure noise

        X = ones(n_samples, 1)
        null_model = fit_null_model(y, X)
        w = beta_weights(mafs)

        pval = try
            if test_type == :burden
                burden_test(G, null_model, weights=w).pvalue
            elseif test_type == :skat
                skat(G, null_model, weights=w).pvalue
            elseif test_type == :skat_o
                skat_o(G, null_model, weights=w).pvalue
            else
                1.0
            end
        catch
            NaN
        end

        if !isnan(pval)
            push!(pvalues, pval)
        end
    end

    # Check uniformity
    sorted_p = sort(pvalues)
    n = length(sorted_p)
    expected = [(i - 0.5) / n for i in 1:n]

    # Kolmogorov-Smirnov statistic
    ks_stat = maximum(abs.(sorted_p .- expected))

    # Genomic inflation factor (λ)
    lambda_gc = median(quantile.(Normal(), 1.0 .- pvalues).^2) / quantile(Chisq(1), 0.5)

    # Type I error at various thresholds
    type1_001 = mean(pvalues .< 0.01)
    type1_005 = mean(pvalues .< 0.05)
    type1_010 = mean(pvalues .< 0.10)

    Dict{String, Any}(
        "n_simulations" => n,
        "ks_statistic" => ks_stat,
        "lambda_gc" => lambda_gc,
        "type1_error_001" => type1_001,
        "type1_error_005" => type1_005,
        "type1_error_010" => type1_010,
        "pvalues" => pvalues
    )
end

"""
    power_simulation_grid(; n_range::Vector{Int}=[1000, 2000, 5000, 10000],
                           prop_causal_range::Vector{Float64}=[0.1, 0.2, 0.3],
                           effect_range::Vector{Float64}=[0.1, 0.2, 0.3],
                           n_simulations::Int=500) -> Dict{String, Any}

Power simulation over a grid of parameters.

# Arguments
- `n_range`: Sample sizes to evaluate
- `prop_causal_range`: Proportions of causal variants
- `effect_range`: Effect size parameters
- `n_simulations`: Simulations per parameter combination

# Returns
- Dictionary with power for each parameter combination
"""
function power_simulation_grid(; n_range::Vector{Int}=[1000, 2000, 5000, 10000],
                                 prop_causal_range::Vector{Float64}=[0.1, 0.2, 0.3],
                                 effect_range::Vector{Float64}=[0.1, 0.2, 0.3],
                                 n_simulations::Int=500)::Dict{String, Any}
    results = []

    for n in n_range
        for prop_causal in prop_causal_range
            for effect_sd in effect_range
                params = SimulationParams(
                    n_samples=n,
                    n_variants=50,
                    prop_causal=prop_causal,
                    effect_params=(0.0, effect_sd),
                    n_simulations=n_simulations
                )

                power = power_simulation(params)

                push!(results, Dict(
                    "n_samples" => n,
                    "prop_causal" => prop_causal,
                    "effect_sd" => effect_sd,
                    "power_burden" => power[:burden],
                    "power_skat" => power[:skat],
                    "power_skat_o" => power[:skat_o]
                ))
            end
        end
    end

    Dict{String, Any}(
        "parameters" => Dict(
            "n_range" => n_range,
            "prop_causal_range" => prop_causal_range,
            "effect_range" => effect_range,
            "n_simulations" => n_simulations
        ),
        "results" => results
    )
end

"""
    bootstrap_power(results::Vector{PowerResult}; n_bootstrap::Int=1000) -> Dict{String, Any}

Bootstrap confidence intervals for power estimates.

# Arguments
- `results`: Power results from simulation
- `n_bootstrap`: Number of bootstrap samples

# Returns
- Dictionary with bootstrap CIs
"""
function bootstrap_power(results::Vector{PowerResult}; n_bootstrap::Int=1000)::Dict{String, Any}
    n = length(results)

    if n == 0
        return Dict{String, Any}()
    end

    power_values = [r.power for r in results]

    # Bootstrap
    bootstrap_means = Float64[]
    for _ in 1:n_bootstrap
        sample_idx = sample(1:n, n, replace=true)
        push!(bootstrap_means, mean(power_values[sample_idx]))
    end

    # Confidence intervals
    ci_lower = quantile(bootstrap_means, 0.025)
    ci_upper = quantile(bootstrap_means, 0.975)

    Dict{String, Any}(
        "power_estimate" => mean(power_values),
        "se" => std(bootstrap_means),
        "ci_lower" => ci_lower,
        "ci_upper" => ci_upper,
        "n_simulations" => n
    )
end

