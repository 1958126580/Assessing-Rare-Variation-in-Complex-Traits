# ==============================================================================
# Adaptive Testing Methods for Rare Variants
# ==============================================================================
#
# Implementation of adaptive methods that adjust to the unknown proportion of
# causal variants and their effect size distributions.
#
# Based on: Zeggini & Morris, Chapter 7-8 - Adaptive and Combined Tests
# ==============================================================================

"""
    AdaptiveMethod

Abstract type for adaptive testing methods.
"""
abstract type AdaptiveMethod end

"""
    AdaptiveBurdenSKAT

Adaptive test that optimizes between burden and SKAT.

# Parameters
- `rho_grid::Vector{Float64}`: Grid of rho values to search
- `method::Symbol`: P-value computation method
"""
struct AdaptiveBurdenSKAT <: AdaptiveMethod
    rho_grid::Vector{Float64}
    method::Symbol

    AdaptiveBurdenSKAT(; rho_grid::Vector{Float64}=[0.0, 0.1, 0.2, 0.5, 0.8, 1.0],
                        method::Symbol=:davies) = new(rho_grid, method)
end

"""
    adaptive_burden_skat(G::Matrix{Float64}, null_model::NullModel;
                          weights::Vector{Float64}=Float64[],
                          rho_grid::Vector{Float64}=Float64[],
                          method::Symbol=:davies) -> SKATResult

Adaptive test that optimizes between burden and SKAT.

Similar to SKAT-O but with adaptive selection of rho based on data characteristics.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `weights`: Variant weights
- `rho_grid`: Grid of rho values
- `method`: P-value method (:davies, :liu, :permutation)

# Returns
- `SKATResult`: Test result with optimal rho

# Method
1. Compute Q(ρ) for each ρ in grid
2. Compute p-value for each Q(ρ)
3. Select ρ with minimum p-value
4. Adjust for multiple testing of ρ values
"""
function adaptive_burden_skat(G::Matrix{Float64}, null_model::NullModel;
                               weights::Vector{Float64}=Float64[],
                               rho_grid::Vector{Float64}=Float64[],
                               method::Symbol=:davies)::SKATResult
    # Use SKAT-O implementation
    result = skat_o(G, null_model; weights=weights, rho_values=rho_grid, method=method)

    # Return as SKATResult with adaptive annotation
    SKATResult(
        test_name = "AdaptiveBurdenSKAT",
        region_id = result.region_id,
        Q_statistic = result.Q_statistic,
        pvalue = result.pvalue,
        rho = result.rho,
        pvalue_burden = result.pvalue_burden,
        pvalue_skat = result.pvalue_skat,
        n_variants = result.n_variants,
        n_samples = result.n_samples,
        kernel = result.kernel,
        method = "adaptive",
        parameters = merge(result.parameters, Dict{String,Any}("adaptive" => true))
    )
end

"""
    AdaptiveWeightTest

Adaptive test that searches over weight specifications.

# Parameters
- `weight_schemes::Vector{Symbol}`: Weight schemes to consider
- `combination_method::Symbol`: Method to combine across weight schemes
"""
struct AdaptiveWeightTest <: AdaptiveMethod
    weight_schemes::Vector{Symbol}
    combination_method::Symbol

    AdaptiveWeightTest(; weight_schemes::Vector{Symbol}=[:uniform, :beta, :madsen_browning],
                        combination_method::Symbol=:acat) = new(weight_schemes, combination_method)
end

"""
    adaptive_weight_test(G::Matrix{Float64}, null_model::NullModel;
                          weight_schemes::Vector{Symbol}=[:uniform, :beta, :madsen_browning],
                          test_type::Symbol=:skat) -> ACATResult

Perform test across multiple weight specifications and combine results.

This approach is useful when the optimal weighting is unknown.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weight_schemes`: Weight specifications to try
- `test_type`: Underlying test (:burden, :skat, :skat_o)

# Returns
- `ACATResult`: Combined result across weight specifications
"""
function adaptive_weight_test(G::Matrix{Float64}, null_model::NullModel;
                               weight_schemes::Vector{Symbol}=[:uniform, :beta, :madsen_browning],
                               test_type::Symbol=:skat)::ACATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute MAFs
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    pvalues = Float64[]
    scheme_names = String[]

    for scheme in weight_schemes
        # Compute weights
        weights = if scheme == :uniform
            ones(n_variants)
        elseif scheme == :beta
            beta_weights(mafs)
        elseif scheme == :madsen_browning
            madsen_browning_weights(mafs)
        elseif scheme == :maf_inverse
            [maf > 0 ? 1.0 / sqrt(maf) : 1.0 for maf in mafs]
        else
            ones(n_variants)
        end

        # Run test
        result = if test_type == :burden
            burden_test(G, null_model, weights=weights)
        elseif test_type == :skat
            skat(G, null_model, weights=weights)
        elseif test_type == :skat_o
            skat_o(G, null_model, weights=weights)
        else
            burden_test(G, null_model, weights=weights)
        end

        if result isa BurdenResult
            pval = result.pvalue
        else
            pval = result.pvalue
        end

        if !isnan(pval) && pval > 0
            push!(pvalues, pval)
            push!(scheme_names, string(scheme))
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "AdaptiveWeight",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine p-values using ACAT (robust to correlation)
    result = acat(pvalues)

    ACATResult(
        test_name = "AdaptiveWeight",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = scheme_names,
        parameters = Dict{String,Any}(
            "test_type" => string(test_type),
            "weight_schemes" => string.(weight_schemes),
            "n_schemes" => length(weight_schemes)
        )
    )
end

"""
    AdaptiveMAFTest

Adaptive test that searches over MAF thresholds.

# Parameters
- `thresholds::Vector{Float64}`: MAF thresholds to test
- `combination_method::Symbol`: Method to combine results
"""
struct AdaptiveMAFTest <: AdaptiveMethod
    thresholds::Vector{Float64}
    combination_method::Symbol

    AdaptiveMAFTest(; thresholds::Vector{Float64}=[0.01, 0.02, 0.03, 0.05],
                     combination_method::Symbol=:acat) = new(thresholds, combination_method)
end

"""
    adaptive_maf_test(G::Matrix{Float64}, null_model::NullModel;
                       thresholds::Vector{Float64}=[0.01, 0.02, 0.03, 0.05],
                       test_type::Symbol=:burden) -> ACATResult

Perform test across multiple MAF thresholds and combine results.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `thresholds`: MAF thresholds to test
- `test_type`: Underlying test type

# Returns
- `ACATResult`: Combined result across MAF thresholds
"""
function adaptive_maf_test(G::Matrix{Float64}, null_model::NullModel;
                            thresholds::Vector{Float64}=[0.01, 0.02, 0.03, 0.05],
                            test_type::Symbol=:burden)::ACATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute MAFs
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    pvalues = Float64[]
    threshold_names = String[]

    for thresh in thresholds
        # Select variants below threshold
        selected = mafs .< thresh

        if !any(selected)
            continue
        end

        # Subset genotypes
        G_sub = G_imputed[:, selected]
        n_sub = sum(selected)

        # Create full matrix with original indices
        G_full = zeros(n_samples, n_sub)
        G_full[null_model.sample_indices, :] = G_sub

        # Run test
        result = if test_type == :burden
            burden_test(G_full, null_model)
        elseif test_type == :skat
            skat(G_full, null_model)
        else
            burden_test(G_full, null_model)
        end

        pval = result isa BurdenResult ? result.pvalue : result.pvalue

        if !isnan(pval) && pval > 0
            push!(pvalues, pval)
            push!(threshold_names, "MAF<$thresh")
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "AdaptiveMAF",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine p-values
    result = acat(pvalues)

    ACATResult(
        test_name = "AdaptiveMAF",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = threshold_names,
        parameters = Dict{String,Any}(
            "test_type" => string(test_type),
            "thresholds" => thresholds,
            "n_thresholds_tested" => length(pvalues)
        )
    )
end

"""
    erec(G::Matrix{Float64}, null_model::NullModel;
         weights::Vector{Float64}=Float64[],
         n_sim::Int=10000) -> ACATResult

EREC: Exhaustive REgion-based Combination test.

Combines multiple tests with emphasis on detecting association when
only a subset of variants are causal.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `n_sim`: Number of simulations for p-value

# Returns
- `ACATResult`: Combined test result

# Method
1. Perform burden test, SKAT, and ACAT-V
2. Combine using ACAT for robustness
"""
function erec(G::Matrix{Float64}, null_model::NullModel;
              weights::Vector{Float64}=Float64[],
              n_sim::Int=10000)::ACATResult
    pvalues = Float64[]
    test_names = String[]

    # Burden test
    burden_result = burden_test(G, null_model, weights=weights)
    if !isnan(burden_result.pvalue) && burden_result.pvalue > 0
        push!(pvalues, burden_result.pvalue)
        push!(test_names, "Burden")
    end

    # SKAT
    skat_result = skat(G, null_model, weights=weights)
    if !isnan(skat_result.pvalue) && skat_result.pvalue > 0
        push!(pvalues, skat_result.pvalue)
        push!(test_names, "SKAT")
    end

    # ACAT-V (single variant combination)
    acat_v_result = acat_v(G, null_model, weights=weights)
    if !isnan(acat_v_result.pvalue) && acat_v_result.pvalue > 0
        push!(pvalues, acat_v_result.pvalue)
        push!(test_names, "ACAT-V")
    end

    # WSS
    wss_result = wss_test(G, null_model)
    if !isnan(wss_result.pvalue) && wss_result.pvalue > 0
        push!(pvalues, wss_result.pvalue)
        push!(test_names, "WSS")
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "EREC",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine using ACAT
    result = acat(pvalues)

    ACATResult(
        test_name = "EREC",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = test_names,
        parameters = Dict{String,Any}("n_tests" => length(pvalues))
    )
end

"""
    data_adaptive_test(G::Matrix{Float64}, null_model::NullModel;
                        n_pilot::Int=0) -> ACATResult

Data-adaptive test that selects the optimal test based on pilot data.

Uses characteristics of the genetic data to choose between burden and
variance-component tests.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `n_pilot`: Number of pilot permutations (0 = use heuristics)

# Returns
- `ACATResult`: Result from adaptively selected test
"""
function data_adaptive_test(G::Matrix{Float64}, null_model::NullModel;
                             n_pilot::Int=0)::ACATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute data characteristics
    # 1. Number of rare variants
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    n_rare = sum(mafs .< 0.01)
    prop_rare = n_rare / n_variants

    # 2. Estimate direction concordance using residuals
    residuals = null_model.residuals
    correlations = Float64[]

    for j in 1:n_variants
        g = G_imputed[:, j]
        if var(g) > 0
            push!(correlations, cor(g, residuals))
        end
    end

    # Check if effects appear unidirectional
    if !isempty(correlations)
        valid_corr = filter(!isnan, correlations)
        prop_positive = isempty(valid_corr) ? 0.5 : mean(valid_corr .> 0)
        direction_consistency = abs(prop_positive - 0.5) * 2  # 0 = mixed, 1 = unidirectional
    else
        direction_consistency = 0.5
    end

    # 3. Sparsity of effects (correlation variance)
    effect_sparsity = isempty(correlations) ? 0.5 : std(abs.(filter(!isnan, correlations)))

    # Decision logic
    # - High direction consistency + many rare variants → burden test
    # - Low direction consistency or sparse effects → SKAT
    # - Uncertain → SKAT-O

    selected_test = if direction_consistency > 0.7 && prop_rare > 0.8
        :burden
    elseif direction_consistency < 0.3 || effect_sparsity > 0.3
        :skat
    else
        :skat_o
    end

    # Run selected test
    result = if selected_test == :burden
        r = burden_test(G, null_model)
        (name="Burden", pvalue=r.pvalue, statistic=r.statistic)
    elseif selected_test == :skat
        r = skat(G, null_model)
        (name="SKAT", pvalue=r.pvalue, statistic=r.Q_statistic)
    else
        r = skat_o(G, null_model)
        (name="SKAT-O", pvalue=r.pvalue, statistic=r.Q_statistic)
    end

    ACATResult(
        test_name = "DataAdaptive",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = [result.pvalue],
        component_weights = [1.0],
        component_names = [result.name],
        parameters = Dict{String,Any}(
            "selected_test" => result.name,
            "direction_consistency" => direction_consistency,
            "prop_rare" => prop_rare,
            "effect_sparsity" => effect_sparsity
        )
    )
end

"""
    step_up_test(G::Matrix{Float64}, null_model::NullModel;
                  alpha::Float64=0.05,
                  max_variants::Int=50) -> ACATResult

Step-up procedure for identifying causal variants.

Iteratively adds variants to a model, testing at each step.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `alpha`: Significance threshold for inclusion
- `max_variants`: Maximum variants to include

# Returns
- `ACATResult`: Combined test result

# Method
1. Test each variant individually
2. Add most significant variant if p < alpha
3. Repeat until no variant meets threshold
"""
function step_up_test(G::Matrix{Float64}, null_model::NullModel;
                       alpha::Float64=0.05,
                       max_variants::Int=50)::ACATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Initialize
    selected = Int[]
    remaining = collect(1:n_variants)
    pvalues = Float64[]

    for step in 1:min(max_variants, n_variants)
        if isempty(remaining)
            break
        end

        # Test each remaining variant
        best_j = 0
        best_pval = 1.0

        for j in remaining
            # Create burden score with selected + candidate
            burden_idx = [selected; j]
            burden = vec(sum(G_imputed[:, burden_idx], dims=2))

            # Score test
            _, _, pval = compute_score_test(burden, null_model)

            if !isnan(pval) && pval < best_pval
                best_pval = pval
                best_j = j
            end
        end

        # Check if best variant meets threshold
        if best_pval < alpha && best_j > 0
            push!(selected, best_j)
            push!(pvalues, best_pval)
            remaining = filter(x -> x != best_j, remaining)
        else
            break
        end
    end

    if isempty(selected)
        # No variants selected, run full burden test
        result = burden_test(G, null_model)
        return ACATResult(
            test_name = "StepUp",
            region_id = "region",
            statistic = result.statistic,
            pvalue = result.pvalue,
            component_pvalues = [result.pvalue],
            component_weights = [1.0],
            component_names = ["FullBurden"],
            parameters = Dict{String,Any}(
                "n_selected" => 0,
                "method" => "full_burden"
            )
        )
    end

    # Final test with selected variants
    G_selected = G_imputed[:, selected]
    burden = vec(sum(G_selected, dims=2))
    _, _, final_pval = compute_score_test(burden, null_model)

    ACATResult(
        test_name = "StepUp",
        region_id = "region",
        statistic = -log10(final_pval),
        pvalue = final_pval,
        component_pvalues = pvalues,
        component_weights = fill(1.0 / length(selected), length(selected)),
        component_names = ["var_$j" for j in selected],
        parameters = Dict{String,Any}(
            "n_selected" => length(selected),
            "selected_variants" => selected,
            "alpha" => alpha
        )
    )
end

"""
    backward_elimination_test(G::Matrix{Float64}, null_model::NullModel;
                               alpha::Float64=0.05) -> ACATResult

Backward elimination procedure for variable selection.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `alpha`: Threshold for retention

# Returns
- `ACATResult`: Combined test result
"""
function backward_elimination_test(G::Matrix{Float64}, null_model::NullModel;
                                    alpha::Float64=0.05)::ACATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Start with all variants
    selected = collect(1:n_variants)
    pvalues = Float64[]

    while length(selected) > 1
        # Find least significant variant
        worst_j = 0
        worst_pval = 0.0

        for j in selected
            # Test model without variant j
            remaining = filter(x -> x != j, selected)
            burden = vec(sum(G_imputed[:, remaining], dims=2))
            _, _, pval = compute_score_test(burden, null_model)

            # If removing j doesn't hurt significance, j is least important
            if !isnan(pval) && pval > worst_pval
                worst_pval = pval
                worst_j = j
            end
        end

        # Remove if not significant
        if worst_pval > alpha && worst_j > 0
            selected = filter(x -> x != worst_j, selected)
            push!(pvalues, worst_pval)
        else
            break
        end
    end

    # Final test
    G_selected = G_imputed[:, selected]
    burden = vec(sum(G_selected, dims=2))
    _, _, final_pval = compute_score_test(burden, null_model)

    ACATResult(
        test_name = "BackwardElim",
        region_id = "region",
        statistic = -log10(final_pval),
        pvalue = final_pval,
        component_pvalues = pvalues,
        component_weights = fill(1.0 / length(selected), length(selected)),
        component_names = ["var_$j" for j in selected],
        parameters = Dict{String,Any}(
            "n_retained" => length(selected),
            "n_removed" => n_variants - length(selected),
            "retained_variants" => selected,
            "alpha" => alpha
        )
    )
end

"""
    run_adaptive_analysis(study::CohortData, regions::Vector{GeneRegion};
                           method::Symbol=:skat_o,
                           show_progress::Bool=true) -> AnalysisResults

Run adaptive analysis for multiple regions.

# Arguments
- `study`: Cohort data
- `regions`: Gene regions to analyze
- `method`: Adaptive method (:skat_o, :data_adaptive, :erec)
- `show_progress`: Show progress bar

# Returns
- `AnalysisResults`: Analysis results
"""
function run_adaptive_analysis(study::CohortData, regions::Vector{GeneRegion};
                                method::Symbol=:skat_o,
                                show_progress::Bool=true)::AnalysisResults
    results = ACATResult[]

    process_region = function(gene::GeneRegion)
        geno = study.genotypes
        pheno = study.phenotype

        # Find variants in gene
        variant_ids = geno isa GenotypeMatrix ? geno.variant_ids :
                      geno isa DosageMatrix ? geno.variant_ids :
                      geno.variant_ids

        in_gene = Int[]
        for (i, vid) in enumerate(variant_ids)
            parts = split(vid, ':')
            if length(parts) >= 2
                chr = parts[1]
                pos = tryparse(Int64, parts[2])

                if pos !== nothing && chr == gene.chromosome &&
                   gene.start_pos <= pos <= gene.end_pos
                    push!(in_gene, i)
                end
            end
        end

        if isempty(in_gene)
            return ACATResult(
                test_name = string(method),
                region_id = gene.gene_symbol,
                statistic = NaN,
                pvalue = NaN,
                component_pvalues = Float64[]
            )
        end

        # Extract genotypes
        G = if geno isa GenotypeMatrix
            Float64.(geno.data[in_gene, :]')
        elseif geno isa DosageMatrix
            Float64.(geno.data[in_gene, :]')
        else
            Float64.(to_dense(geno).data[in_gene, :]')
        end

        # Fit null model
        y = get_values(pheno)
        X = study.covariates === nothing ? ones(length(y), 1) :
            hcat(ones(length(y)), study.covariates.data)

        null_model = fit_null_model(y, X)

        # Run adaptive test
        result = if method == :skat_o
            r = skat_o(G, null_model)
            ACATResult(
                test_name = "SKAT-O",
                region_id = gene.gene_symbol,
                statistic = r.Q_statistic,
                pvalue = r.pvalue,
                component_pvalues = [r.pvalue_burden, r.pvalue_skat],
                component_weights = [r.rho, 1 - r.rho],
                component_names = ["Burden", "SKAT"],
                parameters = Dict{String,Any}("optimal_rho" => r.rho)
            )
        elseif method == :data_adaptive
            r = data_adaptive_test(G, null_model)
            ACATResult(
                test_name = "DataAdaptive",
                region_id = gene.gene_symbol,
                statistic = r.statistic,
                pvalue = r.pvalue,
                component_pvalues = r.component_pvalues,
                component_weights = r.component_weights,
                component_names = r.component_names,
                parameters = r.parameters
            )
        elseif method == :erec
            r = erec(G, null_model)
            ACATResult(
                test_name = "EREC",
                region_id = gene.gene_symbol,
                statistic = r.statistic,
                pvalue = r.pvalue,
                component_pvalues = r.component_pvalues,
                component_weights = r.component_weights,
                component_names = r.component_names,
                parameters = r.parameters
            )
        else
            # Default to ACAT-O
            r = acat_o(G, null_model)
            ACATResult(
                test_name = "ACAT-O",
                region_id = gene.gene_symbol,
                statistic = r.statistic,
                pvalue = r.pvalue,
                component_pvalues = r.component_pvalues,
                component_weights = r.component_weights,
                component_names = r.component_names,
                parameters = r.parameters
            )
        end

        return result
    end

    if show_progress
        @showprogress desc="Running adaptive analysis..." for gene in regions
            result = process_region(gene)
            push!(results, result)
        end
    else
        for gene in regions
            result = process_region(gene)
            push!(results, result)
        end
    end

    AnalysisResults(
        analysis_name = "Adaptive_$(method)",
        results = results,
        parameters = Dict{String,Any}(
            "method" => string(method),
            "n_regions" => length(regions)
        )
    )
end

