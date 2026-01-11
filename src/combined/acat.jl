# ==============================================================================
# ACAT (Aggregated Cauchy Association Test)
# ==============================================================================
#
# Implementation of ACAT for combining p-values from multiple rare variant tests.
# ACAT is robust to correlation between tests and does not require knowing
# the correlation structure.
#
# Reference: Liu Y et al. (2019). ACAT: A Fast and Powerful P Value Combination
# Method for Rare-Variant Analysis in Sequencing Studies.
#
# Based on: Zeggini & Morris, Chapter 8 - Combined Tests
# ==============================================================================

"""
    ACATMethod

ACAT method structure.

# Parameters
- `weights::Vector{Float64}`: Weights for p-value combination
- `truncate_threshold::Float64`: Threshold for truncating extreme p-values
"""
struct ACATMethod
    weights::Vector{Float64}
    truncate_threshold::Float64

    ACATMethod(; weights::Vector{Float64}=Float64[],
               truncate_threshold::Float64=1e-15) = new(weights, truncate_threshold)
end

"""
    acat(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[]) -> ACATResult

Perform ACAT (Aggregated Cauchy Association Test) p-value combination.

ACAT transforms p-values to Cauchy random variables, takes a weighted sum,
and transforms back to a p-value. It is robust to correlation between tests.

# Arguments
- `pvalues`: Vector of p-values to combine
- `weights`: Optional weights (default: equal weights)

# Returns
- `ACATResult`: Combined test result

# Method
Given p-values p₁, ..., pₖ and weights w₁, ..., wₖ:
1. Transform each p to Cauchy: T_j = tan((0.5 - p_j) * π)
2. Compute weighted sum: T = Σ(w_j * T_j)
3. Transform back: p_combined = 0.5 - arctan(T) / π

# Example
```julia
# Combine p-values from burden and SKAT tests
pvals = [0.05, 0.001, 0.1]
result = acat(pvals)
```

# References
- Liu Y, Chen S, Li Z, Morrison AC, Boerwinkle E, Lin X. (2019). ACAT:
  A Fast and Powerful P Value Combination Method for Rare-Variant Analysis
  in Sequencing Studies. Am J Hum Genet. 104(3):410-421.
"""
function acat(pvalues::Vector{Float64}; weights::Vector{Float64}=Float64[])::ACATResult
    n = length(pvalues)

    if n == 0
        return ACATResult(
            test_name = "ACAT",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Handle edge cases
    if any(p -> p <= 0, pvalues)
        return ACATResult(
            test_name = "ACAT",
            region_id = "combined",
            statistic = Inf,
            pvalue = 0.0,
            component_pvalues = pvalues
        )
    end

    if all(p -> p >= 1, pvalues)
        return ACATResult(
            test_name = "ACAT",
            region_id = "combined",
            statistic = -Inf,
            pvalue = 1.0,
            component_pvalues = pvalues
        )
    end

    # Normalize weights
    w = if isempty(weights)
        fill(1.0 / n, n)
    else
        weights ./ sum(weights)
    end

    # Truncate extreme p-values for numerical stability
    p_trunc = clamp.(pvalues, 1e-15, 1 - 1e-15)

    # Transform to Cauchy statistics
    cauchy_stats = [tan((0.5 - p) * π) for p in p_trunc]

    # Weighted sum
    T = sum(w .* cauchy_stats)

    # Transform back to p-value
    p_combined = 0.5 - atan(T) / π

    ACATResult(
        test_name = "ACAT",
        region_id = "combined",
        statistic = T,
        pvalue = clamp(p_combined, 0.0, 1.0),
        component_pvalues = pvalues,
        component_weights = w,
        component_names = ["test_$i" for i in 1:n],
        parameters = Dict{String,Any}()
    )
end

"""
    acat_v(G::Matrix{Float64}, null_model::NullModel;
           weights::Vector{Float64}=Float64[],
           maf_threshold::Float64=0.05) -> ACATResult

ACAT-V: ACAT for combining single-variant p-values.

Tests each variant individually and combines using ACAT.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `maf_threshold`: MAF threshold for inclusion

# Returns
- `ACATResult`: Combined result
"""
function acat_v(G::Matrix{Float64}, null_model::NullModel;
                weights::Vector{Float64}=Float64[],
                maf_threshold::Float64=0.05)::ACATResult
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

    # Compute single-variant p-values
    pvalues = Float64[]
    var_names = String[]

    for j in 1:n_variants
        g = G_imputed[:, j]

        # Compute MAF
        maf = sum(g) / (2 * n)
        maf = min(maf, 1 - maf)

        # Skip common variants
        if maf >= maf_threshold || maf == 0
            continue
        end

        # Score test
        _, _, pval = compute_score_test(g, null_model)

        if !isnan(pval) && pval > 0
            push!(pvalues, pval)
            push!(var_names, "var_$j")
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "ACAT-V",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # ACAT combination
    result = acat(pvalues, weights=isempty(weights) ? Float64[] : weights[1:length(pvalues)])

    ACATResult(
        test_name = "ACAT-V",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = var_names,
        parameters = Dict{String,Any}(
            "n_variants_tested" => length(pvalues),
            "maf_threshold" => maf_threshold
        )
    )
end

"""
    acat_o(G::Matrix{Float64}, null_model::NullModel;
           weights::Vector{Float64}=Float64[],
           include_burden::Bool=true,
           include_skat::Bool=true,
           include_acat_v::Bool=true) -> ACATResult

ACAT-O: Omnibus ACAT combining burden, SKAT, and variant-level tests.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `include_burden`: Include burden test
- `include_skat`: Include SKAT
- `include_acat_v`: Include ACAT-V

# Returns
- `ACATResult`: Combined omnibus result
"""
function acat_o(G::Matrix{Float64}, null_model::NullModel;
                weights::Vector{Float64}=Float64[],
                include_burden::Bool=true,
                include_skat::Bool=true,
                include_acat_v::Bool=true)::ACATResult
    pvalues = Float64[]
    test_names = String[]

    # Burden test
    if include_burden
        burden_result = burden_test(G, null_model, weights=weights)
        if !isnan(burden_result.pvalue) && burden_result.pvalue > 0
            push!(pvalues, burden_result.pvalue)
            push!(test_names, "Burden")
        end
    end

    # SKAT
    if include_skat
        skat_result = skat(G, null_model, weights=weights)
        if !isnan(skat_result.pvalue) && skat_result.pvalue > 0
            push!(pvalues, skat_result.pvalue)
            push!(test_names, "SKAT")
        end
    end

    # ACAT-V
    if include_acat_v
        acat_v_result = acat_v(G, null_model, weights=weights)
        if !isnan(acat_v_result.pvalue) && acat_v_result.pvalue > 0
            push!(pvalues, acat_v_result.pvalue)
            push!(test_names, "ACAT-V")
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "ACAT-O",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # ACAT combination
    result = acat(pvalues)

    ACATResult(
        test_name = "ACAT-O",
        region_id = "region",
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = pvalues,
        component_weights = result.component_weights,
        component_names = test_names,
        parameters = Dict{String,Any}(
            "include_burden" => include_burden,
            "include_skat" => include_skat,
            "include_acat_v" => include_acat_v
        )
    )
end

"""
    gene_acat_o(study::CohortData, gene::GeneRegion;
                weight_type::Symbol=:beta) -> ACATResult

Run ACAT-O for a specific gene.
"""
function gene_acat_o(study::CohortData, gene::GeneRegion;
                      weight_type::Symbol=:beta)::ACATResult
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
            test_name = "ACAT-O",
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

    # Compute weights
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    G_imputed = copy(G_complete)
    for j in 1:size(G_imputed, 2)
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    mafs = Float64[]
    for j in 1:size(G_imputed, 2)
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    weights = if weight_type == :beta
        beta_weights(mafs)
    else
        ones(length(mafs))
    end

    # Run ACAT-O
    result = acat_o(G, null_model, weights=weights)

    ACATResult(
        test_name = "ACAT-O",
        region_id = gene.gene_symbol,
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = result.component_pvalues,
        component_weights = result.component_weights,
        component_names = result.component_names,
        parameters = merge(result.parameters, Dict{String,Any}(
            "gene_id" => gene.gene_id,
            "weight_type" => string(weight_type)
        ))
    )
end

"""
    run_acat_o_analysis(study::CohortData, regions::Vector{GeneRegion};
                         weight_type::Symbol=:beta,
                         show_progress::Bool=true) -> AnalysisResults

Run ACAT-O for multiple regions.
"""
function run_acat_o_analysis(study::CohortData, regions::Vector{GeneRegion};
                              weight_type::Symbol=:beta,
                              show_progress::Bool=true)::AnalysisResults
    results = ACATResult[]

    if show_progress
        @showprogress desc="Running ACAT-O..." for gene in regions
            result = gene_acat_o(study, gene, weight_type=weight_type)
            push!(results, result)
        end
    else
        for gene in regions
            result = gene_acat_o(study, gene, weight_type=weight_type)
            push!(results, result)
        end
    end

    AnalysisResults(
        analysis_name = "ACAT-O_$(weight_type)",
        results = results,
        parameters = Dict{String,Any}(
            "test_type" => "ACAT-O",
            "weight_type" => string(weight_type),
            "n_regions" => length(regions)
        )
    )
end
