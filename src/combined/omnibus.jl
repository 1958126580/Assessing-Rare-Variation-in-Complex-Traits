# ==============================================================================
# Omnibus Testing Methods for Rare Variants
# ==============================================================================
#
# Implementation of omnibus tests that combine multiple test strategies
# to provide robust power across different genetic architectures.
#
# Based on: Zeggini & Morris, Chapter 8 - Combined Tests
# ==============================================================================

"""
    OmnibusTest

Abstract type for omnibus testing methods.
"""
abstract type OmnibusTest end

"""
    StandardOmnibus

Standard omnibus test combining burden, SKAT, and ACAT-V.

# Parameters
- `include_burden::Bool`: Include burden test
- `include_skat::Bool`: Include SKAT
- `include_acat_v::Bool`: Include ACAT-V
- `combination_method::Symbol`: Method for combining p-values
"""
struct StandardOmnibus <: OmnibusTest
    include_burden::Bool
    include_skat::Bool
    include_acat_v::Bool
    combination_method::Symbol

    StandardOmnibus(; include_burden::Bool=true,
                     include_skat::Bool=true,
                     include_acat_v::Bool=true,
                     combination_method::Symbol=:acat) =
        new(include_burden, include_skat, include_acat_v, combination_method)
end

"""
    omnibus_test(G::Matrix{Float64}, null_model::NullModel;
                  weights::Vector{Float64}=Float64[],
                  tests::Vector{Symbol}=[:burden, :skat, :skat_o, :acat_v],
                  combination::Symbol=:acat) -> ACATResult

Comprehensive omnibus test combining multiple rare variant tests.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `weights`: Variant weights
- `tests`: Which tests to include
- `combination`: Method for combining p-values

# Returns
- `ACATResult`: Combined omnibus result

# Example
```julia
null = fit_null_model(phenotype, covariates)
result = omnibus_test(genotypes, null)

# Custom test selection
result = omnibus_test(genotypes, null, tests=[:burden, :skat])
```
"""
function omnibus_test(G::Matrix{Float64}, null_model::NullModel;
                       weights::Vector{Float64}=Float64[],
                       tests::Vector{Symbol}=[:burden, :skat, :skat_o, :acat_v],
                       combination::Symbol=:acat)::ACATResult
    pvalues = Float64[]
    test_names = String[]
    all_results = Dict{String,Any}()

    # Run each requested test
    for test in tests
        try
            result = if test == :burden
                burden_test(G, null_model, weights=weights)
            elseif test == :wss
                wss_test(G, null_model)
            elseif test == :cast
                cast_test(G, null_model)
            elseif test == :cmc
                cmc_test(G, null_model)
            elseif test == :skat
                skat(G, null_model, weights=weights)
            elseif test == :skat_o
                skat_o(G, null_model, weights=weights)
            elseif test == :acat_v
                acat_v(G, null_model, weights=weights)
            else
                continue
            end

            pval = result isa BurdenResult ? result.pvalue : result.pvalue

            if !isnan(pval) && pval > 0
                push!(pvalues, pval)
                push!(test_names, string(test))
                all_results[string(test)] = pval
            end
        catch e
            # Skip tests that fail
            @debug "Test $test failed: $e"
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "Omnibus",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine p-values
    combined = combine_pvalues(pvalues, method=combination)

    ACATResult(
        test_name = "Omnibus",
        region_id = "region",
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        component_pvalues = pvalues,
        component_weights = combined.component_weights,
        component_names = test_names,
        parameters = Dict{String,Any}(
            "tests_included" => test_names,
            "combination_method" => string(combination),
            "individual_pvalues" => all_results
        )
    )
end

"""
    multi_kernel_omnibus(G::Matrix{Float64}, null_model::NullModel;
                          weights::Vector{Float64}=Float64[],
                          kernels::Vector{Symbol}=[:linear, :ibs, :quadratic]) -> ACATResult

Omnibus test across multiple kernel types.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `kernels`: Kernel types to include

# Returns
- `ACATResult`: Combined result across kernels
"""
function multi_kernel_omnibus(G::Matrix{Float64}, null_model::NullModel;
                               weights::Vector{Float64}=Float64[],
                               kernels::Vector{Symbol}=[:linear, :ibs, :quadratic])::ACATResult
    pvalues = Float64[]
    kernel_names = String[]

    for kernel_type in kernels
        try
            result = skat(G, null_model, weights=weights, kernel=kernel_type)

            if !isnan(result.pvalue) && result.pvalue > 0
                push!(pvalues, result.pvalue)
                push!(kernel_names, string(kernel_type))
            end
        catch e
            @debug "Kernel $kernel_type failed: $e"
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "MultiKernel",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine using ACAT
    combined = acat(pvalues)

    ACATResult(
        test_name = "MultiKernel",
        region_id = "region",
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        component_pvalues = pvalues,
        component_weights = combined.component_weights,
        component_names = kernel_names,
        parameters = Dict{String,Any}(
            "kernels" => kernel_names,
            "n_kernels" => length(pvalues)
        )
    )
end

"""
    multi_weight_omnibus(G::Matrix{Float64}, null_model::NullModel;
                          weight_schemes::Vector{Symbol}=[:uniform, :beta, :madsen_browning],
                          test_type::Symbol=:skat) -> ACATResult

Omnibus test across multiple weight specifications.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weight_schemes`: Weight types to include
- `test_type`: Underlying test type

# Returns
- `ACATResult`: Combined result across weight schemes
"""
function multi_weight_omnibus(G::Matrix{Float64}, null_model::NullModel;
                               weight_schemes::Vector{Symbol}=[:uniform, :beta, :madsen_browning],
                               test_type::Symbol=:skat)::ACATResult
    # Delegate to adaptive_weight_test
    adaptive_weight_test(G, null_model, weight_schemes=weight_schemes, test_type=test_type)
end

"""
    comprehensive_omnibus(G::Matrix{Float64}, null_model::NullModel;
                           weights::Vector{Float64}=Float64[]) -> ACATResult

Most comprehensive omnibus test including all available methods.

Combines burden tests, SKAT variants, combined tests, and adaptive methods.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights

# Returns
- `ACATResult`: Combined comprehensive result
"""
function comprehensive_omnibus(G::Matrix{Float64}, null_model::NullModel;
                                weights::Vector{Float64}=Float64[])::ACATResult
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

    # Compute MAFs for weights
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    # Determine weights
    w = isempty(weights) ? beta_weights(mafs) : weights

    pvalues = Float64[]
    test_names = String[]
    all_results = Dict{String,Float64}()

    # 1. Burden tests
    tests_to_run = [
        (:burden, () -> burden_test(G, null_model, weights=w)),
        (:wss, () -> wss_test(G, null_model)),
    ]

    # 2. SKAT variants
    push!(tests_to_run, (:skat, () -> skat(G, null_model, weights=w)))
    push!(tests_to_run, (:skat_o, () -> skat_o(G, null_model, weights=w)))

    # 3. ACAT variants
    push!(tests_to_run, (:acat_v, () -> acat_v(G, null_model, weights=w)))

    # Run all tests
    for (name, test_fn) in tests_to_run
        try
            result = test_fn()
            pval = result isa BurdenResult ? result.pvalue : result.pvalue

            if !isnan(pval) && pval > 0
                push!(pvalues, pval)
                push!(test_names, string(name))
                all_results[string(name)] = pval
            end
        catch e
            @debug "Test $name failed: $e"
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "Comprehensive",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine using ACAT (robust to correlation)
    combined = acat(pvalues)

    ACATResult(
        test_name = "Comprehensive",
        region_id = "region",
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        component_pvalues = pvalues,
        component_weights = combined.component_weights,
        component_names = test_names,
        parameters = Dict{String,Any}(
            "n_tests" => length(pvalues),
            "tests_included" => test_names,
            "individual_pvalues" => all_results
        )
    )
end

"""
    rvas_omnibus(G::Matrix{Float64}, null_model::NullModel;
                  weights::Vector{Float64}=Float64[],
                  maf_threshold::Float64=0.05) -> ACATResult

RVAS (Rare Variant Association Study) omnibus test.

Specialized omnibus for rare variant studies, combining tests optimized
for rare variants.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights
- `maf_threshold`: MAF threshold for rare variants

# Returns
- `ACATResult`: Combined result
"""
function rvas_omnibus(G::Matrix{Float64}, null_model::NullModel;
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

    # Compute MAFs
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_imputed[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    # Filter to rare variants
    rare_idx = mafs .< maf_threshold

    if !any(rare_idx)
        return ACATResult(
            test_name = "RVAS",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[],
            parameters = Dict{String,Any}("error" => "No rare variants found")
        )
    end

    # Extract rare variant genotypes
    G_rare = G[:, rare_idx]
    rare_mafs = mafs[rare_idx]

    # Compute weights for rare variants
    w = isempty(weights) ? beta_weights(rare_mafs) : weights[rare_idx]

    pvalues = Float64[]
    test_names = String[]

    # Run rare variant tests
    # 1. Burden with beta weights
    try
        result = burden_test(G_rare, null_model, weights=w)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(test_names, "Burden_beta")
        end
    catch end

    # 2. WSS (designed for rare variants)
    try
        result = wss_test(G_rare, null_model)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(test_names, "WSS")
        end
    catch end

    # 3. SKAT with beta weights
    try
        result = skat(G_rare, null_model, weights=w)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(test_names, "SKAT_beta")
        end
    catch end

    # 4. SKAT-O
    try
        result = skat_o(G_rare, null_model, weights=w)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(test_names, "SKAT-O")
        end
    catch end

    # 5. ACAT-V for individual rare variants
    try
        result = acat_v(G_rare, null_model, weights=w, maf_threshold=maf_threshold)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(test_names, "ACAT-V")
        end
    catch end

    if isempty(pvalues)
        return ACATResult(
            test_name = "RVAS",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine using ACAT
    combined = acat(pvalues)

    ACATResult(
        test_name = "RVAS",
        region_id = "region",
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        component_pvalues = pvalues,
        component_weights = combined.component_weights,
        component_names = test_names,
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "n_rare_variants" => sum(rare_idx),
            "n_total_variants" => n_variants
        )
    )
end

"""
    gene_omnibus(study::CohortData, gene::GeneRegion;
                  test_type::Symbol=:comprehensive) -> ACATResult

Run omnibus test for a gene.

# Arguments
- `study`: Cohort data
- `gene`: Gene region
- `test_type`: Type of omnibus (:standard, :comprehensive, :rvas)

# Returns
- `ACATResult`: Omnibus result for the gene
"""
function gene_omnibus(study::CohortData, gene::GeneRegion;
                       test_type::Symbol=:comprehensive)::ACATResult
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
            test_name = "Omnibus",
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

    # Run omnibus
    result = if test_type == :standard
        omnibus_test(G, null_model)
    elseif test_type == :comprehensive
        comprehensive_omnibus(G, null_model)
    elseif test_type == :rvas
        rvas_omnibus(G, null_model)
    else
        comprehensive_omnibus(G, null_model)
    end

    ACATResult(
        test_name = result.test_name,
        region_id = gene.gene_symbol,
        statistic = result.statistic,
        pvalue = result.pvalue,
        component_pvalues = result.component_pvalues,
        component_weights = result.component_weights,
        component_names = result.component_names,
        parameters = merge(result.parameters, Dict{String,Any}(
            "gene_id" => gene.gene_id
        ))
    )
end

"""
    run_omnibus_analysis(study::CohortData, regions::Vector{GeneRegion};
                          test_type::Symbol=:comprehensive,
                          show_progress::Bool=true) -> AnalysisResults

Run omnibus analysis for multiple regions.

# Arguments
- `study`: Cohort data
- `regions`: Regions to analyze
- `test_type`: Omnibus type
- `show_progress`: Show progress bar

# Returns
- `AnalysisResults`: Analysis results
"""
function run_omnibus_analysis(study::CohortData, regions::Vector{GeneRegion};
                               test_type::Symbol=:comprehensive,
                               show_progress::Bool=true)::AnalysisResults
    results = ACATResult[]

    if show_progress
        @showprogress desc="Running omnibus analysis..." for gene in regions
            result = gene_omnibus(study, gene, test_type=test_type)
            push!(results, result)
        end
    else
        for gene in regions
            result = gene_omnibus(study, gene, test_type=test_type)
            push!(results, result)
        end
    end

    AnalysisResults(
        analysis_name = "Omnibus_$(test_type)",
        results = results,
        parameters = Dict{String,Any}(
            "test_type" => string(test_type),
            "n_regions" => length(regions)
        )
    )
end

"""
    compare_omnibus_methods(G::Matrix{Float64}, null_model::NullModel;
                             weights::Vector{Float64}=Float64[]) -> Dict{String,ACATResult}

Compare different omnibus methods on the same data.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `weights`: Variant weights

# Returns
- `Dict{String,ACATResult}`: Results from each omnibus method
"""
function compare_omnibus_methods(G::Matrix{Float64}, null_model::NullModel;
                                  weights::Vector{Float64}=Float64[])::Dict{String,ACATResult}
    results = Dict{String,ACATResult}()

    # Standard omnibus
    try
        results["standard"] = omnibus_test(G, null_model, weights=weights)
    catch end

    # Comprehensive omnibus
    try
        results["comprehensive"] = comprehensive_omnibus(G, null_model, weights=weights)
    catch end

    # RVAS omnibus
    try
        results["rvas"] = rvas_omnibus(G, null_model, weights=weights)
    catch end

    # Multi-kernel omnibus
    try
        results["multi_kernel"] = multi_kernel_omnibus(G, null_model, weights=weights)
    catch end

    # Multi-weight omnibus
    try
        results["multi_weight"] = multi_weight_omnibus(G, null_model)
    catch end

    # ACAT-O
    try
        results["acat_o"] = acat_o(G, null_model, weights=weights)
    catch end

    return results
end

"""
    meta_omnibus(study_results::Vector{ACATResult}) -> ACATResult

Meta-analysis combining omnibus results across multiple studies.

# Arguments
- `study_results`: Omnibus results from different studies

# Returns
- `ACATResult`: Combined meta-analysis result
"""
function meta_omnibus(study_results::Vector{ACATResult})::ACATResult
    pvalues = Float64[]
    study_names = String[]

    for (i, result) in enumerate(study_results)
        if !isnan(result.pvalue) && result.pvalue > 0
            push!(pvalues, result.pvalue)
            push!(study_names, result.region_id == "region" ? "Study_$i" : result.region_id)
        end
    end

    if isempty(pvalues)
        return ACATResult(
            test_name = "MetaOmnibus",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            component_pvalues = Float64[]
        )
    end

    # Combine using ACAT (robust to heterogeneity)
    combined = acat(pvalues)

    ACATResult(
        test_name = "MetaOmnibus",
        region_id = "combined",
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        component_pvalues = pvalues,
        component_weights = combined.component_weights,
        component_names = study_names,
        parameters = Dict{String,Any}(
            "n_studies" => length(pvalues)
        )
    )
end

