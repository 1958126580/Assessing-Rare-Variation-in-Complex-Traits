# ==============================================================================
# Common Burden Test Utilities
# ==============================================================================
#
# This module provides shared utilities for burden-based rare variant tests
# including collapsing, weighting, and score computation.
#
# Based on: Zeggini & Morris, Chapter 5 - Burden Tests
# Reference: Li & Leal (2008), Madsen & Browning (2009), Morris & Zeggini (2010)
# ==============================================================================

"""
    BurdenMethod

Abstract type for burden test methods.
"""
abstract type BurdenMethod end

"""
    CollapsingScheme

Enumeration of collapsing schemes for creating burden scores.
"""
@enum CollapsingScheme begin
    INDICATOR = 1      # Any carrier vs non-carrier
    COUNT = 2          # Count of rare alleles
    WEIGHTED_COUNT = 3 # Weighted count
    PROPORTION = 4     # Proportion of rare alleles
end

"""
    compute_burden_score(G::Matrix{Float64}; scheme::CollapsingScheme=COUNT,
                          weights::Vector{Float64}=Float64[]) -> Vector{Float64}

Compute burden score from genotype matrix.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `scheme`: Collapsing scheme
- `weights`: Variant weights

# Returns
- Vector of burden scores (one per sample)

# Schemes
- INDICATOR: 1 if carrier of any variant, 0 otherwise
- COUNT: Sum of alternate alleles
- WEIGHTED_COUNT: Weighted sum
- PROPORTION: Sum divided by number of variants
"""
function compute_burden_score(G::Matrix{Float64}; scheme::CollapsingScheme=COUNT,
                               weights::Vector{Float64}=Float64[])::Vector{Float64}
    n, p = size(G)

    # Impute missing with mean
    G_imputed = copy(G)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Apply weights
    W = isempty(weights) ? ones(p) : weights

    if scheme == INDICATOR
        # Any carrier indicator
        weighted_sum = G_imputed * W
        return Float64.(weighted_sum .> 0)
    elseif scheme == COUNT
        # Simple count (weighted)
        return G_imputed * W
    elseif scheme == WEIGHTED_COUNT
        # Explicitly weighted
        return G_imputed * W
    elseif scheme == PROPORTION
        # Proportion of possible variants
        max_possible = 2 * sum(W)
        return (G_imputed * W) / max_possible
    else
        throw(ArgumentError("Unknown collapsing scheme"))
    end
end

"""
    burden_test(G::Matrix{Float64}, null_model::NullModel;
                weights::Vector{Float64}=Float64[],
                scheme::CollapsingScheme=COUNT,
                test_type::Symbol=:score) -> BurdenResult

Run burden test with specified parameters.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `weights`: Variant weights
- `scheme`: Collapsing scheme
- `test_type`: Test type (:score, :wald, :permutation)

# Returns
- `BurdenResult`: Test result with effect size and p-value

# Example
```julia
# Fit null model
null = fit_null_model(phenotype, covariates)

# Run burden test with beta weights
result = burden_test(genotypes, null, weights=beta_weights(mafs))
```
"""
function burden_test(G::Matrix{Float64}, null_model::NullModel;
                      weights::Vector{Float64}=Float64[],
                      scheme::CollapsingScheme=COUNT,
                      test_type::Symbol=:score)::BurdenResult
    # Compute burden score
    burden = compute_burden_score(G, scheme=scheme, weights=weights)

    # Subset to complete cases
    burden_complete = burden[null_model.sample_indices]

    # Adjust for covariates
    X = null_model.X
    n = length(burden_complete)

    # Remove covariate effect from burden
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    burden_adj = P * burden_complete

    # Score test
    residuals = null_model.residuals
    score = burden_adj' * residuals

    # Variance computation
    if null_model.model_type == :linear
        variance = null_model.variance * (burden_adj' * burden_adj)
    else
        variance = burden_adj' * Diagonal(null_model.weights) * burden_adj
    end

    variance = max(variance, 1e-10)

    # Test statistic
    statistic = score^2 / variance
    pvalue = 1 - cdf(Chisq(1), statistic)

    # Effect size (from regression)
    G_sq = burden_adj' * burden_adj
    beta = score / G_sq
    se = sqrt(variance) / G_sq

    # Compute summary statistics
    G_complete = G[null_model.sample_indices, :]
    n_variants = size(G, 2)
    n_carriers = sum(burden_complete .> 0)

    # Effective MAF of burden
    maf_burden = sum(burden_complete) / (2 * n)

    BurdenResult(
        test_name = "Burden",
        region_id = "region",
        statistic = statistic,
        pvalue = pvalue,
        beta = beta,
        se = se,
        n_variants = n_variants,
        n_carriers = n_carriers,
        n_samples = n,
        maf_burden = maf_burden,
        parameters = Dict{String,Any}(
            "scheme" => string(scheme),
            "test_type" => string(test_type),
            "weighted" => !isempty(weights)
        )
    )
end

"""
    weighted_burden_test(G::Matrix{Float64}, null_model::NullModel,
                          variants::Vector{VariantInfo};
                          weight_type::Symbol=:beta,
                          maf_threshold::Float64=0.05) -> BurdenResult

Run burden test with automatic weight computation.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `variants`: Variant information
- `weight_type`: Weight type (:beta, :madsen_browning, :functional, :constant)
- `maf_threshold`: MAF threshold for inclusion

# Returns
- `BurdenResult`: Test result
"""
function weighted_burden_test(G::Matrix{Float64}, null_model::NullModel,
                               variants::Vector{VariantInfo};
                               weight_type::Symbol=:beta,
                               maf_threshold::Float64=0.05)::BurdenResult
    n_samples = size(G, 1)
    n_variants = length(variants)

    # Compute MAFs
    mafs = Float64[]
    for (i, var) in enumerate(variants)
        maf = get_maf(var)
        if isnan(maf)
            # Compute from genotypes
            G_col = G[null_model.sample_indices, i]
            valid = filter(!isnan, G_col)
            maf = isempty(valid) ? 0.0 : sum(valid) / (2 * length(valid))
            maf = min(maf, 1 - maf)
        end
        push!(mafs, maf)
    end

    # Filter by MAF
    keep = mafs .< maf_threshold
    if !any(keep)
        return BurdenResult(
            test_name = "Burden",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_filtered = G[:, keep]
    mafs_filtered = mafs[keep]

    # Compute weights
    weights = if weight_type == :beta
        beta_weights(mafs_filtered)
    elseif weight_type == :madsen_browning
        madsen_browning_weights(mafs_filtered, n_samples)
    elseif weight_type == :functional
        functional_weights(variants[keep])
    else
        constant_weights(sum(keep))
    end

    result = burden_test(G_filtered, null_model, weights=weights)

    # Update result with weight info
    BurdenResult(
        test_name = "WeightedBurden_$(weight_type)",
        region_id = result.region_id,
        statistic = result.statistic,
        pvalue = result.pvalue,
        beta = result.beta,
        se = result.se,
        n_variants = sum(keep),
        n_carriers = result.n_carriers,
        n_samples = result.n_samples,
        maf_burden = result.maf_burden,
        parameters = merge(result.parameters, Dict{String,Any}(
            "weight_type" => string(weight_type),
            "maf_threshold" => maf_threshold
        ))
    )
end

"""
    gene_burden_test(study::CohortData, gene::GeneRegion;
                      weight_type::Symbol=:beta,
                      maf_threshold::Float64=0.05) -> BurdenResult

Run burden test for a specific gene region.

# Arguments
- `study`: Cohort data with genotypes and phenotypes
- `gene`: Gene region to test
- `weight_type`: Weight function type
- `maf_threshold`: MAF threshold

# Returns
- `BurdenResult`: Test result for the gene
"""
function gene_burden_test(study::CohortData, gene::GeneRegion;
                           weight_type::Symbol=:beta,
                           maf_threshold::Float64=0.05)::BurdenResult
    geno = study.genotypes
    pheno = study.phenotype

    # Find variants in gene region
    variant_ids = geno isa GenotypeMatrix ? geno.variant_ids :
                  geno isa DosageMatrix ? geno.variant_ids :
                  geno.variant_ids

    in_gene = Int[]
    for (i, vid) in enumerate(variant_ids)
        # Parse variant ID to get position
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
        return BurdenResult(
            test_name = "GeneBurden",
            region_id = gene.gene_symbol,
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Extract genotypes for gene
    G = if geno isa GenotypeMatrix
        Float64.(geno.data[in_gene, :]')
    elseif geno isa DosageMatrix
        Float64.(geno.data[in_gene, :]')
    else
        to_dense(geno).data[in_gene, :]' |> Float64
    end

    # Fit null model
    y = get_values(pheno)
    X = study.covariates === nothing ? ones(length(y), 1) :
        hcat(ones(length(y)), study.covariates.data)

    null_model = fit_null_model(y, X)

    # Compute MAFs from genotypes
    n_samples = size(G, 1)
    mafs = Float64[]
    for j in 1:size(G, 2)
        col = G[null_model.sample_indices, j]
        valid = filter(!isnan, col)
        maf = isempty(valid) ? 0.0 : sum(valid) / (2 * length(valid))
        push!(mafs, min(maf, 1 - maf))
    end

    # Filter by MAF
    keep = mafs .< maf_threshold
    if !any(keep)
        return BurdenResult(
            test_name = "GeneBurden",
            region_id = gene.gene_symbol,
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_filtered = G[:, keep]
    mafs_filtered = mafs[keep]

    # Compute weights
    weights = if weight_type == :beta
        beta_weights(mafs_filtered)
    elseif weight_type == :madsen_browning
        madsen_browning_weights(mafs_filtered, n_samples)
    else
        constant_weights(sum(keep))
    end

    # Run burden test
    result = burden_test(G_filtered, null_model, weights=weights)

    BurdenResult(
        test_name = "GeneBurden_$(weight_type)",
        region_id = gene.gene_symbol,
        statistic = result.statistic,
        pvalue = result.pvalue,
        beta = result.beta,
        se = result.se,
        n_variants = sum(keep),
        n_carriers = result.n_carriers,
        n_samples = result.n_samples,
        maf_burden = result.maf_burden,
        parameters = Dict{String,Any}(
            "weight_type" => string(weight_type),
            "maf_threshold" => maf_threshold,
            "gene_id" => gene.gene_id
        )
    )
end

# ==============================================================================
# Batch Analysis
# ==============================================================================

"""
    run_burden_analysis(study::CohortData, regions::Vector{GeneRegion};
                         weight_type::Symbol=:beta,
                         maf_threshold::Float64=0.05,
                         show_progress::Bool=true) -> AnalysisResults

Run burden tests for multiple gene regions.

# Arguments
- `study`: Cohort data
- `regions`: Vector of gene regions to test
- `weight_type`: Weight function type
- `maf_threshold`: MAF threshold
- `show_progress`: Show progress meter

# Returns
- `AnalysisResults`: Results for all regions
"""
function run_burden_analysis(study::CohortData, regions::Vector{GeneRegion};
                              weight_type::Symbol=:beta,
                              maf_threshold::Float64=0.05,
                              show_progress::Bool=true)::AnalysisResults
    results = BurdenResult[]

    if show_progress
        @showprogress desc="Running burden tests..." for gene in regions
            result = gene_burden_test(study, gene,
                                      weight_type=weight_type,
                                      maf_threshold=maf_threshold)
            push!(results, result)
        end
    else
        for gene in regions
            result = gene_burden_test(study, gene,
                                      weight_type=weight_type,
                                      maf_threshold=maf_threshold)
            push!(results, result)
        end
    end

    AnalysisResults(
        analysis_name = "Burden_$(weight_type)",
        results = results,
        parameters = Dict{String,Any}(
            "test_type" => "burden",
            "weight_type" => string(weight_type),
            "maf_threshold" => maf_threshold,
            "n_regions" => length(regions)
        )
    )
end
