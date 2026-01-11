# ==============================================================================
# SKAT (Sequence Kernel Association Test)
# ==============================================================================
#
# Implementation of SKAT for rare variant association testing.
# SKAT uses a variance-component framework to test for association
# while allowing different variants to have different effect directions.
#
# Reference: Wu MC et al. (2011). Rare-variant association testing for
# sequencing data with the sequence kernel association test.
#
# Based on: Zeggini & Morris, Chapter 7 - Variance Component Tests
# ==============================================================================

"""
    SKATMethod

SKAT method structure.

# Parameters
- `kernel::KernelType`: Kernel function (default: LinearKernel)
- `weights::Symbol`: Weight scheme (:beta, :constant, :madsen_browning)
- `method::Symbol`: P-value method (:davies, :liu, :permutation)
"""
struct SKATMethod
    kernel::KernelType
    weights::Symbol
    method::Symbol

    SKATMethod(; kernel::KernelType=LinearKernel(),
               weights::Symbol=:beta,
               method::Symbol=:davies) = new(kernel, weights, method)
end

"""
    skat(G::Matrix{Float64}, null_model::NullModel;
         weights::Vector{Float64}=Float64[],
         kernel::KernelType=LinearKernel(),
         method::Symbol=:davies,
         n_perm::Int=10000) -> SKATResult

Perform SKAT (Sequence Kernel Association Test).

SKAT tests H₀: τ = 0 in the model:
  y = Xβ + h(G) + ε
where h(G) ~ N(0, τK) and K is the kernel matrix.

The Q statistic is: Q = (y - μ̂)' K (y - μ̂)
where μ̂ are fitted values from the null model.

Under H₀, Q follows a mixture of chi-squared distributions.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `weights`: Variant weights (default: beta weights from MAF)
- `kernel`: Kernel function
- `method`: P-value computation method
  - `:davies`: Davies' exact method (recommended)
  - `:liu`: Liu et al. moment-matching
  - `:saddlepoint`: Saddlepoint approximation
  - `:permutation`: Permutation test
- `n_perm`: Number of permutations (if method=:permutation)

# Returns
- `SKATResult`: Test result

# Example
```julia
# Fit null model
null = fit_null_model(phenotype, covariates)

# Run SKAT with beta weights
weights = beta_weights(mafs)
result = skat(genotypes, null, weights=weights)
```

# References
- Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X. (2011). Rare-variant
  association testing for sequencing data with the sequence kernel
  association test. Am J Hum Genet. 89(1):82-93.
"""
function skat(G::Matrix{Float64}, null_model::NullModel;
              weights::Vector{Float64}=Float64[],
              kernel::KernelType=LinearKernel(),
              method::Symbol=:davies,
              n_perm::Int=10000)::SKATResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    if n_variants == 0
        return SKATResult(
            test_name = "SKAT",
            region_id = "region",
            Q_statistic = NaN,
            pvalue = NaN,
            n_variants = 0,
            n_samples = n
        )
    end

    # Impute missing with mean
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute weights if not provided
    if isempty(weights)
        mafs = Float64[]
        for j in 1:n_variants
            maf = sum(G_imputed[:, j]) / (2 * n)
            push!(mafs, min(maf, 1 - maf))
        end
        weights = beta_weights(mafs)
    end

    # Weighted genotype matrix
    W = Diagonal(sqrt.(weights))
    GW = G_imputed * W

    # Compute kernel matrix
    K = compute_kernel(G_imputed, kernel, weights=weights)

    # Get residuals and projection
    residuals = null_model.residuals
    X = null_model.X

    # Q statistic = r' K r for linear model
    # For logistic: Q = r' K r where r = y - p
    Q = residuals' * K * residuals

    # Compute eigenvalues for p-value
    eigenvalues = if null_model.model_type == :linear
        # Linear model: eigenvalues of P * K * P / σ² / 2
        # where P = I - X(X'X)^(-1)X'
        P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
        K_adj = P * K * P
        λ = kernel_eigenvalues(K_adj / 2)
        λ ./ null_model.variance
    else
        # Logistic model: eigenvalues of W^(1/2) P K P W^(1/2)
        W_sqrt = Diagonal(sqrt.(null_model.weights))
        W_mat = Diagonal(null_model.weights)
        XtWX_inv = pinv(X' * W_mat * X)
        P = Matrix{Float64}(I, n, n) - X * XtWX_inv * X' * W_mat

        K_adj = W_sqrt * P * K * P' * W_sqrt / 2
        kernel_eigenvalues(K_adj)
    end

    # Compute p-value
    pvalue = if method == :permutation
        skat_permutation_pvalue(Q, G_imputed, null_model, weights=weights, n_perm=n_perm)
    else
        weighted_chisq_pvalue(Q, eigenvalues, method=method)
    end

    # Handle numerical issues
    if isnan(pvalue) || pvalue < 0 || pvalue > 1
        # Fall back to Liu's method
        pvalue = liu_pvalue(Q, eigenvalues)
    end

    SKATResult(
        test_name = "SKAT",
        region_id = "region",
        Q_statistic = Q,
        pvalue = pvalue,
        rho = NaN,
        pvalue_burden = NaN,
        pvalue_skat = pvalue,
        n_variants = n_variants,
        n_samples = n,
        kernel = string(typeof(kernel)),
        method = string(method),
        eigenvalues = eigenvalues,
        parameters = Dict{String,Any}()
    )
end

"""
    skat_common_rare(G::Matrix{Float64}, null_model::NullModel;
                      maf_threshold::Float64=0.01,
                      weights_rare::Vector{Float64}=Float64[],
                      weights_common::Vector{Float64}=Float64[]) -> SKATResult

SKAT-CR: SKAT for common and rare variants with separate variance components.

Tests H₀: τ_rare = τ_common = 0

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `maf_threshold`: MAF cutoff between rare and common
- `weights_rare`: Weights for rare variants
- `weights_common`: Weights for common variants

# Returns
- `SKATResult`: Combined test result
"""
function skat_common_rare(G::Matrix{Float64}, null_model::NullModel;
                           maf_threshold::Float64=0.01,
                           weights_rare::Vector{Float64}=Float64[],
                           weights_common::Vector{Float64}=Float64[])::SKATResult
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

    # Split by MAF
    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)
    common_idx = findall(m -> m >= maf_threshold, mafs)

    n_rare = length(rare_idx)
    n_common = length(common_idx)

    # Get residuals
    residuals = null_model.residuals
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'

    # Compute Q statistics for each component
    all_eigenvalues = Float64[]

    Q_rare = 0.0
    if n_rare > 0
        G_rare = G_imputed[:, rare_idx]
        w_rare = isempty(weights_rare) ? beta_weights(mafs[rare_idx]) : weights_rare

        K_rare = linear_kernel(G_rare, weights=w_rare)
        Q_rare = residuals' * K_rare * residuals

        K_rare_adj = P * K_rare * P / 2
        λ_rare = kernel_eigenvalues(K_rare_adj) ./ null_model.variance
        append!(all_eigenvalues, λ_rare)
    end

    Q_common = 0.0
    if n_common > 0
        G_common = G_imputed[:, common_idx]
        w_common = isempty(weights_common) ? ones(n_common) : weights_common

        K_common = linear_kernel(G_common, weights=w_common)
        Q_common = residuals' * K_common * residuals

        K_common_adj = P * K_common * P / 2
        λ_common = kernel_eigenvalues(K_common_adj) ./ null_model.variance
        append!(all_eigenvalues, λ_common)
    end

    Q_total = Q_rare + Q_common

    # Combined p-value
    if isempty(all_eigenvalues)
        pvalue = NaN
    else
        pvalue = weighted_chisq_pvalue(Q_total, all_eigenvalues)
    end

    SKATResult(
        test_name = "SKAT-CR",
        region_id = "region",
        Q_statistic = Q_total,
        pvalue = pvalue,
        rho = NaN,
        pvalue_burden = NaN,
        pvalue_skat = pvalue,
        n_variants = n_rare + n_common,
        n_samples = n,
        kernel = "linear_weighted",
        method = "davies",
        eigenvalues = all_eigenvalues,
        parameters = Dict{String,Any}(
            "n_rare" => n_rare,
            "n_common" => n_common,
            "maf_threshold" => maf_threshold,
            "Q_rare" => Q_rare,
            "Q_common" => Q_common
        )
    )
end

"""
    skat_permutation(G::Matrix{Float64}, null_model::NullModel,
                      Q_observed::Float64;
                      weights::Vector{Float64}=Float64[],
                      n_perm::Int=10000) -> Float64

Compute SKAT p-value via permutation testing.
"""
function skat_permutation(G::Matrix{Float64}, null_model::NullModel,
                           Q_observed::Float64;
                           weights::Vector{Float64}=Float64[],
                           n_perm::Int=10000)::Float64
    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n, p = size(G_complete)

    # Impute and weight
    G_imputed = copy(G_complete)
    for j in 1:p
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    W = isempty(weights) ? ones(p) : weights
    GW = G_imputed .* sqrt.(W)'

    # Compute kernel once
    K = GW * GW'

    # Permutation
    residuals = null_model.residuals
    n_extreme = 0

    for _ in 1:n_perm
        r_perm = shuffle(residuals)
        Q_perm = r_perm' * K * r_perm

        if Q_perm >= Q_observed
            n_extreme += 1
        end
    end

    return (n_extreme + 1) / (n_perm + 1)
end

"""
    gene_skat(study::CohortData, gene::GeneRegion;
              weight_type::Symbol=:beta,
              method::Symbol=:davies) -> SKATResult

Run SKAT for a specific gene.
"""
function gene_skat(study::CohortData, gene::GeneRegion;
                    weight_type::Symbol=:beta,
                    method::Symbol=:davies)::SKATResult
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
        return SKATResult(
            test_name = "SKAT",
            region_id = gene.gene_symbol,
            Q_statistic = NaN,
            pvalue = NaN,
            n_variants = 0,
            n_samples = 0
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

    # Compute MAFs and weights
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
    elseif weight_type == :madsen_browning
        madsen_browning_weights(mafs, n)
    else
        ones(length(mafs))
    end

    # Run SKAT
    result = skat(G, null_model, weights=weights, method=method)

    SKATResult(
        test_name = "SKAT",
        region_id = gene.gene_symbol,
        Q_statistic = result.Q_statistic,
        pvalue = result.pvalue,
        rho = result.rho,
        pvalue_burden = result.pvalue_burden,
        pvalue_skat = result.pvalue_skat,
        n_variants = length(in_gene),
        n_samples = n,
        kernel = result.kernel,
        method = result.method,
        eigenvalues = result.eigenvalues,
        parameters = Dict{String,Any}(
            "gene_id" => gene.gene_id,
            "weight_type" => string(weight_type)
        )
    )
end

"""
    run_skat_analysis(study::CohortData, regions::Vector{GeneRegion};
                       weight_type::Symbol=:beta,
                       method::Symbol=:davies,
                       show_progress::Bool=true) -> AnalysisResults

Run SKAT for multiple regions.
"""
function run_skat_analysis(study::CohortData, regions::Vector{GeneRegion};
                            weight_type::Symbol=:beta,
                            method::Symbol=:davies,
                            show_progress::Bool=true)::AnalysisResults
    results = SKATResult[]

    if show_progress
        @showprogress desc="Running SKAT..." for gene in regions
            result = gene_skat(study, gene, weight_type=weight_type, method=method)
            push!(results, result)
        end
    else
        for gene in regions
            result = gene_skat(study, gene, weight_type=weight_type, method=method)
            push!(results, result)
        end
    end

    AnalysisResults(
        analysis_name = "SKAT_$(weight_type)",
        results = results,
        parameters = Dict{String,Any}(
            "test_type" => "SKAT",
            "weight_type" => string(weight_type),
            "method" => string(method),
            "n_regions" => length(regions)
        )
    )
end
