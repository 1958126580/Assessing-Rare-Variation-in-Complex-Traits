# ==============================================================================
# CMC (Combined Multivariate and Collapsing) Method
# ==============================================================================
#
# Implementation of the CMC method for rare variant association testing.
# CMC combines collapsed rare variants with individually tested common variants.
#
# Reference: Li B, Leal SM (2008). Methods for detecting associations with
# rare variants for common diseases: application to analysis of sequence data.
#
# Based on: Zeggini & Morris, Chapter 5
# ==============================================================================

"""
    CMCMethod

CMC (Combined Multivariate and Collapsing) method structure.

CMC stratifies variants by MAF:
- Rare variants (MAF < threshold) are collapsed into a single super-variant
- Common variants (MAF >= threshold) are tested individually
- A multivariate test combines all effects

# Parameters
- `maf_threshold::Float64`: MAF threshold separating rare from common (default: 0.01)
- `collapse_common::Bool`: Whether to also collapse common variants (default: false)
"""
struct CMCMethod <: BurdenMethod
    maf_threshold::Float64
    collapse_common::Bool

    CMCMethod(; maf_threshold::Float64=0.01, collapse_common::Bool=false) =
        new(maf_threshold, collapse_common)
end

"""
    cmc_test(G::Matrix{Float64}, null_model::NullModel;
             maf_threshold::Float64=0.01,
             mafs::Vector{Float64}=Float64[],
             test_common::Bool=true) -> BurdenResult

Perform CMC (Combined Multivariate and Collapsing) test.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `maf_threshold`: MAF threshold separating rare from common variants
- `mafs`: Pre-computed MAFs (optional)
- `test_common`: Whether to include common variants in test (default: true)

# Returns
- `BurdenResult`: Test result

# Method
1. Stratify variants by MAF (rare vs common)
2. Collapse rare variants into indicator (any carrier)
3. Include common variants individually
4. Perform multivariate score test

# Example
```julia
# Fit null model
null = fit_null_model(phenotype, covariates)

# Run CMC test
result = cmc_test(genotypes, null, maf_threshold=0.01)
```

# References
- Li B, Leal SM. (2008). Methods for detecting associations with rare
  variants for common diseases: application to analysis of sequence data.
  Am J Hum Genet. 83(3):311-321.
"""
function cmc_test(G::Matrix{Float64}, null_model::NullModel;
                   maf_threshold::Float64=0.01,
                   mafs::Vector{Float64}=Float64[],
                   test_common::Bool=true)::BurdenResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Compute MAFs if not provided
    if isempty(mafs)
        mafs = Float64[]
        for j in 1:n_variants
            col = G_complete[:, j]
            valid = filter(!isnan, col)
            maf = isempty(valid) ? 0.0 : sum(valid) / (2 * length(valid))
            push!(mafs, min(maf, 1 - maf))
        end
    end

    # Stratify by MAF
    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)
    common_idx = test_common ? findall(m -> m >= maf_threshold, mafs) : Int[]

    n_rare = length(rare_idx)
    n_common = length(common_idx)

    if n_rare == 0 && n_common == 0
        return BurdenResult(
            test_name = "CMC",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Build combined genotype matrix for multivariate test
    G_combined = Matrix{Float64}(undef, n, 0)

    # Collapsed rare variants (indicator)
    n_carriers = 0
    if n_rare > 0
        G_rare = G_complete[:, rare_idx]
        G_rare_imputed = copy(G_rare)
        G_rare_imputed[isnan.(G_rare_imputed)] .= 0.0

        # Collapse to indicator
        collapsed_rare = Float64.(vec(any(G_rare_imputed .> 0, dims=2)))
        n_carriers = sum(collapsed_rare .> 0)

        G_combined = hcat(G_combined, collapsed_rare)
    end

    # Common variants (individual)
    if n_common > 0
        G_common = G_complete[:, common_idx]

        # Impute missing with mean
        for j in 1:n_common
            col = G_common[:, j]
            valid = filter(!isnan, col)
            μ = isempty(valid) ? 0.0 : mean(valid)
            G_common[isnan.(col), j] .= μ
        end

        G_combined = hcat(G_combined, G_common)
    end

    n_tests = size(G_combined, 2)

    if n_tests == 0
        return BurdenResult(
            test_name = "CMC",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = n_rare + n_common
        )
    end

    # Adjust for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    G_adj = P * G_combined

    # Multivariate score test
    residuals = null_model.residuals
    scores = G_adj' * residuals

    # Score covariance
    if null_model.model_type == :linear
        score_cov = null_model.variance * (G_adj' * G_adj)
    else
        W = Diagonal(null_model.weights)
        score_cov = G_adj' * W * G_adj
    end

    # Regularize covariance matrix
    score_cov = (score_cov + score_cov') / 2
    score_cov += 1e-6 * I * tr(score_cov) / n_tests

    # Multivariate test statistic
    score_cov_inv = pinv(score_cov)
    statistic = scores' * score_cov_inv * scores
    statistic = max(0.0, statistic)

    # P-value from chi-squared with df = number of tests
    pvalue = 1 - cdf(Chisq(n_tests), statistic)

    # Effect size for collapsed rare variants
    if n_rare > 0
        beta = scores[1] / (G_adj[:, 1]' * G_adj[:, 1])
        se = sqrt(score_cov[1, 1]) / (G_adj[:, 1]' * G_adj[:, 1])
    else
        beta = NaN
        se = NaN
    end

    BurdenResult(
        test_name = "CMC",
        region_id = "region",
        statistic = statistic,
        pvalue = pvalue,
        beta = beta,
        se = se,
        n_variants = n_rare + n_common,
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = n_carriers / (2 * n),
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "n_rare" => n_rare,
            "n_common" => n_common,
            "test_common" => test_common,
            "df" => n_tests
        )
    )
end

"""
    cmc_test_maf_strata(G::Matrix{Float64}, null_model::NullModel;
                        maf_cuts::Vector{Float64}=[0.01, 0.05],
                        mafs::Vector{Float64}=Float64[]) -> BurdenResult

CMC test with multiple MAF strata.

Variants are grouped into multiple strata based on MAF cutoffs,
with each stratum collapsed separately.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `maf_cuts`: Vector of MAF cutoffs defining strata
- `mafs`: Pre-computed MAFs

# Returns
- `BurdenResult`: Test result
"""
function cmc_test_maf_strata(G::Matrix{Float64}, null_model::NullModel;
                              maf_cuts::Vector{Float64}=[0.01, 0.05],
                              mafs::Vector{Float64}=Float64[])::BurdenResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Compute MAFs if not provided
    if isempty(mafs)
        mafs = Float64[]
        for j in 1:n_variants
            col = G_complete[:, j]
            valid = filter(!isnan, col)
            maf = isempty(valid) ? 0.0 : sum(valid) / (2 * length(valid))
            push!(mafs, min(maf, 1 - maf))
        end
    end

    # Sort MAF cutoffs
    cuts = sort(unique([0.0; maf_cuts; 0.5]))

    # Create collapsed variables for each stratum
    collapsed_strata = Matrix{Float64}(undef, n, 0)
    n_per_stratum = Int[]

    for i in 1:(length(cuts)-1)
        lower = cuts[i]
        upper = cuts[i+1]

        stratum_idx = findall(m -> lower <= m < upper, mafs)

        if !isempty(stratum_idx)
            G_stratum = G_complete[:, stratum_idx]
            G_stratum[isnan.(G_stratum)] .= 0.0

            # Collapse stratum
            collapsed = Float64.(vec(any(G_stratum .> 0, dims=2)))
            collapsed_strata = hcat(collapsed_strata, collapsed)
            push!(n_per_stratum, length(stratum_idx))
        end
    end

    n_strata = size(collapsed_strata, 2)

    if n_strata == 0
        return BurdenResult(
            test_name = "CMC_Strata",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Adjust for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    G_adj = P * collapsed_strata

    # Multivariate score test
    residuals = null_model.residuals
    scores = G_adj' * residuals

    # Score covariance
    if null_model.model_type == :linear
        score_cov = null_model.variance * (G_adj' * G_adj)
    else
        W = Diagonal(null_model.weights)
        score_cov = G_adj' * W * G_adj
    end

    # Regularize
    score_cov = (score_cov + score_cov') / 2
    score_cov += 1e-6 * I * tr(score_cov) / n_strata

    # Test statistic
    score_cov_inv = pinv(score_cov)
    statistic = scores' * score_cov_inv * scores
    statistic = max(0.0, statistic)

    pvalue = 1 - cdf(Chisq(n_strata), statistic)

    # Total carriers
    n_carriers = sum(any(collapsed_strata .> 0, dims=2))

    BurdenResult(
        test_name = "CMC_Strata",
        region_id = "region",
        statistic = statistic,
        pvalue = pvalue,
        beta = NaN,
        se = NaN,
        n_variants = sum(n_per_stratum),
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = n_carriers / (2 * n),
        parameters = Dict{String,Any}(
            "maf_cuts" => maf_cuts,
            "n_strata" => n_strata,
            "n_per_stratum" => n_per_stratum,
            "df" => n_strata
        )
    )
end

"""
    region_cmc_test(study::CohortData, region::GenomicRegion;
                     maf_threshold::Float64=0.01,
                     test_common::Bool=true) -> BurdenResult

Run CMC test for a genomic region.
"""
function region_cmc_test(study::CohortData, region::GenomicRegion;
                          maf_threshold::Float64=0.01,
                          test_common::Bool=true)::BurdenResult
    geno = study.genotypes
    pheno = study.phenotype

    # Find variants in region
    variant_ids = geno isa GenotypeMatrix ? geno.variant_ids :
                  geno isa DosageMatrix ? geno.variant_ids :
                  geno.variant_ids

    in_region = Int[]
    for (i, vid) in enumerate(variant_ids)
        parts = split(vid, ':')
        if length(parts) >= 2
            chr = parts[1]
            pos = tryparse(Int64, parts[2])

            if pos !== nothing && chr == region.chromosome &&
               region.start_pos <= pos <= region.end_pos
                push!(in_region, i)
            end
        end
    end

    if isempty(in_region)
        return BurdenResult(
            test_name = "CMC",
            region_id = region.id,
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Extract genotypes
    G = if geno isa GenotypeMatrix
        Float64.(geno.data[in_region, :]')
    elseif geno isa DosageMatrix
        Float64.(geno.data[in_region, :]')
    else
        Float64.(to_dense(geno).data[in_region, :]')
    end

    # Fit null model
    y = get_values(pheno)
    X = study.covariates === nothing ? ones(length(y), 1) :
        hcat(ones(length(y)), study.covariates.data)

    null_model = fit_null_model(y, X)

    # Run CMC
    result = cmc_test(G, null_model, maf_threshold=maf_threshold, test_common=test_common)

    BurdenResult(
        test_name = "CMC",
        region_id = region.id,
        statistic = result.statistic,
        pvalue = result.pvalue,
        beta = result.beta,
        se = result.se,
        n_variants = result.n_variants,
        n_carriers = result.n_carriers,
        n_samples = result.n_samples,
        maf_burden = result.maf_burden,
        parameters = result.parameters
    )
end
