# ==============================================================================
# WSS (Weighted Sum Statistic) - Madsen & Browning Method
# ==============================================================================
#
# Implementation of the Weighted Sum Statistic for rare variant association.
# WSS up-weights rare variants based on allele frequency.
#
# Reference: Madsen BE, Browning SR (2009). A groupwise association test for
# rare mutations using a weighted sum statistic.
#
# Based on: Zeggini & Morris, Chapter 5
# ==============================================================================

"""
    WSSMethod

Weighted Sum Statistic (Madsen-Browning) method structure.

WSS weights each variant by the inverse of the estimated standard deviation
of the allele count, up-weighting rarer variants.

# Parameters
- `use_controls_only::Bool`: Use control frequencies for weights (original method)
- `permutations::Int`: Number of permutations for p-value (default: 0 = asymptotic)
"""
struct WSSMethod <: BurdenMethod
    use_controls_only::Bool
    permutations::Int

    WSSMethod(; use_controls_only::Bool=true, permutations::Int=0) =
        new(use_controls_only, permutations)
end

"""
    wss_test(G::Matrix{Float64}, null_model::NullModel;
             use_permutation::Bool=false,
             n_perm::Int=10000,
             mafs::Vector{Float64}=Float64[]) -> BurdenResult

Perform Weighted Sum Statistic (WSS) test.

WSS assigns weights based on the inverse of estimated allele frequency
standard deviation: w_j = 1 / sqrt(q_j * (1 - q_j) * n)

where q_j is the estimated MAF and n is sample size.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `use_permutation`: Whether to use permutation for p-value
- `n_perm`: Number of permutations
- `mafs`: Pre-computed MAFs

# Returns
- `BurdenResult`: Test result

# Method
1. Compute weights from MAF estimates
2. Calculate weighted sum per individual
3. Rank individuals by weighted sum
4. Test association with phenotype

# Example
```julia
null = fit_null_model(phenotype, covariates)
result = wss_test(genotypes, null)
```

# References
- Madsen BE, Browning SR. (2009). A groupwise association test for rare
  mutations using a weighted sum statistic. PLoS Genet. 5(2):e1000384.
"""
function wss_test(G::Matrix{Float64}, null_model::NullModel;
                   use_permutation::Bool=false,
                   n_perm::Int=10000,
                   mafs::Vector{Float64}=Float64[])::BurdenResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing with column mean
    G_imputed = copy(G_complete)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute MAFs and weights
    if isempty(mafs)
        mafs = Float64[]
        for j in 1:n_variants
            maf = sum(G_imputed[:, j]) / (2 * n)
            push!(mafs, min(maf, 1 - maf))
        end
    end

    # Madsen-Browning weights
    weights = Float64[]
    for maf in mafs
        if maf > 0 && maf < 0.5
            # Weight = 1 / sqrt(q * (1-q) * n)
            w = 1.0 / sqrt(maf * (1 - maf) * n)
            push!(weights, w)
        else
            push!(weights, 0.0)
        end
    end

    # Keep only variants with positive weights
    valid_vars = weights .> 0
    if !any(valid_vars)
        return BurdenResult(
            test_name = "WSS",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_valid = G_imputed[:, valid_vars]
    w_valid = weights[valid_vars]

    # Weighted sum score
    weighted_scores = G_valid * w_valid

    # Rank-based statistic (original WSS uses ranks)
    # Rank individuals by weighted score
    ranks = ordinalrank(weighted_scores)

    # Adjust for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'

    # Use weighted scores (continuous version) for score test
    scores_adj = P * weighted_scores

    residuals = null_model.residuals
    score = scores_adj' * residuals

    # Variance
    if null_model.model_type == :linear
        variance = null_model.variance * (scores_adj' * scores_adj)
    else
        variance = scores_adj' * Diagonal(null_model.weights) * scores_adj
    end

    variance = max(variance, 1e-10)

    if use_permutation
        # Permutation p-value
        statistic = score^2 / variance
        n_extreme = 0

        for _ in 1:n_perm
            r_perm = shuffle(residuals)
            score_perm = scores_adj' * r_perm
            stat_perm = score_perm^2 / variance

            if stat_perm >= statistic
                n_extreme += 1
            end
        end

        pvalue = (n_extreme + 1) / (n_perm + 1)
    else
        # Asymptotic p-value
        statistic = score^2 / variance
        pvalue = 1 - cdf(Chisq(1), statistic)
    end

    # Effect size
    G_sq = scores_adj' * scores_adj
    beta = score / G_sq
    se = sqrt(variance) / G_sq

    # Count carriers
    n_carriers = sum(any(G_valid .> 0, dims=2))

    BurdenResult(
        test_name = "WSS",
        region_id = "region",
        statistic = statistic,
        pvalue = pvalue,
        beta = beta,
        se = se,
        n_variants = sum(valid_vars),
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = sum(weighted_scores) / (2 * n * sum(w_valid)),
        parameters = Dict{String,Any}(
            "use_permutation" => use_permutation,
            "n_perm" => use_permutation ? n_perm : 0
        )
    )
end

"""
    wss_test_case_control(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                          n_perm::Int=10000) -> BurdenResult

Original WSS test for case-control design using control-based weights.

# Arguments
- `G`: Genotype matrix
- `phenotype`: Binary phenotype (case/control)
- `n_perm`: Number of permutations

# Method (Original Madsen-Browning)
1. Estimate MAFs using controls only
2. Compute weights from control MAFs
3. Sum weighted genotypes per individual
4. Rank individuals by sum
5. Sum ranks in cases
6. Test using permutation

# Returns
- `BurdenResult`: Test result
"""
function wss_test_case_control(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                                n_perm::Int=10000)::BurdenResult
    n_samples, n_variants = size(G)

    # Identify cases and controls
    case_idx = findall(phenotype.values .== 1)
    control_idx = findall(phenotype.values .== 0)

    n_cases = length(case_idx)
    n_controls = length(control_idx)

    if n_cases == 0 || n_controls == 0
        return BurdenResult(
            test_name = "WSS_Original",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Impute missing
    G_imputed = copy(G)
    for j in 1:n_variants
        col = G_imputed[:, j]
        valid = filter(!isnan, col)
        μ = isempty(valid) ? 0.0 : mean(valid)
        G_imputed[isnan.(col), j] .= μ
    end

    # Compute weights from CONTROL frequencies (original method)
    G_controls = G_imputed[control_idx, :]
    weights = Float64[]

    for j in 1:n_variants
        # MAF in controls
        maf = sum(G_controls[:, j]) / (2 * n_controls)
        maf = min(maf, 1 - maf)

        if maf > 0 && maf < 0.5
            # Include +1 in denominator for pseudocount
            w = 1.0 / sqrt((n_controls + 1) * maf * (1 - maf))
            push!(weights, w)
        else
            push!(weights, 0.0)
        end
    end

    # Filter to variants with positive weights
    valid_vars = weights .> 0
    if !any(valid_vars)
        return BurdenResult(
            test_name = "WSS_Original",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_valid = G_imputed[:, valid_vars]
    w_valid = weights[valid_vars]

    # Weighted sum per individual
    weighted_sums = G_valid * w_valid

    # Rank individuals
    ranks = Float64.(ordinalrank(weighted_sums))

    # Test statistic: sum of ranks in cases
    observed_stat = sum(ranks[case_idx])

    # Permutation test
    n_extreme = 0
    case_size = n_cases

    for _ in 1:n_perm
        # Random permutation of case/control labels
        perm_idx = randperm(n_samples)
        perm_cases = perm_idx[1:case_size]

        stat_perm = sum(ranks[perm_cases])

        if stat_perm >= observed_stat
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    # Standardized statistic
    # Under null, sum of case ranks ~ N(n_cases * (n+1)/2, n_cases * n_controls * (n+1) / 12)
    expected = n_cases * (n_samples + 1) / 2
    var_stat = n_cases * n_controls * (n_samples + 1) / 12
    z_stat = (observed_stat - expected) / sqrt(var_stat)

    n_carriers = sum(any(G_valid .> 0, dims=2))

    BurdenResult(
        test_name = "WSS_Original",
        region_id = "region",
        statistic = z_stat^2,
        pvalue = pvalue,
        beta = NaN,
        se = NaN,
        n_variants = sum(valid_vars),
        n_carriers = Int(n_carriers),
        n_samples = n_samples,
        maf_burden = NaN,
        parameters = Dict{String,Any}(
            "n_cases" => n_cases,
            "n_controls" => n_controls,
            "n_perm" => n_perm,
            "rank_sum_cases" => observed_stat,
            "z_statistic" => z_stat
        )
    )
end

"""
    region_wss_test(study::CohortData, region::GenomicRegion;
                     use_permutation::Bool=false,
                     n_perm::Int=10000) -> BurdenResult

Run WSS test for a genomic region.
"""
function region_wss_test(study::CohortData, region::GenomicRegion;
                          use_permutation::Bool=false,
                          n_perm::Int=10000)::BurdenResult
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
            test_name = "WSS",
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

    # Fit null model or use case-control method
    if pheno isa BinaryPhenotype
        result = wss_test_case_control(G, pheno, n_perm=n_perm)
    else
        y = get_values(pheno)
        X = study.covariates === nothing ? ones(length(y), 1) :
            hcat(ones(length(y)), study.covariates.data)

        null_model = fit_null_model(y, X)
        result = wss_test(G, null_model, use_permutation=use_permutation, n_perm=n_perm)
    end

    BurdenResult(
        test_name = result.test_name,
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

# Helper function for ranking
function ordinalrank(x::Vector{Float64})::Vector{Int}
    n = length(x)
    perm = sortperm(x)
    ranks = zeros(Int, n)
    for (i, p) in enumerate(perm)
        ranks[p] = i
    end
    return ranks
end
