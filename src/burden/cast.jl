# ==============================================================================
# CAST (Cohort Allelic Sums Test)
# ==============================================================================
#
# Implementation of the CAST test for rare variant association testing.
# CAST collapses rare variants into a single indicator variable.
#
# Reference: Morgenthaler & Thilly (2007). A strategy to discover genes that
# carry multi-allelic or mono-allelic risk for common diseases.
#
# Based on: Zeggini & Morris, Chapter 5
# ==============================================================================

"""
    CASTMethod

CAST (Cohort Allelic Sums Test) method structure.

CAST creates a binary indicator: 1 if an individual carries any rare variant,
0 otherwise. This is then tested for association with the phenotype.

# Parameters
- `maf_threshold::Float64`: MAF threshold for rare variants (default: 0.01)
"""
struct CASTMethod <: BurdenMethod
    maf_threshold::Float64

    CASTMethod(; maf_threshold::Float64=0.01) = new(maf_threshold)
end

"""
    cast_test(G::Matrix{Float64}, null_model::NullModel;
              maf_threshold::Float64=0.01,
              mafs::Vector{Float64}=Float64[]) -> BurdenResult

Perform CAST (Cohort Allelic Sums Test).

CAST collapses rare variants into a binary indicator:
- 1: Individual carries at least one rare variant
- 0: Individual does not carry any rare variant

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `maf_threshold`: MAF threshold for defining rare variants
- `mafs`: Pre-computed MAFs (optional, computed from G if not provided)

# Returns
- `BurdenResult`: Test result

# Method
1. Filter variants with MAF < threshold
2. Create binary carrier indicator
3. Test association using score test

# Example
```julia
# Fit null model
null = fit_null_model(bmi, covariates)

# Run CAST test
result = cast_test(genotypes, null, maf_threshold=0.01)
```

# References
- Morgenthaler S, Thilly WG. (2007). A strategy to discover genes that
  carry multi-allelic or mono-allelic risk for common diseases.
  J Comput Biol. 14(4):446-451.
"""
function cast_test(G::Matrix{Float64}, null_model::NullModel;
                    maf_threshold::Float64=0.01,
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

    # Filter to rare variants
    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)

    if isempty(rare_idx)
        return BurdenResult(
            test_name = "CAST",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            beta = NaN,
            se = NaN,
            n_variants = 0,
            n_carriers = 0,
            n_samples = n,
            maf_burden = NaN,
            parameters = Dict{String,Any}("maf_threshold" => maf_threshold)
        )
    end

    G_rare = G_complete[:, rare_idx]
    n_rare = length(rare_idx)

    # Impute missing with 0 (assume non-carrier if missing)
    G_imputed = copy(G_rare)
    G_imputed[isnan.(G_imputed)] .= 0.0

    # CAST: Binary carrier indicator
    # 1 if individual carries any rare variant, 0 otherwise
    carrier_indicator = Float64.(vec(any(G_imputed .> 0, dims=2)))

    n_carriers = sum(carrier_indicator .> 0)

    # Edge case: no carriers or all carriers
    if n_carriers == 0 || n_carriers == n
        return BurdenResult(
            test_name = "CAST",
            region_id = "region",
            statistic = 0.0,
            pvalue = 1.0,
            beta = 0.0,
            se = NaN,
            n_variants = n_rare,
            n_carriers = Int(n_carriers),
            n_samples = n,
            maf_burden = n_carriers / n,
            parameters = Dict{String,Any}("maf_threshold" => maf_threshold)
        )
    end

    # Adjust for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    indicator_adj = P * carrier_indicator

    # Score test
    residuals = null_model.residuals
    score = indicator_adj' * residuals

    # Variance
    if null_model.model_type == :linear
        variance = null_model.variance * (indicator_adj' * indicator_adj)
    else
        variance = indicator_adj' * Diagonal(null_model.weights) * indicator_adj
    end

    variance = max(variance, 1e-10)

    # Test statistic (chi-squared with 1 df)
    statistic = score^2 / variance
    pvalue = 1 - cdf(Chisq(1), statistic)

    # Effect size
    G_sq = indicator_adj' * indicator_adj
    beta = score / G_sq
    se = sqrt(variance) / G_sq

    # Carrier frequency (pseudo-MAF)
    carrier_freq = n_carriers / n

    BurdenResult(
        test_name = "CAST",
        region_id = "region",
        statistic = statistic,
        pvalue = pvalue,
        beta = beta,
        se = se,
        n_variants = n_rare,
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = carrier_freq / 2,  # Approximate MAF
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "carrier_frequency" => carrier_freq
        )
    )
end

"""
    cast_test_binary(cases::BitVector, controls::BitVector,
                      G_cases::Matrix{Float64}, G_controls::Matrix{Float64};
                      maf_threshold::Float64=0.01) -> BurdenResult

CAST test using case-control comparison directly.

This is the original CAST formulation using Fisher's exact test.

# Arguments
- `cases`: Indicator for case samples
- `controls`: Indicator for control samples
- `G_cases`: Genotype matrix for cases
- `G_controls`: Genotype matrix for controls
- `maf_threshold`: MAF threshold for rare variants

# Returns
- `BurdenResult`: Test result with odds ratio
"""
function cast_test_binary(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                           maf_threshold::Float64=0.01)::BurdenResult
    n_samples, n_variants = size(G)

    # Identify cases and controls
    case_idx = findall(phenotype.values .== 1)
    control_idx = findall(phenotype.values .== 0)

    n_cases = length(case_idx)
    n_controls = length(control_idx)

    if n_cases == 0 || n_controls == 0
        return BurdenResult(
            test_name = "CAST_Fisher",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Compute combined MAFs
    mafs = Float64[]
    for j in 1:n_variants
        col = vcat(G[case_idx, j], G[control_idx, j])
        valid = filter(!isnan, col)
        maf = isempty(valid) ? 0.0 : sum(valid) / (2 * length(valid))
        push!(mafs, min(maf, 1 - maf))
    end

    # Filter to rare variants
    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)

    if isempty(rare_idx)
        return BurdenResult(
            test_name = "CAST_Fisher",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Create carrier indicators
    G_cases = G[case_idx, rare_idx]
    G_controls = G[control_idx, rare_idx]

    # Impute missing with 0
    G_cases[isnan.(G_cases)] .= 0.0
    G_controls[isnan.(G_controls)] .= 0.0

    carriers_cases = sum(any(G_cases .> 0, dims=2))
    carriers_controls = sum(any(G_controls .> 0, dims=2))

    # 2x2 contingency table
    # [carriers_cases, non_carriers_cases; carriers_controls, non_carriers_controls]
    a = carriers_cases
    b = n_cases - carriers_cases
    c = carriers_controls
    d = n_controls - carriers_controls

    # Fisher's exact test
    fisher = FisherExactTest(Int(a), Int(b), Int(c), Int(d))
    pvalue = pvalue(fisher, tail=:both)

    # Odds ratio
    odds_ratio = (a * d) / (b * c + 1e-10)
    log_or = log(odds_ratio + 1e-10)

    # SE of log odds ratio
    se_log_or = sqrt(1/max(a,1) + 1/max(b,1) + 1/max(c,1) + 1/max(d,1))

    BurdenResult(
        test_name = "CAST_Fisher",
        region_id = "region",
        statistic = log_or^2 / se_log_or^2,
        pvalue = pvalue,
        beta = log_or,
        se = se_log_or,
        n_variants = length(rare_idx),
        n_carriers = Int(a + c),
        n_samples = n_cases + n_controls,
        maf_burden = (a + c) / (2 * (n_cases + n_controls)),
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "odds_ratio" => odds_ratio,
            "n_cases" => n_cases,
            "n_controls" => n_controls
        )
    )
end

"""
    region_cast_test(study::CohortData, region::GenomicRegion;
                      maf_threshold::Float64=0.01) -> BurdenResult

Run CAST test for a genomic region.
"""
function region_cast_test(study::CohortData, region::GenomicRegion;
                           maf_threshold::Float64=0.01)::BurdenResult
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
            test_name = "CAST",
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

    # Run CAST
    result = cast_test(G, null_model, maf_threshold=maf_threshold)

    BurdenResult(
        test_name = "CAST",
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
