# ==============================================================================
# VT (Variable Threshold) Test
# ==============================================================================
#
# Implementation of the Variable Threshold test for rare variant association.
# VT maximizes the test statistic over a range of MAF thresholds.
#
# Reference: Price AL et al. (2010). Pooled association tests for rare variants
# in exon-resequencing studies.
#
# Based on: Zeggini & Morris, Chapter 5
# ==============================================================================

"""
    VTMethod

Variable Threshold (VT) method structure.

VT performs burden-like tests at multiple MAF thresholds and combines
results, maximizing power when the true threshold is unknown.

# Parameters
- `thresholds::Vector{Float64}`: MAF thresholds to test
- `n_permutations::Int`: Number of permutations for p-value
"""
struct VTMethod <: BurdenMethod
    thresholds::Vector{Float64}
    n_permutations::Int

    VTMethod(; thresholds::Vector{Float64}=[0.001, 0.005, 0.01, 0.02, 0.03, 0.05],
             n_permutations::Int=10000) = new(thresholds, n_permutations)
end

"""
    vt_test(G::Matrix{Float64}, null_model::NullModel;
            thresholds::Vector{Float64}=Float64[],
            n_perm::Int=10000,
            mafs::Vector{Float64}=Float64[]) -> BurdenResult

Perform Variable Threshold (VT) test.

VT tests association at multiple MAF thresholds and takes the maximum
absolute z-score, correcting for multiple testing via permutation.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `thresholds`: MAF thresholds to test (default: grid from 0.001 to 0.05)
- `n_perm`: Number of permutations
- `mafs`: Pre-computed MAFs

# Returns
- `BurdenResult`: Test result

# Method
1. Compute burden test z-score at each threshold
2. Take maximum absolute z-score across thresholds
3. Compute p-value via permutation (accounts for threshold selection)

# Example
```julia
null = fit_null_model(phenotype, covariates)
result = vt_test(genotypes, null, thresholds=[0.01, 0.02, 0.05])
```

# References
- Price AL et al. (2010). Pooled association tests for rare variants in
  exon-resequencing studies. Am J Hum Genet. 86(6):832-838.
"""
function vt_test(G::Matrix{Float64}, null_model::NullModel;
                  thresholds::Vector{Float64}=Float64[],
                  n_perm::Int=10000,
                  mafs::Vector{Float64}=Float64[])::BurdenResult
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
    if isempty(mafs)
        mafs = Float64[]
        for j in 1:n_variants
            maf = sum(G_imputed[:, j]) / (2 * n)
            push!(mafs, min(maf, 1 - maf))
        end
    end

    # Default thresholds based on data
    if isempty(thresholds)
        # Use unique MAF values as thresholds
        unique_mafs = sort(unique(filter(m -> m > 0, mafs)))
        if length(unique_mafs) > 20
            # Subsample if too many
            thresholds = unique_mafs[1:div(length(unique_mafs), 5):end]
        else
            thresholds = unique_mafs
        end

        # Add some standard thresholds
        standard = [0.001, 0.005, 0.01, 0.02, 0.03, 0.05]
        thresholds = sort(unique(vcat(thresholds, filter(t -> t <= maximum(mafs), standard))))
    end

    if isempty(thresholds)
        return BurdenResult(
            test_name = "VT",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Precompute covariate projection
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    residuals = null_model.residuals

    # Function to compute z-scores at each threshold
    function compute_vt_statistic(r::Vector{Float64})
        z_scores = Float64[]

        for thresh in thresholds
            # Select variants with MAF < threshold
            selected = mafs .< thresh

            if !any(selected)
                push!(z_scores, 0.0)
                continue
            end

            # Compute burden score
            G_sel = G_imputed[:, selected]
            burden = vec(sum(G_sel, dims=2))

            # Adjust for covariates
            burden_adj = P * burden

            # Score and variance
            score = burden_adj' * r

            if null_model.model_type == :linear
                variance = null_model.variance * (burden_adj' * burden_adj)
            else
                variance = burden_adj' * Diagonal(null_model.weights) * burden_adj
            end

            variance = max(variance, 1e-10)

            # Z-score
            z = score / sqrt(variance)
            push!(z_scores, z)
        end

        return z_scores
    end

    # Observed z-scores
    observed_z = compute_vt_statistic(residuals)

    # VT statistic: maximum absolute z-score
    observed_stat = maximum(abs.(observed_z))
    best_threshold_idx = argmax(abs.(observed_z))
    best_threshold = thresholds[best_threshold_idx]

    # Permutation test
    n_extreme = 0

    for _ in 1:n_perm
        r_perm = shuffle(residuals)
        z_perm = compute_vt_statistic(r_perm)
        stat_perm = maximum(abs.(z_perm))

        if stat_perm >= observed_stat
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    # Effect size at best threshold
    selected = mafs .< best_threshold
    n_selected = sum(selected)

    if n_selected > 0
        G_best = G_imputed[:, selected]
        burden_best = vec(sum(G_best, dims=2))
        burden_adj = P * burden_best

        score = burden_adj' * residuals
        G_sq = burden_adj' * burden_adj

        beta = score / G_sq

        if null_model.model_type == :linear
            variance = null_model.variance * G_sq
        else
            variance = burden_adj' * Diagonal(null_model.weights) * burden_adj
        end

        se = sqrt(variance) / G_sq
    else
        beta = NaN
        se = NaN
    end

    n_carriers = sum(any(G_imputed[:, mafs .< best_threshold] .> 0, dims=2))

    BurdenResult(
        test_name = "VT",
        region_id = "region",
        statistic = observed_stat^2,  # Chi-squared like
        pvalue = pvalue,
        beta = beta,
        se = se,
        n_variants = n_selected,
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = NaN,
        parameters = Dict{String,Any}(
            "best_threshold" => best_threshold,
            "thresholds_tested" => thresholds,
            "z_scores" => observed_z,
            "n_perm" => n_perm
        )
    )
end

"""
    vt_test_price(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                   n_perm::Int=10000,
                   mafs::Vector{Float64}=Float64[]) -> BurdenResult

Original VT test from Price et al. (2010) for case-control data.

Uses z-score based on case-control counts at each threshold.
"""
function vt_test_price(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                        n_perm::Int=10000,
                        mafs::Vector{Float64}=Float64[])::BurdenResult
    n_samples, n_variants = size(G)

    # Identify cases and controls
    case_idx = findall(phenotype.values .== 1)
    control_idx = findall(phenotype.values .== 0)

    n_cases = length(case_idx)
    n_controls = length(control_idx)

    if n_cases == 0 || n_controls == 0
        return BurdenResult(
            test_name = "VT_Price",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Impute missing
    G_imputed = copy(G)
    G_imputed[isnan.(G_imputed)] .= 0.0

    # Compute MAFs using controls (as in original paper)
    if isempty(mafs)
        G_controls = G_imputed[control_idx, :]
        mafs = Float64[]
        for j in 1:n_variants
            maf = sum(G_controls[:, j]) / (2 * n_controls)
            push!(mafs, min(maf, 1 - maf))
        end
    end

    # Get unique thresholds from MAF values
    unique_mafs = sort(unique(filter(m -> m > 0, mafs)))

    if isempty(unique_mafs)
        return BurdenResult(
            test_name = "VT_Price",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Labels (1 for case, 0 for control)
    y = zeros(n_samples)
    y[case_idx] .= 1.0

    # Function to compute z-score at each threshold
    function compute_vt_z(y_vec::Vector{Float64})
        z_scores = Float64[]
        n_ca = sum(y_vec)
        n_co = length(y_vec) - n_ca

        for thresh in unique_mafs
            selected = mafs .<= thresh

            if !any(selected)
                push!(z_scores, 0.0)
                continue
            end

            G_sel = G_imputed[:, selected]

            # Carrier count per individual
            carriers = vec(sum(G_sel .> 0, dims=2))

            # Count carriers in cases and controls
            carrier_cases = sum(carriers[y_vec .== 1.0] .> 0)
            carrier_controls = sum(carriers[y_vec .== 0.0] .> 0)

            total_carriers = carrier_cases + carrier_controls
            total = length(y_vec)

            # Z-score for 2x2 table
            if total_carriers == 0 || total_carriers == total
                push!(z_scores, 0.0)
                continue
            end

            expected = total_carriers * n_ca / total
            variance = total_carriers * n_ca * n_co * (total - total_carriers) / (total^2 * (total - 1))

            if variance <= 0
                push!(z_scores, 0.0)
                continue
            end

            z = (carrier_cases - expected) / sqrt(variance)
            push!(z_scores, z)
        end

        return z_scores
    end

    # Observed statistics
    observed_z = compute_vt_z(y)
    observed_stat = maximum(abs.(observed_z))
    best_idx = argmax(abs.(observed_z))
    best_threshold = unique_mafs[best_idx]

    # Permutation
    n_extreme = 0

    for _ in 1:n_perm
        y_perm = shuffle(y)
        z_perm = compute_vt_z(y_perm)
        if maximum(abs.(z_perm)) >= observed_stat
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    # Summary stats at best threshold
    selected = mafs .<= best_threshold
    n_selected = sum(selected)

    BurdenResult(
        test_name = "VT_Price",
        region_id = "region",
        statistic = observed_stat^2,
        pvalue = pvalue,
        beta = NaN,
        se = NaN,
        n_variants = n_selected,
        n_carriers = 0,
        n_samples = n_samples,
        maf_burden = NaN,
        parameters = Dict{String,Any}(
            "best_threshold" => best_threshold,
            "z_at_best" => observed_z[best_idx],
            "n_thresholds" => length(unique_mafs),
            "n_perm" => n_perm
        )
    )
end

"""
    region_vt_test(study::CohortData, region::GenomicRegion;
                    n_perm::Int=10000) -> BurdenResult

Run VT test for a genomic region.
"""
function region_vt_test(study::CohortData, region::GenomicRegion;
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
            test_name = "VT",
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

    # Run appropriate VT variant
    result = if pheno isa BinaryPhenotype
        vt_test_price(G, pheno, n_perm=n_perm)
    else
        y = get_values(pheno)
        X = study.covariates === nothing ? ones(length(y), 1) :
            hcat(ones(length(y)), study.covariates.data)
        null_model = fit_null_model(y, X)
        vt_test(G, null_model, n_perm=n_perm)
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
