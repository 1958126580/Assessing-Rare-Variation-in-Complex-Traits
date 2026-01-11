# ==============================================================================
# KBAC (Kernel-Based Adaptive Clustering)
# ==============================================================================
#
# Implementation of KBAC for rare variant association testing.
# KBAC uses data-adaptive weighting based on genotype-phenotype patterns.
#
# Reference: Liu DJ, Leal SM (2010). A novel adaptive method for the analysis
# of next-generation sequencing data to detect complex trait associations.
#
# Based on: Zeggini & Morris, Chapter 5
# ==============================================================================

"""
    KBACMethod

KBAC (Kernel-Based Adaptive Clustering) method structure.

KBAC is a data-adaptive method that considers genotype configurations
(patterns of rare variants) and their associations with phenotype.

# Parameters
- `maf_threshold::Float64`: MAF threshold for rare variants (default: 0.03)
- `n_permutations::Int`: Number of permutations (default: 10000)
- `kernel::Symbol`: Kernel type (:hypergeometric, :binomial)
"""
struct KBACMethod <: BurdenMethod
    maf_threshold::Float64
    n_permutations::Int
    kernel::Symbol

    KBACMethod(; maf_threshold::Float64=0.03, n_permutations::Int=10000,
               kernel::Symbol=:hypergeometric) = new(maf_threshold, n_permutations, kernel)
end

"""
    kbac_test(G::Matrix{Float64}, phenotype::BinaryPhenotype;
              maf_threshold::Float64=0.03,
              n_perm::Int=10000,
              alpha::Float64=0.05) -> BurdenResult

Perform KBAC (Kernel-Based Adaptive Clustering) test.

KBAC considers multi-site genotype patterns and weights them based on
their enrichment among cases compared to controls.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `phenotype`: Binary phenotype (case/control)
- `maf_threshold`: MAF threshold for rare variants
- `n_perm`: Number of permutations
- `alpha`: Significance level for adaptive truncation

# Returns
- `BurdenResult`: Test result

# Method
1. Identify rare variants (MAF < threshold)
2. Enumerate unique multi-site genotype configurations
3. For each configuration, compute kernel weight based on case enrichment
4. Sum weighted contributions
5. Compute p-value via permutation

# Example
```julia
result = kbac_test(genotypes, binary_phenotype, n_perm=10000)
```

# References
- Liu DJ, Leal SM. (2010). A novel adaptive method for the analysis of
  next-generation sequencing data to detect complex trait associations.
  Genet Epidemiol. 34(6):566-578.
"""
function kbac_test(G::Matrix{Float64}, phenotype::BinaryPhenotype;
                    maf_threshold::Float64=0.03,
                    n_perm::Int=10000,
                    alpha::Float64=0.05)::BurdenResult
    n_samples, n_variants = size(G)

    # Identify cases and controls
    case_idx = findall(phenotype.values .== 1)
    control_idx = findall(phenotype.values .== 0)
    valid_idx = vcat(case_idx, control_idx)

    n_cases = length(case_idx)
    n_controls = length(control_idx)
    n_valid = n_cases + n_controls

    if n_cases == 0 || n_controls == 0
        return BurdenResult(
            test_name = "KBAC",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    # Subset to valid samples
    G_valid = G[valid_idx, :]
    y_valid = Float64.(phenotype.values[valid_idx])

    # Recode: case_idx in valid = 1:n_cases, control_idx = (n_cases+1):n_valid
    case_mask = y_valid .== 1.0

    # Impute missing with 0
    G_valid[isnan.(G_valid)] .= 0.0

    # Filter to rare variants
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_valid[:, j]) / (2 * n_valid)
        push!(mafs, min(maf, 1 - maf))
    end

    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)

    if isempty(rare_idx)
        return BurdenResult(
            test_name = "KBAC",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_rare = G_valid[:, rare_idx]
    n_rare = length(rare_idx)

    # Convert genotypes to integer codes for hashing
    G_int = Int.(round.(G_rare))
    G_int[G_int .< 0] .= 0
    G_int[G_int .> 2] .= 2

    # Get unique genotype configurations
    # Each row is a configuration, hash it
    config_hash = Dict{Vector{Int}, Tuple{Int, Int, Vector{Int}}}()

    for i in 1:n_valid
        config = G_int[i, :]
        is_case = case_mask[i]

        if haskey(config_hash, config)
            n_case_config, n_control_config, indices = config_hash[config]
            if is_case
                config_hash[config] = (n_case_config + 1, n_control_config, push!(indices, i))
            else
                config_hash[config] = (n_case_config, n_control_config + 1, push!(indices, i))
            end
        else
            if is_case
                config_hash[config] = (1, 0, [i])
            else
                config_hash[config] = (0, 1, [i])
            end
        end
    end

    # Compute KBAC statistic
    function compute_kbac_statistic(y::Vector{Float64})
        # Recompute case counts for permuted phenotype
        case_mask_perm = y .== 1.0
        n_cases_perm = sum(case_mask_perm)
        n_controls_perm = n_valid - n_cases_perm

        statistic = 0.0

        for (config, (_, _, indices)) in config_hash
            # Skip null configuration (all zeros)
            if all(config .== 0)
                continue
            end

            n_config = length(indices)

            if n_config == 0
                continue
            end

            # Count cases in this configuration under current y
            n_case_config = sum(case_mask_perm[indices])

            # Hypergeometric kernel weight
            # P(k cases | n_config samples drawn from n_cases cases and n_controls controls)
            # Weight by enrichment

            # Expected number of cases under null
            expected = n_config * n_cases_perm / n_valid

            # Kernel weight based on deviation from expected
            if n_case_config > expected
                # Use hypergeometric survival probability
                p_enriched = 0.0
                for k in n_case_config:min(n_config, n_cases_perm)
                    p_enriched += hypergeom_pmf(k, n_cases_perm, n_controls_perm, n_config)
                end
                weight = -log(max(p_enriched, 1e-100))
            else
                weight = 0.0
            end

            # Add contribution
            statistic += weight * n_case_config
        end

        return statistic
    end

    # Observed statistic
    observed_stat = compute_kbac_statistic(y_valid)

    # Permutation test
    n_extreme = 0

    for _ in 1:n_perm
        y_perm = shuffle(y_valid)
        stat_perm = compute_kbac_statistic(y_perm)

        if stat_perm >= observed_stat
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    # Count carriers
    n_carriers = sum(any(G_rare .> 0, dims=2))

    BurdenResult(
        test_name = "KBAC",
        region_id = "region",
        statistic = observed_stat,
        pvalue = pvalue,
        beta = NaN,
        se = NaN,
        n_variants = n_rare,
        n_carriers = Int(n_carriers),
        n_samples = n_valid,
        maf_burden = NaN,
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "n_perm" => n_perm,
            "n_cases" => n_cases,
            "n_controls" => n_controls,
            "n_configurations" => length(config_hash)
        )
    )
end

"""
    hypergeom_pmf(k::Int, K::Int, N_K::Int, n::Int) -> Float64

Hypergeometric probability mass function.
P(X = k) where X ~ Hypergeometric(K, N-K, n)

# Arguments
- `k`: Number of successes
- `K`: Number of success states in population
- `N_K`: Number of failure states in population (N - K)
- `n`: Number of draws
"""
function hypergeom_pmf(k::Int, K::Int, N_K::Int, n::Int)::Float64
    N = K + N_K

    if k < max(0, n - N_K) || k > min(n, K)
        return 0.0
    end

    # Use log for numerical stability
    log_p = logbinomial(K, k) + logbinomial(N_K, n - k) - logbinomial(N, n)
    return exp(log_p)
end

"""
    logbinomial(n::Int, k::Int) -> Float64

Compute log of binomial coefficient.
"""
function logbinomial(n::Int, k::Int)::Float64
    if k < 0 || k > n
        return -Inf
    end
    if k == 0 || k == n
        return 0.0
    end

    return loggamma(n + 1) - loggamma(k + 1) - loggamma(n - k + 1)
end

"""
    kbac_test_continuous(G::Matrix{Float64}, null_model::NullModel;
                          maf_threshold::Float64=0.03,
                          n_perm::Int=10000) -> BurdenResult

KBAC-like test adapted for continuous phenotypes.

Uses a correlation-based kernel instead of hypergeometric.
"""
function kbac_test_continuous(G::Matrix{Float64}, null_model::NullModel;
                               maf_threshold::Float64=0.03,
                               n_perm::Int=10000)::BurdenResult
    n_samples, n_variants = size(G)

    # Subset to complete cases
    G_complete = G[null_model.sample_indices, :]
    n = size(G_complete, 1)

    # Impute missing
    G_complete[isnan.(G_complete)] .= 0.0

    # Filter to rare variants
    mafs = Float64[]
    for j in 1:n_variants
        maf = sum(G_complete[:, j]) / (2 * n)
        push!(mafs, min(maf, 1 - maf))
    end

    rare_idx = findall(m -> 0 < m < maf_threshold, mafs)

    if isempty(rare_idx)
        return BurdenResult(
            test_name = "KBAC_Cont",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_variants = 0
        )
    end

    G_rare = G_complete[:, rare_idx]
    residuals = null_model.residuals

    # Create configuration hash
    G_int = Int.(round.(G_rare))
    G_int[G_int .< 0] .= 0
    G_int[G_int .> 2] .= 2

    config_hash = Dict{Vector{Int}, Vector{Int}}()
    for i in 1:n
        config = G_int[i, :]
        if haskey(config_hash, config)
            push!(config_hash[config], i)
        else
            config_hash[config] = [i]
        end
    end

    # Compute statistic using correlation-based weights
    function compute_stat(r::Vector{Float64})
        stat = 0.0

        for (config, indices) in config_hash
            if all(config .== 0)
                continue
            end

            n_config = length(indices)
            if n_config < 2
                continue
            end

            # Mean residual for this configuration
            mean_r = mean(r[indices])

            # Weight by configuration size and mean residual magnitude
            weight = sqrt(n_config) * abs(mean_r)
            stat += weight * mean_r
        end

        return stat^2
    end

    observed_stat = compute_stat(residuals)

    # Permutation
    n_extreme = 0
    for _ in 1:n_perm
        r_perm = shuffle(residuals)
        if compute_stat(r_perm) >= observed_stat
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    n_carriers = sum(any(G_rare .> 0, dims=2))

    BurdenResult(
        test_name = "KBAC_Cont",
        region_id = "region",
        statistic = observed_stat,
        pvalue = pvalue,
        beta = NaN,
        se = NaN,
        n_variants = length(rare_idx),
        n_carriers = Int(n_carriers),
        n_samples = n,
        maf_burden = NaN,
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "n_perm" => n_perm,
            "n_configurations" => length(config_hash)
        )
    )
end

"""
    region_kbac_test(study::CohortData, region::GenomicRegion;
                      maf_threshold::Float64=0.03,
                      n_perm::Int=10000) -> BurdenResult

Run KBAC test for a genomic region.
"""
function region_kbac_test(study::CohortData, region::GenomicRegion;
                           maf_threshold::Float64=0.03,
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
            test_name = "KBAC",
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

    # Run appropriate KBAC variant
    result = if pheno isa BinaryPhenotype
        kbac_test(G, pheno, maf_threshold=maf_threshold, n_perm=n_perm)
    else
        y = get_values(pheno)
        X = study.covariates === nothing ? ones(length(y), 1) :
            hcat(ones(length(y)), study.covariates.data)
        null_model = fit_null_model(y, X)
        kbac_test_continuous(G, null_model, maf_threshold=maf_threshold, n_perm=n_perm)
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
