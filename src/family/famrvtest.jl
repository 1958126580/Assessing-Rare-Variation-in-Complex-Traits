# ==============================================================================
# Family-Based Rare Variant Tests
# ==============================================================================
#
# Implementation of rare variant association tests for family-based designs.
#
# Reference: Chen H et al. (2013). Sequence kernel association test for quantitative
#            traits in family samples.
#
# Based on: Zeggini & Morris, Chapter 10 - Family-Based Studies
# ==============================================================================

"""
    FamRVTestResult

Result of family-based rare variant test.

# Fields
- `test_name::String`: Name of test
- `region_id::String`: Region identifier
- `statistic::Float64`: Test statistic
- `pvalue::Float64`: P-value
- `n_variants::Int`: Number of variants
- `n_families::Int`: Number of families
- `n_samples::Int`: Total samples
- `parameters::Dict{String,Any}`: Additional parameters
"""
struct FamRVTestResult
    test_name::String
    region_id::String
    statistic::Float64
    pvalue::Float64
    n_variants::Int
    n_families::Int
    n_samples::Int
    parameters::Dict{String, Any}
end

"""
    famrvtest(G::Matrix{Float64}, y::Vector{Float64},
              kinship::Matrix{Float64};
              covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0),
              weights::Vector{Float64}=Float64[],
              test::Symbol=:skat) -> FamRVTestResult

Family-based rare variant test.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `y`: Phenotype vector
- `kinship`: Kinship matrix
- `covariates`: Covariate matrix
- `weights`: Variant weights
- `test`: Test type (:skat, :burden, :skat_o)

# Returns
- FamRVTestResult
"""
function famrvtest(G::Matrix{Float64}, y::Vector{Float64},
                   kinship::Matrix{Float64};
                   covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0),
                   weights::Vector{Float64}=Float64[],
                   test::Symbol=:skat)::FamRVTestResult
    n_samples, n_variants = size(G)

    # Handle missing genotypes
    G_clean = copy(G)
    for j in 1:n_variants
        col = G_clean[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 0.0
        end
    end

    # Default weights
    if isempty(weights)
        mafs = [mean(G_clean[:, j]) / 2 for j in 1:n_variants]
        weights = [maf > 0 && maf < 1 ? pdf(Beta(1, 25), maf) : 0.0 for maf in mafs]
    end

    # Fit null model with kinship adjustment
    if isempty(covariates)
        X = ones(n_samples, 1)
    else
        X = hcat(ones(n_samples, 1), covariates)
    end

    # GLS estimate for null model
    # Variance structure: Σ = σ²_g * 2K + σ²_e * I
    # Simplified: use kinship directly as correlation structure

    # Eigendecomposition of kinship for efficient computation
    Σ = kinship + 0.01 * I  # Add small ridge for numerical stability
    Σ_inv = inv(Σ)

    # GLS estimates
    XtΣX = X' * Σ_inv * X
    XtΣy = X' * Σ_inv * y
    beta = XtΣX \ XtΣy

    # Residuals
    r = y - X * beta

    # Adjusted residuals
    P = Σ_inv - Σ_inv * X * (XtΣX \ (X' * Σ_inv))
    r_adj = P * y

    if test == :skat
        result = family_skat_internal(G_clean, r_adj, P, weights)
    elseif test == :burden
        result = family_burden_internal(G_clean, r_adj, P, weights)
    elseif test == :skat_o
        result = family_skat_o_internal(G_clean, r_adj, P, weights)
    else
        error("Unknown test: $test")
    end

    return FamRVTestResult(
        "FamRVTest-$(test)",
        "region",
        result.statistic,
        result.pvalue,
        n_variants,
        0,  # n_families computed elsewhere
        n_samples,
        Dict{String, Any}("test" => string(test))
    )
end

"""
    family_skat_internal(G::Matrix{Float64}, r::Vector{Float64},
                         P::Matrix{Float64}, weights::Vector{Float64}) -> NamedTuple

Internal function for family SKAT computation.
"""
function family_skat_internal(G::Matrix{Float64}, r::Vector{Float64},
                              P::Matrix{Float64}, weights::Vector{Float64})
    n_samples, n_variants = size(G)

    # Weight matrix
    W = Diagonal(weights)

    # Score statistic
    S = G' * r  # Score vector

    # SKAT statistic
    Q = S' * W * W * S

    # Compute variance for p-value
    GtPG = G' * P * G
    K = W * GtPG * W

    # Eigenvalues for p-value computation
    λ = eigvals(K)
    λ_pos = filter(l -> l > 1e-10, real.(λ))

    # P-value using Liu method
    pvalue = liu_pvalue_internal(Q, λ_pos)

    return (statistic=Q, pvalue=pvalue)
end

"""
    family_burden_internal(G::Matrix{Float64}, r::Vector{Float64},
                           P::Matrix{Float64}, weights::Vector{Float64}) -> NamedTuple

Internal function for family burden test.
"""
function family_burden_internal(G::Matrix{Float64}, r::Vector{Float64},
                                P::Matrix{Float64}, weights::Vector{Float64})
    n_samples = size(G, 1)

    # Weighted burden score
    burden = G * weights

    # Score statistic
    S = burden' * r
    S_sq = S^2

    # Variance
    V = burden' * P * burden

    # Chi-squared statistic
    T = S_sq / V

    # P-value
    pvalue = 1.0 - cdf(Chisq(1), T)

    return (statistic=T, pvalue=pvalue)
end

"""
    family_skat_o_internal(G::Matrix{Float64}, r::Vector{Float64},
                           P::Matrix{Float64}, weights::Vector{Float64}) -> NamedTuple

Internal function for family SKAT-O.
"""
function family_skat_o_internal(G::Matrix{Float64}, r::Vector{Float64},
                                P::Matrix{Float64}, weights::Vector{Float64})
    # Compute both SKAT and burden
    skat_result = family_skat_internal(G, r, P, weights)
    burden_result = family_burden_internal(G, r, P, weights)

    # Grid of rho values
    rho_values = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    pvalues = Float64[]

    for ρ in rho_values
        if ρ ≈ 0.0
            push!(pvalues, skat_result.pvalue)
        elseif ρ ≈ 1.0
            push!(pvalues, burden_result.pvalue)
        else
            # Combine: Q(ρ) = (1-ρ)*Q_SKAT + ρ*Q_burden
            # Simplified: minimum p-value approach
            combined_p = min(skat_result.pvalue, burden_result.pvalue) * length(rho_values)
            push!(pvalues, min(combined_p, 1.0))
        end
    end

    min_p = minimum(pvalues)
    optimal_rho = rho_values[argmin(pvalues)]

    return (statistic=skat_result.statistic, pvalue=min_p, rho=optimal_rho)
end

"""
    liu_pvalue_internal(Q::Float64, lambda::Vector{Float64}) -> Float64

Liu's moment-matching method for p-value computation.
"""
function liu_pvalue_internal(Q::Float64, lambda::Vector{Float64})::Float64
    if isempty(lambda) || all(lambda .<= 0)
        return 1.0
    end

    c1 = sum(lambda)
    c2 = sum(lambda .^ 2)
    c3 = sum(lambda .^ 3)
    c4 = sum(lambda .^ 4)

    if c2 <= 0
        return 1.0
    end

    s1 = c3 / c2^1.5
    s2 = c4 / c2^2

    if s1^2 > s2
        a = 1.0 / (s1 - sqrt(s1^2 - s2))
        delta = s1 * a^3 - a^2
        l = a^2 - 2 * delta
    else
        l = 1.0 / s2
        delta = 0.0
    end

    muQ = c1
    sigmaQ = sqrt(2 * c2)
    Q_scaled = (Q - muQ) / sigmaQ
    Q_new = Q_scaled * sqrt(2 * l) + l + delta

    if Q_new <= 0
        return 1.0
    end

    if delta > 0
        pvalue = 1.0 - cdf(NoncentralChisq(l, delta), Q_new)
    else
        pvalue = 1.0 - cdf(Chisq(l), Q_new)
    end

    return clamp(pvalue, 0.0, 1.0)
end

"""
    pedgene(G::Matrix{Float64}, pedigrees, phenotype::Vector{Float64};
            test::Symbol=:skat) -> FamRVTestResult

PedGene-style analysis for pedigree data.

# Arguments
- `G`: Genotype matrix
- `pedigrees`: Pedigree information
- `phenotype`: Phenotype vector
- `test`: Test type

# Returns
- FamRVTestResult
"""
function pedgene(G::Matrix{Float64}, pedigrees, phenotype::Vector{Float64};
                 test::Symbol=:skat)::FamRVTestResult
    # Construct kinship from pedigree
    kinship = construct_kinship_from_pedigree(pedigrees)

    # Run family-based test
    return famrvtest(G, phenotype, kinship, test=test)
end

"""
    family_skat_linear(G::Matrix{Float64}, y::Vector{Float64},
                       family_id::Vector{String};
                       covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0)) -> FamRVTestResult

Family SKAT with cluster-robust variance.

# Arguments
- `G`: Genotype matrix
- `y`: Phenotype
- `family_id`: Family identifiers for each sample
- `covariates`: Covariates

# Returns
- FamRVTestResult
"""
function family_skat_linear(G::Matrix{Float64}, y::Vector{Float64},
                            family_id::Vector{String};
                            covariates::Matrix{Float64}=Matrix{Float64}(undef, 0, 0))::FamRVTestResult
    n_samples, n_variants = size(G)

    # Handle missing values
    G_clean = copy(G)
    for j in 1:n_variants
        col = G_clean[:, j]
        valid = .!isnan.(col)
        if any(valid)
            μ = mean(col[valid])
            G_clean[.!valid, j] .= μ
        else
            G_clean[:, j] .= 0.0
        end
    end

    # Fit null model
    if isempty(covariates)
        X = ones(n_samples, 1)
    else
        X = hcat(ones(n_samples, 1), covariates)
    end

    beta = X \ y
    r = y - X * beta

    # Compute MAF-based weights
    mafs = [mean(G_clean[:, j]) / 2 for j in 1:n_variants]
    weights = [maf > 0 && maf < 1 ? pdf(Beta(1, 25), maf) : 0.0 for maf in mafs]

    # SKAT statistic
    W = Diagonal(weights)
    S = G_clean' * r
    Q = S' * W * W * S

    # Cluster-robust variance estimation
    unique_families = unique(family_id)
    n_families = length(unique_families)

    # Compute clustered variance
    meat = zeros(n_variants, n_variants)
    for fam in unique_families
        idx = family_id .== fam
        G_fam = G_clean[idx, :]
        r_fam = r[idx]

        S_fam = G_fam' * r_fam
        meat .+= S_fam * S_fam'
    end

    # Variance-adjusted statistic
    V = W * meat * W
    λ = eigvals(V)
    λ_pos = filter(l -> l > 1e-10, real.(λ))

    pvalue = liu_pvalue_internal(Q, λ_pos)

    return FamRVTestResult(
        "FamilySKAT-Linear",
        "region",
        Q,
        pvalue,
        n_variants,
        n_families,
        n_samples,
        Dict{String, Any}()
    )
end

"""
    rare_variant_tdt(G::Matrix{Float64}, pedigrees;
                     maf_threshold::Float64=0.05) -> FamRVTestResult

Combined rare variant TDT for family data.

# Arguments
- `G`: Genotype matrix
- `pedigrees`: Pedigree information
- `maf_threshold`: MAF threshold for rare variants

# Returns
- FamRVTestResult
"""
function rare_variant_tdt(G::Matrix{Float64}, pedigrees;
                          maf_threshold::Float64=0.05)::FamRVTestResult
    n_samples, n_variants = size(G)

    # Filter to rare variants
    mafs = [mean(filter(!isnan, G[:, j])) / 2 for j in 1:n_variants]
    rare_idx = mafs .< maf_threshold

    if sum(rare_idx) == 0
        return FamRVTestResult("RareVariantTDT", "region", NaN, NaN,
                               0, 0, n_samples, Dict{String, Any}())
    end

    G_rare = G[:, rare_idx]

    # Count transmissions across all rare variants
    total_transmitted = 0
    total_untransmitted = 0

    for ped in pedigrees
        trios = get_trios(ped)

        for trio in trios
            child_idx = trio.offspring_idx
            father_idx = trio.father_idx
            mother_idx = trio.mother_idx

            for j in axes(G_rare, 2)
                gc = G_rare[child_idx, j]
                gf = G_rare[father_idx, j]
                gm = G_rare[mother_idx, j]

                if isnan(gc) || isnan(gf) || isnan(gm)
                    continue
                end

                # Count transmissions from heterozygous parents
                if gf ≈ 1.0  # Father heterozygous
                    if gc > 0
                        total_transmitted += 1
                    else
                        total_untransmitted += 1
                    end
                end

                if gm ≈ 1.0  # Mother heterozygous
                    if gc > 0
                        total_transmitted += 1
                    else
                        total_untransmitted += 1
                    end
                end
            end
        end
    end

    # TDT statistic
    n_total = total_transmitted + total_untransmitted
    if n_total == 0
        return FamRVTestResult("RareVariantTDT", "region", NaN, NaN,
                               sum(rare_idx), length(pedigrees), n_samples,
                               Dict{String, Any}())
    end

    expected = n_total / 2
    chi_sq = (total_transmitted - expected)^2 / expected +
             (total_untransmitted - expected)^2 / expected

    pvalue = 1.0 - cdf(Chisq(1), chi_sq)

    return FamRVTestResult(
        "RareVariantTDT",
        "region",
        chi_sq,
        pvalue,
        sum(rare_idx),
        length(pedigrees),
        n_samples,
        Dict{String, Any}(
            "transmitted" => total_transmitted,
            "untransmitted" => total_untransmitted
        )
    )
end

