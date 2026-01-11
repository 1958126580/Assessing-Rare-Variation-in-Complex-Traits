# ==============================================================================
# SKAT-Common-Rare (SKAT-CR)
# ==============================================================================
#
# Implementation of SKAT-CR for joint testing of common and rare variants.
#
# Reference: Ionita-Laza I et al. (2013). Sequence kernel association tests for
# the combined effect of rare and common variants. Am J Hum Genet.
#
# Based on: Zeggini & Morris, Chapter 7
# ==============================================================================

"""
    skat_cr(G::Matrix{Float64}, null_model::NullModel;
            maf_threshold::Float64=0.05,
            weights::Vector{Float64}=Float64[],
            method::Symbol=:liu) -> SKATResult

SKAT-Common-Rare: Test for combined effect of common and rare variants.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `maf_threshold`: Threshold separating rare from common
- `weights`: Optional variant weights
- `method`: P-value method

# Returns
- `SKATResult`: Test result

# Method
Computes separate SKAT statistics for rare and common variants,
then combines using ACAT.
"""
function skat_cr(G::Matrix{Float64}, null_model::NullModel;
                  maf_threshold::Float64=0.05,
                  weights::Vector{Float64}=Float64[],
                  method::Symbol=:liu)::SKATResult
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
    rare_idx = mafs .< maf_threshold
    common_idx = mafs .>= maf_threshold

    n_rare = sum(rare_idx)
    n_common = sum(common_idx)

    pvalues = Float64[]
    test_names = String[]

    # SKAT for rare variants
    if n_rare > 0
        G_rare = G[:, rare_idx]
        w_rare = isempty(weights) ? Float64[] : weights[rare_idx]
        result_rare = skat(G_rare, null_model, weights=w_rare, method=method)

        if !isnan(result_rare.pvalue) && result_rare.pvalue > 0
            push!(pvalues, result_rare.pvalue)
            push!(test_names, "SKAT_rare")
        end
    end

    # SKAT for common variants
    if n_common > 0
        G_common = G[:, common_idx]
        w_common = isempty(weights) ? Float64[] : weights[common_idx]
        result_common = skat(G_common, null_model, weights=w_common, method=method)

        if !isnan(result_common.pvalue) && result_common.pvalue > 0
            push!(pvalues, result_common.pvalue)
            push!(test_names, "SKAT_common")
        end
    end

    if isempty(pvalues)
        return SKATResult(
            test_name = "SKAT-CR",
            region_id = "region",
            Q_statistic = NaN,
            pvalue = NaN,
            rho = NaN,
            pvalue_burden = NaN,
            pvalue_skat = NaN,
            n_variants = n_variants,
            n_samples = n,
            kernel = "linear",
            method = string(method),
            parameters = Dict{String,Any}()
        )
    end

    # Combine using ACAT
    combined = acat(pvalues)

    SKATResult(
        test_name = "SKAT-CR",
        region_id = "region",
        Q_statistic = combined.statistic,
        pvalue = combined.pvalue,
        rho = NaN,
        pvalue_burden = NaN,
        pvalue_skat = NaN,
        n_variants = n_variants,
        n_samples = n,
        kernel = "linear",
        method = "SKAT-CR",
        parameters = Dict{String,Any}(
            "maf_threshold" => maf_threshold,
            "n_rare" => n_rare,
            "n_common" => n_common,
            "component_pvalues" => pvalues,
            "component_tests" => test_names
        )
    )
end

