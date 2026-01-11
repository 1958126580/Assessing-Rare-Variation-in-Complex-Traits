# ==============================================================================
# Kinship Computation
# ==============================================================================
#
# Methods for computing kinship and relatedness in genetic studies.
#
# Reference: Weir & Goudet (2017). A Unified Characterization of Population Structure
#            and Relatedness.
#
# Based on: Zeggini & Morris, Chapter 10 - Family-Based Studies
# ==============================================================================

"""
    KinshipResult

Result of kinship computation.

# Fields
- `kinship_matrix::Matrix{Float64}`: Pairwise kinship coefficients
- `sample_ids::Vector{String}`: Sample identifiers
- `method::String`: Method used
- `n_variants_used::Int`: Number of variants used
"""
struct KinshipResult
    kinship_matrix::Matrix{Float64}
    sample_ids::Vector{String}
    method::String
    n_variants_used::Int
end

"""
    gcta_grm(G::Matrix{Float64}) -> Matrix{Float64}

Compute GCTA-style genetic relationship matrix.

# Arguments
- `G`: Genotype matrix (samples × variants), coded as 0, 1, 2

# Returns
- GRM (samples × samples)

# Method
GRM_ij = (1/M) Σ_l (g_il - 2p_l)(g_jl - 2p_l) / (2p_l(1-p_l))

Reference: Yang et al. (2011). GCTA: A Tool for Genome-wide Complex Trait Analysis.
"""
function gcta_grm(G::Matrix{Float64})::Matrix{Float64}
    n_samples, n_variants = size(G)

    # Compute allele frequencies
    p = zeros(n_variants)
    for j in 1:n_variants
        valid = filter(!isnan, G[:, j])
        if !isempty(valid)
            p[j] = mean(valid) / 2
        else
            p[j] = 0.5
        end
    end

    # Standardize genotypes
    G_std = copy(G)
    valid_variants = Int[]

    for j in 1:n_variants
        pj = p[j]
        if pj > 0 && pj < 1
            denom = sqrt(2 * pj * (1 - pj))
            for i in 1:n_samples
                if isnan(G[i, j])
                    G_std[i, j] = 0.0  # Mean imputation
                else
                    G_std[i, j] = (G[i, j] - 2 * pj) / denom
                end
            end
            push!(valid_variants, j)
        else
            G_std[:, j] .= 0.0
        end
    end

    M = length(valid_variants)
    if M == 0
        return zeros(n_samples, n_samples)
    end

    # GRM = (1/M) * G_std * G_std'
    grm = (G_std * G_std') / M

    return grm
end

"""
    king_robust(G::Matrix{Float64}) -> Matrix{Float64}

Compute KING-robust kinship estimator.

# Arguments
- `G`: Genotype matrix (samples × variants)

# Returns
- KING kinship matrix

# Method
Robust to population structure. Uses IBS0 and heterozygosity.

Reference: Manichaikul et al. (2010). Robust relationship inference in genome-wide
           association studies.
"""
function king_robust(G::Matrix{Float64})::Matrix{Float64}
    n_samples, n_variants = size(G)
    kinship = zeros(n_samples, n_samples)

    for i in 1:n_samples
        for j in i:n_samples
            # Count IBS states
            ibs0 = 0  # Both homozygous different
            ibs1 = 0  # One het or hom sharing one allele
            ibs2 = 0  # Both same genotype
            het_i = 0  # Heterozygous in i
            het_j = 0  # Heterozygous in j
            n_valid = 0

            for l in 1:n_variants
                gi = G[i, l]
                gj = G[j, l]

                if isnan(gi) || isnan(gj)
                    continue
                end

                n_valid += 1

                # Heterozygosity
                if gi ≈ 1.0
                    het_i += 1
                end
                if gj ≈ 1.0
                    het_j += 1
                end

                # IBS state
                diff = abs(gi - gj)
                if diff < 0.5
                    ibs2 += 1
                elseif diff < 1.5
                    ibs1 += 1
                else
                    ibs0 += 1
                end
            end

            if n_valid > 0 && het_i + het_j > 0
                # KING robust formula
                kinship[i, j] = (het_i + het_j - 4 * ibs0 - ibs1) / (2 * (het_i + het_j))
                kinship[j, i] = kinship[i, j]
            end
        end
    end

    # Set diagonal to 0.5
    for i in 1:n_samples
        kinship[i, i] = 0.5
    end

    return kinship
end

"""
    compute_kinship(G::Matrix{Float64}; method::Symbol=:gcta,
                    sample_ids::Vector{String}=String[]) -> KinshipResult

Compute kinship matrix using specified method.

# Arguments
- `G`: Genotype matrix (samples × variants)
- `method`: Method (:gcta, :king, :ibs)
- `sample_ids`: Sample identifiers

# Returns
- KinshipResult
"""
function compute_kinship(G::Matrix{Float64}; method::Symbol=:gcta,
                         sample_ids::Vector{String}=String[])::KinshipResult
    n_samples = size(G, 1)

    if isempty(sample_ids)
        sample_ids = ["sample_$i" for i in 1:n_samples]
    end

    kinship = if method == :gcta
        gcta_grm(G)
    elseif method == :king
        king_robust(G)
    elseif method == :ibs
        compute_ibs_sharing(G)
    else
        error("Unknown method: $method")
    end

    # Count variants used
    n_variants_used = count(j -> any(!isnan, G[:, j]), 1:size(G, 2))

    return KinshipResult(kinship, sample_ids, string(method), n_variants_used)
end

"""
    compute_ibs_sharing(G::Matrix{Float64}) -> Matrix{Float64}

Compute IBS allele sharing matrix.

# Arguments
- `G`: Genotype matrix

# Returns
- IBS sharing matrix (0-1 scale)
"""
function compute_ibs_sharing(G::Matrix{Float64})::Matrix{Float64}
    n_samples = size(G, 1)
    ibs = zeros(n_samples, n_samples)

    for i in 1:n_samples
        for j in i:n_samples
            ibs_sum = 0.0
            n_valid = 0

            for l in axes(G, 2)
                gi = G[i, l]
                gj = G[j, l]

                if !isnan(gi) && !isnan(gj)
                    # IBS = 2 - |gi - gj| scaled to [0, 1]
                    ibs_sum += (2.0 - abs(gi - gj)) / 2.0
                    n_valid += 1
                end
            end

            ibs[i, j] = n_valid > 0 ? ibs_sum / n_valid : 0.0
            ibs[j, i] = ibs[i, j]
        end
    end

    return ibs
end

"""
    expected_kinship(relationship::String) -> Float64

Return expected kinship coefficient for a given relationship.

# Arguments
- `relationship`: Relationship type

# Returns
- Expected kinship coefficient
"""
function expected_kinship(relationship::String)::Float64
    relationships = Dict(
        "identical" => 0.5,
        "mz_twin" => 0.5,
        "parent_offspring" => 0.25,
        "full_sibling" => 0.25,
        "half_sibling" => 0.125,
        "avuncular" => 0.125,
        "grandparent" => 0.125,
        "first_cousin" => 0.0625,
        "half_first_cousin" => 0.03125,
        "second_cousin" => 0.015625,
        "unrelated" => 0.0
    )

    return get(relationships, lowercase(relationship), NaN)
end

"""
    infer_relationship(kinship::Float64) -> String

Infer relationship from kinship coefficient.

# Arguments
- `kinship`: Kinship coefficient

# Returns
- Inferred relationship
"""
function infer_relationship(kinship::Float64)::String
    if isnan(kinship)
        return "unknown"
    elseif kinship > 0.354  # > (0.25 + 0.5) / 2
        return "identical/MZ_twin"
    elseif kinship > 0.1875  # > (0.125 + 0.25) / 2
        return "parent_offspring/full_sibling"
    elseif kinship > 0.09375  # > (0.0625 + 0.125) / 2
        return "second_degree"  # half-sib, avuncular, grandparent
    elseif kinship > 0.0442  # > (0.03125 + 0.0625) / 2
        return "first_cousin"
    elseif kinship > 0.022
        return "second_cousin"
    else
        return "unrelated"
    end
end

"""
    identify_duplicates(kinship::Matrix{Float64}; threshold::Float64=0.354) -> Vector{Tuple{Int, Int}}

Identify duplicate samples (MZ twins or sample duplicates).

# Arguments
- `kinship`: Kinship matrix
- `threshold`: Kinship threshold for duplicates

# Returns
- Vector of (i, j) pairs of duplicate samples
"""
function identify_duplicates(kinship::Matrix{Float64}; threshold::Float64=0.354)::Vector{Tuple{Int, Int}}
    duplicates = Tuple{Int, Int}[]
    n = size(kinship, 1)

    for i in 1:n
        for j in (i+1):n
            if kinship[i, j] > threshold
                push!(duplicates, (i, j))
            end
        end
    end

    return duplicates
end

"""
    identify_first_degree(kinship::Matrix{Float64}; threshold::Float64=0.1875) -> Vector{Tuple{Int, Int, Float64}}

Identify first-degree relatives.

# Arguments
- `kinship`: Kinship matrix
- `threshold`: Kinship threshold for first-degree

# Returns
- Vector of (i, j, kinship) for first-degree pairs
"""
function identify_first_degree(kinship::Matrix{Float64};
                               threshold::Float64=0.1875)::Vector{Tuple{Int, Int, Float64}}
    pairs = Tuple{Int, Int, Float64}[]
    n = size(kinship, 1)

    for i in 1:n
        for j in (i+1):n
            k = kinship[i, j]
            if k > threshold && k < 0.354  # Between first-degree and duplicate
                push!(pairs, (i, j, k))
            end
        end
    end

    return pairs
end

"""
    construct_kinship_from_pedigree(pedigrees::Vector{Pedigree}) -> Matrix{Float64}

Construct theoretical kinship matrix from pedigree information.

# Arguments
- `pedigrees`: Vector of pedigrees

# Returns
- Expected kinship matrix based on pedigree
"""
function construct_kinship_from_pedigree(pedigrees)::Matrix{Float64}
    # Collect all individuals
    all_individuals = String[]
    for ped in pedigrees
        for ind in ped.individuals
            push!(all_individuals, ind.id)
        end
    end

    n = length(all_individuals)
    kinship = zeros(n, n)

    # Set diagonal (self-kinship = 0.5)
    for i in 1:n
        kinship[i, i] = 0.5
    end

    # Set kinship based on pedigree relationships
    for ped in pedigrees
        for ind in ped.individuals
            i = findfirst(==(ind.id), all_individuals)
            i === nothing && continue

            # Parent-offspring kinship
            if ind.father_id != "0"
                j = findfirst(==(ind.father_id), all_individuals)
                if j !== nothing
                    kinship[i, j] = 0.25
                    kinship[j, i] = 0.25
                end
            end
            if ind.mother_id != "0"
                j = findfirst(==(ind.mother_id), all_individuals)
                if j !== nothing
                    kinship[i, j] = 0.25
                    kinship[j, i] = 0.25
                end
            end
        end

        # Full siblings
        for ind1 in ped.individuals
            for ind2 in ped.individuals
                ind1.id == ind2.id && continue

                if ind1.father_id == ind2.father_id && ind1.father_id != "0" &&
                   ind1.mother_id == ind2.mother_id && ind1.mother_id != "0"
                    i = findfirst(==(ind1.id), all_individuals)
                    j = findfirst(==(ind2.id), all_individuals)
                    if i !== nothing && j !== nothing
                        kinship[i, j] = 0.25
                        kinship[j, i] = 0.25
                    end
                end
            end
        end
    end

    return kinship
end

"""
    kinship_qc(observed::Matrix{Float64}, expected::Matrix{Float64};
               tolerance::Float64=0.1) -> Dict{String, Any}

Compare observed and expected kinship matrices.

# Arguments
- `observed`: Observed kinship from genotypes
- `expected`: Expected kinship from pedigree
- `tolerance`: Tolerance for discrepancy

# Returns
- QC summary
"""
function kinship_qc(observed::Matrix{Float64}, expected::Matrix{Float64};
                    tolerance::Float64=0.1)::Dict{String, Any}
    n = size(observed, 1)
    discrepancies = Tuple{Int, Int, Float64, Float64}[]

    for i in 1:n
        for j in (i+1):n
            diff = abs(observed[i, j] - expected[i, j])
            if diff > tolerance
                push!(discrepancies, (i, j, expected[i, j], observed[i, j]))
            end
        end
    end

    # Correlation
    obs_vec = [observed[i, j] for i in 1:n for j in (i+1):n]
    exp_vec = [expected[i, j] for i in 1:n for j in (i+1):n]
    correlation = cor(obs_vec, exp_vec)

    return Dict{String, Any}(
        "n_samples" => n,
        "n_pairs" => n * (n - 1) ÷ 2,
        "n_discrepancies" => length(discrepancies),
        "discrepancies" => discrepancies,
        "correlation" => correlation,
        "passed" => length(discrepancies) < n / 10  # Allow 10% discrepancy
    )
end

