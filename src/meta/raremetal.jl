# ==============================================================================
# RAREMETAL: Meta-Analysis for Rare Variant Association Studies
# ==============================================================================
#
# Implementation of RAREMETAL methods for rare variant meta-analysis.
# RAREMETAL uses summary statistics and linkage disequilibrium information
# for efficient meta-analysis of rare variants.
#
# Reference: Feng S et al. (2014). RAREMETAL: fast and powerful meta-analysis
# for rare variants. Bioinformatics. 30(21):2857-2859.
#
# Based on: Zeggini & Morris, Chapter 10 - Meta-Analysis
# ==============================================================================

"""
    RareMetalSummary

Summary statistics for RAREMETAL meta-analysis.

# Fields
- `study_id::String`: Study identifier
- `variant_id::String`: Variant identifier
- `chromosome::String`: Chromosome
- `position::Int64`: Position
- `ref_allele::String`: Reference allele
- `alt_allele::String`: Alternative allele
- `u_stat::Float64`: Score statistic
- `v_stat::Float64`: Variance of score
- `maf::Float64`: Minor allele frequency
- `n_samples::Int`: Sample size
"""
struct RareMetalSummary
    study_id::String
    variant_id::String
    chromosome::String
    position::Int64
    ref_allele::String
    alt_allele::String
    u_stat::Float64
    v_stat::Float64
    maf::Float64
    n_samples::Int
end

"""
    RareMetalCovFile

LD/Covariance information for RAREMETAL.

# Fields
- `study_id::String`: Study identifier
- `region_id::String`: Region identifier
- `variant_pairs::Vector{Tuple{String,String}}`: Pairs of variant IDs
- `covariances::Vector{Float64}`: Covariances between pairs
"""
struct RareMetalCovFile
    study_id::String
    region_id::String
    variant_pairs::Vector{Tuple{String,String}}
    covariances::Vector{Float64}
end

"""
    compute_raremetal_summary(G::Matrix{Float64}, null_model::NullModel;
                               variant_info::Vector{VariantInfo}=VariantInfo[],
                               study_id::String="study") -> Tuple{Vector{RareMetalSummary}, RareMetalCovFile}

Compute RAREMETAL summary statistics from individual-level data.

# Arguments
- `G`: Genotype matrix
- `null_model`: Fitted null model
- `variant_info`: Variant information
- `study_id`: Study identifier

# Returns
- Tuple of summary statistics and covariance information
"""
function compute_raremetal_summary(G::Matrix{Float64}, null_model::NullModel;
                                    variant_info::Vector{VariantInfo}=VariantInfo[],
                                    study_id::String="study")::Tuple{Vector{RareMetalSummary}, RareMetalCovFile}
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

    # Adjust for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    G_adj = P * G_imputed

    # Residuals
    residuals = null_model.residuals

    # Compute summary statistics for each variant
    summaries = RareMetalSummary[]

    for j in 1:n_variants
        g = G_adj[:, j]

        # Score statistic U
        u_stat = g' * residuals

        # Variance V
        if null_model.model_type == :linear
            v_stat = null_model.variance * (g' * g)
        else
            v_stat = g' * Diagonal(null_model.weights) * g
        end

        # MAF
        maf = sum(G_imputed[:, j]) / (2 * n)
        maf = min(maf, 1 - maf)

        # Variant info
        if !isempty(variant_info) && j <= length(variant_info)
            vi = variant_info[j]
            variant_id = vi.id
            chromosome = vi.chromosome
            position = vi.position
            ref_allele = vi.ref
            alt_allele = vi.alt
        else
            variant_id = "var_$j"
            chromosome = "chr1"
            position = j * 1000
            ref_allele = "A"
            alt_allele = "G"
        end

        push!(summaries, RareMetalSummary(
            study_id, variant_id, chromosome, position,
            ref_allele, alt_allele, u_stat, v_stat, maf, n
        ))
    end

    # Compute covariance matrix
    variant_pairs = Tuple{String,String}[]
    covariances = Float64[]

    for i in 1:n_variants
        for j in (i+1):n_variants
            gi = G_adj[:, i]
            gj = G_adj[:, j]

            if null_model.model_type == :linear
                cov = null_model.variance * (gi' * gj)
            else
                cov = gi' * Diagonal(null_model.weights) * gj
            end

            vid_i = summaries[i].variant_id
            vid_j = summaries[j].variant_id

            push!(variant_pairs, (vid_i, vid_j))
            push!(covariances, cov)
        end
    end

    cov_file = RareMetalCovFile(study_id, "region", variant_pairs, covariances)

    return (summaries, cov_file)
end

"""
    raremetal_single_variant(summaries::Vector{RareMetalSummary};
                              variant_id::String) -> MetaAnalysisResult

Single variant meta-analysis using RAREMETAL approach.

# Arguments
- `summaries`: Summary statistics from all studies
- `variant_id`: Variant to analyze

# Returns
- `MetaAnalysisResult`: Meta-analysis result
"""
function raremetal_single_variant(summaries::Vector{RareMetalSummary};
                                   variant_id::String)::MetaAnalysisResult
    # Filter to target variant
    variant_summaries = filter(s -> s.variant_id == variant_id, summaries)

    if isempty(variant_summaries)
        return MetaAnalysisResult(
            test_name = "RAREMETAL_SingleVar",
            region_id = variant_id,
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    # Aggregate U and V
    u_total = sum(s.u_stat for s in variant_summaries)
    v_total = sum(s.v_stat for s in variant_summaries)
    n_total = sum(s.n_samples for s in variant_summaries)

    if v_total <= 0
        return MetaAnalysisResult(
            test_name = "RAREMETAL_SingleVar",
            region_id = variant_id,
            statistic = NaN,
            pvalue = NaN,
            n_studies = length(variant_summaries)
        )
    end

    # Test statistic
    z = u_total / sqrt(v_total)
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z)))

    # Effect size
    beta = u_total / v_total
    se = 1.0 / sqrt(v_total)

    # Study-specific estimates for heterogeneity
    study_betas = Float64[]
    study_ses = Float64[]

    for s in variant_summaries
        if s.v_stat > 0
            push!(study_betas, s.u_stat / s.v_stat)
            push!(study_ses, 1.0 / sqrt(s.v_stat))
        end
    end

    # Heterogeneity
    i_squared, q_stat, q_pvalue = compute_heterogeneity(study_betas, study_ses)

    MetaAnalysisResult(
        test_name = "RAREMETAL_SingleVar",
        region_id = variant_id,
        statistic = z^2,
        pvalue = pvalue,
        beta_meta = beta,
        se_meta = se,
        n_studies = length(variant_summaries),
        n_variants = 1,
        n_samples_total = n_total,
        i_squared = i_squared,
        q_statistic = q_stat,
        q_pvalue = q_pvalue,
        study_betas = study_betas,
        study_ses = study_ses,
        parameters = Dict{String,Any}(
            "method" => "RAREMETAL_single_variant",
            "z_score" => z
        )
    )
end

"""
    raremetal_burden(summaries::Dict{String, Vector{RareMetalSummary}},
                      cov_files::Dict{String, RareMetalCovFile};
                      region_variants::Vector{String},
                      weights::Vector{Float64}=Float64[]) -> MetaAnalysisResult

RAREMETAL burden test combining multiple variants.

# Arguments
- `summaries`: Study-indexed summary statistics
- `cov_files`: Study-indexed covariance information
- `region_variants`: Variants in the region
- `weights`: Variant weights

# Returns
- `MetaAnalysisResult`: Burden test result
"""
function raremetal_burden(summaries::Dict{String, Vector{RareMetalSummary}},
                           cov_files::Dict{String, RareMetalCovFile};
                           region_variants::Vector{String},
                           weights::Vector{Float64}=Float64[])::MetaAnalysisResult
    n_variants = length(region_variants)

    if n_variants == 0
        return MetaAnalysisResult(
            test_name = "RAREMETAL_Burden",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    # Weights
    w = isempty(weights) ? ones(n_variants) : weights

    # Create variant index mapping
    var_idx = Dict(v => i for (i, v) in enumerate(region_variants))

    # Aggregate U and V across studies
    u_total = zeros(n_variants)
    v_total = zeros(n_variants, n_variants)
    n_total = 0
    n_studies = 0

    for (study_id, study_summaries) in summaries
        # Build U vector for this study
        u_study = zeros(n_variants)
        v_diag = zeros(n_variants)
        study_n = 0

        for s in study_summaries
            if haskey(var_idx, s.variant_id)
                i = var_idx[s.variant_id]
                u_study[i] = s.u_stat
                v_diag[i] = s.v_stat
                study_n = max(study_n, s.n_samples)
            end
        end

        # Build covariance matrix
        v_study = diagm(v_diag)

        if haskey(cov_files, study_id)
            cov_file = cov_files[study_id]
            for (idx, (vi, vj)) in enumerate(cov_file.variant_pairs)
                if haskey(var_idx, vi) && haskey(var_idx, vj)
                    i = var_idx[vi]
                    j = var_idx[vj]
                    cov = cov_file.covariances[idx]
                    v_study[i, j] = cov
                    v_study[j, i] = cov
                end
            end
        end

        u_total .+= u_study
        v_total .+= v_study
        n_total += study_n
        n_studies += 1
    end

    # Burden statistics
    burden_u = sum(w .* u_total)
    burden_v = w' * v_total * w

    if burden_v <= 0
        return MetaAnalysisResult(
            test_name = "RAREMETAL_Burden",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_studies = n_studies
        )
    end

    # Test
    z = burden_u / sqrt(burden_v)
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z)))

    # Effect size
    beta = burden_u / burden_v
    se = 1.0 / sqrt(burden_v)

    MetaAnalysisResult(
        test_name = "RAREMETAL_Burden",
        region_id = "region",
        statistic = z^2,
        pvalue = pvalue,
        beta_meta = beta,
        se_meta = se,
        n_studies = n_studies,
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "RAREMETAL_burden",
            "z_score" => z
        )
    )
end

"""
    raremetal_skat(summaries::Dict{String, Vector{RareMetalSummary}},
                    cov_files::Dict{String, RareMetalCovFile};
                    region_variants::Vector{String},
                    weights::Vector{Float64}=Float64[]) -> MetaAnalysisResult

RAREMETAL SKAT meta-analysis.

# Arguments
- `summaries`: Study-indexed summary statistics
- `cov_files`: Study-indexed covariance information
- `region_variants`: Variants in the region
- `weights`: Variant weights

# Returns
- `MetaAnalysisResult`: SKAT result
"""
function raremetal_skat(summaries::Dict{String, Vector{RareMetalSummary}},
                         cov_files::Dict{String, RareMetalCovFile};
                         region_variants::Vector{String},
                         weights::Vector{Float64}=Float64[])::MetaAnalysisResult
    n_variants = length(region_variants)

    if n_variants == 0
        return MetaAnalysisResult(
            test_name = "RAREMETAL_SKAT",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    var_idx = Dict(v => i for (i, v) in enumerate(region_variants))

    # Aggregate
    u_total = zeros(n_variants)
    v_total = zeros(n_variants, n_variants)
    n_total = 0
    n_studies = 0

    # Collect MAFs for weights
    maf_sums = zeros(n_variants)
    maf_counts = zeros(n_variants)

    for (study_id, study_summaries) in summaries
        u_study = zeros(n_variants)
        v_diag = zeros(n_variants)
        study_n = 0

        for s in study_summaries
            if haskey(var_idx, s.variant_id)
                i = var_idx[s.variant_id]
                u_study[i] = s.u_stat
                v_diag[i] = s.v_stat
                study_n = max(study_n, s.n_samples)
                maf_sums[i] += s.maf * s.n_samples
                maf_counts[i] += s.n_samples
            end
        end

        v_study = diagm(v_diag)

        if haskey(cov_files, study_id)
            cov_file = cov_files[study_id]
            for (idx, (vi, vj)) in enumerate(cov_file.variant_pairs)
                if haskey(var_idx, vi) && haskey(var_idx, vj)
                    i = var_idx[vi]
                    j = var_idx[vj]
                    cov = cov_file.covariances[idx]
                    v_study[i, j] = cov
                    v_study[j, i] = cov
                end
            end
        end

        u_total .+= u_study
        v_total .+= v_study
        n_total += study_n
        n_studies += 1
    end

    # Compute weights from pooled MAFs
    pooled_mafs = maf_sums ./ max.(maf_counts, 1)
    w = isempty(weights) ? beta_weights(pooled_mafs) : weights

    W = Diagonal(w)

    # SKAT Q statistic
    Q = u_total' * W * u_total

    # Covariance under null
    V = W * v_total * W

    # P-value
    eigenvalues = eigvals(Symmetric(V))
    eigenvalues = filter(λ -> λ > 1e-10, eigenvalues)

    if isempty(eigenvalues)
        return MetaAnalysisResult(
            test_name = "RAREMETAL_SKAT",
            region_id = "region",
            statistic = Q,
            pvalue = NaN,
            n_studies = n_studies
        )
    end

    pvalue = liu_pvalue(Q, eigenvalues)

    MetaAnalysisResult(
        test_name = "RAREMETAL_SKAT",
        region_id = "region",
        statistic = Q,
        pvalue = pvalue,
        beta_meta = NaN,
        se_meta = NaN,
        n_studies = n_studies,
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}("method" => "RAREMETAL_SKAT")
    )
end

"""
    raremetal_vt(summaries::Dict{String, Vector{RareMetalSummary}},
                  cov_files::Dict{String, RareMetalCovFile};
                  region_variants::Vector{String},
                  n_perm::Int=1000) -> MetaAnalysisResult

RAREMETAL Variable Threshold meta-analysis.

# Arguments
- `summaries`: Study-indexed summary statistics
- `cov_files`: Study-indexed covariance information
- `region_variants`: Variants in the region
- `n_perm`: Number of permutations

# Returns
- `MetaAnalysisResult`: VT result
"""
function raremetal_vt(summaries::Dict{String, Vector{RareMetalSummary}},
                       cov_files::Dict{String, RareMetalCovFile};
                       region_variants::Vector{String},
                       n_perm::Int=1000)::MetaAnalysisResult
    n_variants = length(region_variants)

    if n_variants == 0
        return MetaAnalysisResult(
            test_name = "RAREMETAL_VT",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    var_idx = Dict(v => i for (i, v) in enumerate(region_variants))

    # Aggregate and compute pooled MAFs
    u_total = zeros(n_variants)
    v_total = zeros(n_variants, n_variants)
    maf_sums = zeros(n_variants)
    maf_counts = zeros(n_variants)
    n_total = 0
    n_studies = 0

    for (study_id, study_summaries) in summaries
        u_study = zeros(n_variants)
        v_diag = zeros(n_variants)
        study_n = 0

        for s in study_summaries
            if haskey(var_idx, s.variant_id)
                i = var_idx[s.variant_id]
                u_study[i] = s.u_stat
                v_diag[i] = s.v_stat
                study_n = max(study_n, s.n_samples)
                maf_sums[i] += s.maf * s.n_samples
                maf_counts[i] += s.n_samples
            end
        end

        v_study = diagm(v_diag)

        if haskey(cov_files, study_id)
            cov_file = cov_files[study_id]
            for (idx, (vi, vj)) in enumerate(cov_file.variant_pairs)
                if haskey(var_idx, vi) && haskey(var_idx, vj)
                    i = var_idx[vi]
                    j = var_idx[vj]
                    cov = cov_file.covariances[idx]
                    v_study[i, j] = cov
                    v_study[j, i] = cov
                end
            end
        end

        u_total .+= u_study
        v_total .+= v_study
        n_total += study_n
        n_studies += 1
    end

    # Pooled MAFs and thresholds
    pooled_mafs = maf_sums ./ max.(maf_counts, 1)
    unique_mafs = sort(unique(filter(m -> m > 0, pooled_mafs)))

    if isempty(unique_mafs)
        return MetaAnalysisResult(
            test_name = "RAREMETAL_VT",
            region_id = "region",
            statistic = NaN,
            pvalue = NaN,
            n_studies = n_studies
        )
    end

    # Compute z-scores at each threshold
    z_scores = Float64[]

    for thresh in unique_mafs
        selected = pooled_mafs .<= thresh
        if !any(selected)
            push!(z_scores, 0.0)
            continue
        end

        w = Float64.(selected)
        burden_u = sum(w .* u_total)
        burden_v = w' * v_total * w

        if burden_v <= 0
            push!(z_scores, 0.0)
        else
            push!(z_scores, burden_u / sqrt(burden_v))
        end
    end

    # Maximum |z|
    max_z = maximum(abs.(z_scores))
    best_idx = argmax(abs.(z_scores))
    best_threshold = unique_mafs[best_idx]

    # Permutation-based p-value
    # Simulate from multivariate normal with covariance v_total
    v_sqrt = try
        cholesky(Symmetric(v_total)).L
    catch
        # Regularize
        v_reg = v_total + 1e-6 * I
        cholesky(Symmetric(v_reg)).L
    end

    n_extreme = 0
    for _ in 1:n_perm
        u_sim = v_sqrt * randn(n_variants)

        z_sim = Float64[]
        for thresh in unique_mafs
            selected = pooled_mafs .<= thresh
            if !any(selected)
                push!(z_sim, 0.0)
                continue
            end

            w = Float64.(selected)
            burden_u = sum(w .* u_sim)
            burden_v = w' * v_total * w

            if burden_v <= 0
                push!(z_sim, 0.0)
            else
                push!(z_sim, burden_u / sqrt(burden_v))
            end
        end

        if maximum(abs.(z_sim)) >= max_z
            n_extreme += 1
        end
    end

    pvalue = (n_extreme + 1) / (n_perm + 1)

    MetaAnalysisResult(
        test_name = "RAREMETAL_VT",
        region_id = "region",
        statistic = max_z^2,
        pvalue = pvalue,
        beta_meta = NaN,
        se_meta = NaN,
        n_studies = n_studies,
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "RAREMETAL_VT",
            "best_threshold" => best_threshold,
            "n_thresholds" => length(unique_mafs),
            "n_perm" => n_perm
        )
    )
end

"""
    write_raremetal_files(summaries::Vector{RareMetalSummary},
                           cov_file::RareMetalCovFile,
                           output_prefix::String)

Write RAREMETAL-compatible output files.

# Arguments
- `summaries`: Summary statistics
- `cov_file`: Covariance information
- `output_prefix`: Output file prefix
"""
function write_raremetal_files(summaries::Vector{RareMetalSummary},
                                cov_file::RareMetalCovFile,
                                output_prefix::String)
    # Write summary statistics
    summary_file = output_prefix * ".summary.txt"
    open(summary_file, "w") do io
        println(io, "#CHROM\tPOS\tREF\tALT\tN\tAF\tU_STAT\tV_STAT")
        for s in summaries
            println(io, join([
                s.chromosome, s.position, s.ref_allele, s.alt_allele,
                s.n_samples, s.maf, s.u_stat, s.v_stat
            ], '\t'))
        end
    end

    # Write covariance file
    cov_output = output_prefix * ".cov.txt"
    open(cov_output, "w") do io
        println(io, "#VAR1\tVAR2\tCOV")
        for (idx, (v1, v2)) in enumerate(cov_file.variant_pairs)
            println(io, "$v1\t$v2\t$(cov_file.covariances[idx])")
        end
    end
end

"""
    load_raremetal_files(summary_file::String, cov_file::String;
                          study_id::String="study") -> Tuple{Vector{RareMetalSummary}, RareMetalCovFile}

Load RAREMETAL summary and covariance files.

# Arguments
- `summary_file`: Path to summary statistics file
- `cov_file`: Path to covariance file
- `study_id`: Study identifier

# Returns
- Tuple of summaries and covariance file
"""
function load_raremetal_files(summary_file::String, cov_file::String;
                               study_id::String="study")::Tuple{Vector{RareMetalSummary}, RareMetalCovFile}
    summaries = RareMetalSummary[]

    # Load summaries
    open(summary_file, "r") do io
        for line in eachline(io)
            startswith(line, "#") && continue
            isempty(strip(line)) && continue

            parts = split(line, '\t')
            if length(parts) >= 8
                push!(summaries, RareMetalSummary(
                    study_id,
                    "$(parts[1]):$(parts[2]):$(parts[3]):$(parts[4])",
                    parts[1],
                    parse(Int64, parts[2]),
                    parts[3],
                    parts[4],
                    parse(Float64, parts[7]),  # U_STAT
                    parse(Float64, parts[8]),  # V_STAT
                    parse(Float64, parts[6]),  # AF
                    parse(Int, parts[5])       # N
                ))
            end
        end
    end

    # Load covariances
    variant_pairs = Tuple{String,String}[]
    covariances = Float64[]

    open(cov_file, "r") do io
        for line in eachline(io)
            startswith(line, "#") && continue
            isempty(strip(line)) && continue

            parts = split(line, '\t')
            if length(parts) >= 3
                push!(variant_pairs, (parts[1], parts[2]))
                push!(covariances, parse(Float64, parts[3]))
            end
        end
    end

    cov = RareMetalCovFile(study_id, "region", variant_pairs, covariances)

    return (summaries, cov)
end

