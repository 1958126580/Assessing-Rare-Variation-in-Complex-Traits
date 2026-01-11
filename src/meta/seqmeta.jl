# ==============================================================================
# seqMeta: Score-based Meta-Analysis for Rare Variants
# ==============================================================================
#
# Implementation of seqMeta methods for rare variant meta-analysis using
# summary statistics. This approach aggregates score statistics across studies.
#
# Reference: Voorman A, Lumley T, McKnight B, Rice K. (2012). Behavior of QQ-Plots
# and Genomic Control in Studies of Gene-Environment Interaction.
#
# Based on: Zeggini & Morris, Chapter 10 - Meta-Analysis of Rare Variants
# ==============================================================================

"""
    SeqMetaStudy

Summary statistics from a single study for seqMeta analysis.

# Fields
- `study_id::String`: Study identifier
- `region_id::String`: Region/gene identifier
- `score::Vector{Float64}`: Score statistics for each variant
- `covariance::Matrix{Float64}`: Covariance matrix of scores
- `n_samples::Int`: Sample size
- `n_variants::Int`: Number of variants
- `mafs::Vector{Float64}`: Minor allele frequencies
- `variant_ids::Vector{String}`: Variant identifiers
"""
struct SeqMetaStudy
    study_id::String
    region_id::String
    score::Vector{Float64}
    covariance::Matrix{Float64}
    n_samples::Int
    n_variants::Int
    mafs::Vector{Float64}
    variant_ids::Vector{String}
end

"""
    compute_seqmeta_summary(G::Matrix{Float64}, null_model::NullModel;
                             region_id::String="region",
                             study_id::String="study") -> SeqMetaStudy

Compute summary statistics for seqMeta from individual-level data.

# Arguments
- `G`: Genotype matrix (n_samples × n_variants)
- `null_model`: Fitted null model
- `region_id`: Region identifier
- `study_id`: Study identifier

# Returns
- `SeqMetaStudy`: Summary statistics for meta-analysis

# Method
Computes:
- Score vector: U = G'(Y - μ)
- Covariance: V = G'WG where W is variance matrix
"""
function compute_seqmeta_summary(G::Matrix{Float64}, null_model::NullModel;
                                  region_id::String="region",
                                  study_id::String="study")::SeqMetaStudy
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

    # Adjust genotypes for covariates
    X = null_model.X
    P = Matrix{Float64}(I, n, n) - X * pinv(X' * X) * X'
    G_adj = P * G_imputed

    # Score statistics
    residuals = null_model.residuals
    score = G_adj' * residuals

    # Covariance matrix
    if null_model.model_type == :linear
        variance = null_model.variance
        covariance = variance * (G_adj' * G_adj)
    else
        W = Diagonal(null_model.weights)
        covariance = G_adj' * W * G_adj
    end

    # Ensure positive definiteness
    covariance = (covariance + covariance') / 2
    min_eig = minimum(eigvals(Symmetric(covariance)))
    if min_eig < 1e-10
        covariance += Matrix{Float64}(I, n_variants, n_variants) * (1e-10 - min_eig)
    end

    SeqMetaStudy(
        study_id = study_id,
        region_id = region_id,
        score = score,
        covariance = covariance,
        n_samples = n,
        n_variants = n_variants,
        mafs = mafs,
        variant_ids = ["var_$j" for j in 1:n_variants]
    )
end

"""
    seqmeta_burden(studies::Vector{SeqMetaStudy};
                    weights::Vector{Float64}=Float64[]) -> MetaAnalysisResult

Meta-analysis burden test using seqMeta approach.

Combines score statistics across studies for burden test.

# Arguments
- `studies`: Vector of study summary statistics
- `weights`: Variant weights

# Returns
- `MetaAnalysisResult`: Combined meta-analysis result

# Method
1. Aggregate scores: U_meta = Σ U_k
2. Aggregate covariances: V_meta = Σ V_k
3. Compute burden test statistic
"""
function seqmeta_burden(studies::Vector{SeqMetaStudy};
                         weights::Vector{Float64}=Float64[])::MetaAnalysisResult
    if isempty(studies)
        return MetaAnalysisResult(
            test_name = "seqMeta_Burden",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    # Get common region_id
    region_id = studies[1].region_id

    # Aggregate scores and covariances
    n_variants = studies[1].n_variants

    # Initialize with first study
    score_total = copy(studies[1].score)
    cov_total = copy(studies[1].covariance)
    n_total = studies[1].n_samples

    for study in studies[2:end]
        if study.n_variants != n_variants
            @warn "Study $(study.study_id) has different number of variants, skipping"
            continue
        end
        score_total .+= study.score
        cov_total .+= study.covariance
        n_total += study.n_samples
    end

    # Determine weights
    w = if isempty(weights)
        ones(n_variants)
    else
        weights
    end

    # Burden statistics
    burden_score = sum(w .* score_total)
    burden_variance = w' * cov_total * w

    if burden_variance <= 0
        return MetaAnalysisResult(
            test_name = "seqMeta_Burden",
            region_id = region_id,
            statistic = NaN,
            pvalue = NaN,
            n_studies = length(studies)
        )
    end

    # Test statistic
    z = burden_score / sqrt(burden_variance)
    pvalue = 2.0 * (1.0 - cdf(Normal(), abs(z)))

    # Effect size estimate
    beta_meta = burden_score / sum(w .* diag(cov_total) .* w)
    se_meta = sqrt(1.0 / sum(w .* diag(cov_total) .* w))

    MetaAnalysisResult(
        test_name = "seqMeta_Burden",
        region_id = region_id,
        statistic = z^2,
        pvalue = pvalue,
        beta_meta = beta_meta,
        se_meta = se_meta,
        n_studies = length(studies),
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "seqMeta_burden",
            "z_score" => z
        )
    )
end

"""
    seqmeta_skat(studies::Vector{SeqMetaStudy};
                  weights::Vector{Float64}=Float64[],
                  method::Symbol=:liu) -> MetaAnalysisResult

Meta-analysis SKAT using seqMeta approach.

# Arguments
- `studies`: Vector of study summary statistics
- `weights`: Variant weights
- `method`: P-value computation method (:davies, :liu)

# Returns
- `MetaAnalysisResult`: Combined SKAT result
"""
function seqmeta_skat(studies::Vector{SeqMetaStudy};
                       weights::Vector{Float64}=Float64[],
                       method::Symbol=:liu)::MetaAnalysisResult
    if isempty(studies)
        return MetaAnalysisResult(
            test_name = "seqMeta_SKAT",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    region_id = studies[1].region_id
    n_variants = studies[1].n_variants

    # Aggregate
    score_total = copy(studies[1].score)
    cov_total = copy(studies[1].covariance)
    n_total = studies[1].n_samples

    for study in studies[2:end]
        if study.n_variants != n_variants
            continue
        end
        score_total .+= study.score
        cov_total .+= study.covariance
        n_total += study.n_samples
    end

    # Weights
    w = if isempty(weights)
        # Use pooled MAFs for beta weights
        pooled_mafs = zeros(n_variants)
        total_alleles = 0
        for study in studies
            pooled_mafs .+= study.mafs .* study.n_samples
            total_alleles += study.n_samples
        end
        pooled_mafs ./= total_alleles
        beta_weights(pooled_mafs)
    else
        weights
    end

    W = Diagonal(w)

    # SKAT Q statistic
    Q = score_total' * W * score_total

    # Covariance of Q under null
    V = W * cov_total * W

    # Compute p-value
    eigenvalues = eigvals(Symmetric(V))
    eigenvalues = filter(λ -> λ > 1e-10, eigenvalues)

    if isempty(eigenvalues)
        return MetaAnalysisResult(
            test_name = "seqMeta_SKAT",
            region_id = region_id,
            statistic = Q,
            pvalue = NaN,
            n_studies = length(studies)
        )
    end

    pvalue = if method == :davies
        davies_pvalue(Q, eigenvalues)
    else
        liu_pvalue(Q, eigenvalues)
    end

    MetaAnalysisResult(
        test_name = "seqMeta_SKAT",
        region_id = region_id,
        statistic = Q,
        pvalue = pvalue,
        beta_meta = NaN,
        se_meta = NaN,
        n_studies = length(studies),
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "seqMeta_SKAT",
            "pvalue_method" => string(method)
        )
    )
end

"""
    seqmeta_skat_o(studies::Vector{SeqMetaStudy};
                    weights::Vector{Float64}=Float64[],
                    rho_values::Vector{Float64}=Float64[]) -> MetaAnalysisResult

Meta-analysis SKAT-O using seqMeta approach.

# Arguments
- `studies`: Vector of study summary statistics
- `weights`: Variant weights
- `rho_values`: Rho grid for optimization

# Returns
- `MetaAnalysisResult`: Combined SKAT-O result
"""
function seqmeta_skat_o(studies::Vector{SeqMetaStudy};
                         weights::Vector{Float64}=Float64[],
                         rho_values::Vector{Float64}=Float64[])::MetaAnalysisResult
    if isempty(studies)
        return MetaAnalysisResult(
            test_name = "seqMeta_SKAT-O",
            region_id = "combined",
            statistic = NaN,
            pvalue = NaN,
            n_studies = 0
        )
    end

    region_id = studies[1].region_id
    n_variants = studies[1].n_variants

    # Aggregate
    score_total = copy(studies[1].score)
    cov_total = copy(studies[1].covariance)
    n_total = studies[1].n_samples

    for study in studies[2:end]
        if study.n_variants != n_variants
            continue
        end
        score_total .+= study.score
        cov_total .+= study.covariance
        n_total += study.n_samples
    end

    # Weights
    w = if isempty(weights)
        pooled_mafs = zeros(n_variants)
        total_alleles = 0
        for study in studies
            pooled_mafs .+= study.mafs .* study.n_samples
            total_alleles += study.n_samples
        end
        pooled_mafs ./= total_alleles
        beta_weights(pooled_mafs)
    else
        weights
    end

    W = Diagonal(w)

    # Default rho grid
    rhos = isempty(rho_values) ? [0.0, 0.1, 0.2, 0.5, 0.8, 1.0] : rho_values

    # Compute Q and p-value for each rho
    best_pvalue = 1.0
    best_rho = 0.0
    best_Q = 0.0

    for ρ in rhos
        # SKAT-O kernel: (1-ρ)W + ρ*w*w'
        R = (1 - ρ) * W + ρ * (w * w')
        Q = score_total' * R * score_total
        V = R * cov_total * R

        eigenvalues = eigvals(Symmetric(V))
        eigenvalues = filter(λ -> λ > 1e-10, eigenvalues)

        if !isempty(eigenvalues)
            pval = liu_pvalue(Q, eigenvalues)
            if pval < best_pvalue
                best_pvalue = pval
                best_rho = ρ
                best_Q = Q
            end
        end
    end

    # Adjust for multiple rho testing (Lee et al. correction)
    n_rho = length(rhos)
    adjusted_pvalue = min(1.0, best_pvalue * n_rho / 2)  # Conservative Bonferroni-like

    MetaAnalysisResult(
        test_name = "seqMeta_SKAT-O",
        region_id = region_id,
        statistic = best_Q,
        pvalue = adjusted_pvalue,
        beta_meta = NaN,
        se_meta = NaN,
        n_studies = length(studies),
        n_variants = n_variants,
        n_samples_total = n_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "seqMeta_SKAT-O",
            "optimal_rho" => best_rho,
            "unadjusted_pvalue" => best_pvalue
        )
    )
end

"""
    seqmeta_combined(studies::Vector{SeqMetaStudy};
                      weights::Vector{Float64}=Float64[]) -> MetaAnalysisResult

Combined seqMeta analysis using ACAT to combine burden and SKAT.

# Arguments
- `studies`: Vector of study summary statistics
- `weights`: Variant weights

# Returns
- `MetaAnalysisResult`: Combined result
"""
function seqmeta_combined(studies::Vector{SeqMetaStudy};
                           weights::Vector{Float64}=Float64[])::MetaAnalysisResult
    # Run both burden and SKAT
    burden_result = seqmeta_burden(studies, weights=weights)
    skat_result = seqmeta_skat(studies, weights=weights)

    pvalues = Float64[]
    test_names = String[]

    if !isnan(burden_result.pvalue) && burden_result.pvalue > 0
        push!(pvalues, burden_result.pvalue)
        push!(test_names, "Burden")
    end

    if !isnan(skat_result.pvalue) && skat_result.pvalue > 0
        push!(pvalues, skat_result.pvalue)
        push!(test_names, "SKAT")
    end

    if isempty(pvalues)
        return MetaAnalysisResult(
            test_name = "seqMeta_Combined",
            region_id = burden_result.region_id,
            statistic = NaN,
            pvalue = NaN,
            n_studies = length(studies)
        )
    end

    # Combine using ACAT
    combined = acat(pvalues)

    MetaAnalysisResult(
        test_name = "seqMeta_Combined",
        region_id = burden_result.region_id,
        statistic = combined.statistic,
        pvalue = combined.pvalue,
        beta_meta = burden_result.beta_meta,
        se_meta = burden_result.se_meta,
        n_studies = length(studies),
        n_variants = burden_result.n_variants,
        n_samples_total = burden_result.n_samples_total,
        i_squared = NaN,
        q_statistic = NaN,
        q_pvalue = NaN,
        study_betas = Float64[],
        study_ses = Float64[],
        parameters = Dict{String,Any}(
            "method" => "seqMeta_Combined",
            "component_tests" => test_names,
            "component_pvalues" => pvalues
        )
    )
end

"""
    run_seqmeta_analysis(study_data::Vector{Tuple{CohortData, GeneRegion}};
                          test_type::Symbol=:combined) -> Dict{String, MetaAnalysisResult}

Run seqMeta analysis across multiple studies for a region.

# Arguments
- `study_data`: Vector of (CohortData, GeneRegion) tuples
- `test_type`: Type of test (:burden, :skat, :skat_o, :combined)

# Returns
- `Dict{String, MetaAnalysisResult}`: Results keyed by region
"""
function run_seqmeta_analysis(study_data::Vector{Tuple{CohortData, GeneRegion}};
                               test_type::Symbol=:combined)::Dict{String, MetaAnalysisResult}
    # Group by region
    region_studies = Dict{String, Vector{SeqMetaStudy}}()

    for (i, (study, gene)) in enumerate(study_data)
        geno = study.genotypes
        pheno = study.phenotype

        # Find variants in gene
        variant_ids = geno isa GenotypeMatrix ? geno.variant_ids :
                      geno isa DosageMatrix ? geno.variant_ids :
                      geno.variant_ids

        in_gene = Int[]
        for (idx, vid) in enumerate(variant_ids)
            parts = split(vid, ':')
            if length(parts) >= 2
                chr = parts[1]
                pos = tryparse(Int64, parts[2])
                if pos !== nothing && chr == gene.chromosome &&
                   gene.start_pos <= pos <= gene.end_pos
                    push!(in_gene, idx)
                end
            end
        end

        if isempty(in_gene)
            continue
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

        # Compute summary statistics
        summary = compute_seqmeta_summary(G, null_model,
                                           region_id=gene.gene_symbol,
                                           study_id="study_$i")

        if !haskey(region_studies, gene.gene_symbol)
            region_studies[gene.gene_symbol] = SeqMetaStudy[]
        end
        push!(region_studies[gene.gene_symbol], summary)
    end

    # Run meta-analysis for each region
    results = Dict{String, MetaAnalysisResult}()

    for (region, studies) in region_studies
        result = if test_type == :burden
            seqmeta_burden(studies)
        elseif test_type == :skat
            seqmeta_skat(studies)
        elseif test_type == :skat_o
            seqmeta_skat_o(studies)
        else
            seqmeta_combined(studies)
        end
        results[region] = result
    end

    return results
end

