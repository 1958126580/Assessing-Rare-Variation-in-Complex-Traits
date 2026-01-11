# ==============================================================================
# Test Results Data Structures
# ==============================================================================
#
# This module defines data structures for storing and reporting results from
# rare variant association tests including single-variant tests, gene-based
# tests, and meta-analyses.
#
# Based on: Zeggini & Morris, Chapters 5-9 - Statistical Methods
# ==============================================================================

"""
    AbstractResult

Abstract supertype for all test result types.
"""
abstract type AbstractResult end

"""
    TestStatistic

Enumeration of test statistic types.
"""
@enum TestStatistic begin
    SCORE = 1
    WALD = 2
    LIKELIHOOD_RATIO = 3
    PERMUTATION = 4
    SADDLEPOINT = 5
end

"""
    TestResult

Result from a single rare variant association test.

# Fields
- `test_name::String`: Name of the test (e.g., "SKAT", "Burden")
- `region_id::String`: Identifier of the tested region/gene
- `statistic::Float64`: Test statistic value
- `pvalue::Float64`: P-value
- `n_variants::Int`: Number of variants tested
- `n_samples::Int`: Number of samples analyzed
- `parameters::Dict{String,Any}`: Test-specific parameters
- `diagnostics::Dict{String,Any}`: Diagnostic information

# Example
```julia
result = TestResult(
    test_name = "SKAT-O",
    region_id = "BRCA1",
    statistic = 12.5,
    pvalue = 0.0001,
    n_variants = 25,
    n_samples = 5000,
    parameters = Dict("rho" => 0.3, "method" => "davies"),
    diagnostics = Dict("convergence" => true)
)
```
"""
struct TestResult <: AbstractResult
    test_name::String
    region_id::String
    statistic::Float64
    pvalue::Float64
    n_variants::Int
    n_samples::Int
    parameters::Dict{String,Any}
    diagnostics::Dict{String,Any}

    function TestResult(test_name, region_id, statistic, pvalue, n_variants, n_samples,
                        parameters, diagnostics)
        # Validate p-value
        (0.0 <= pvalue <= 1.0 || isnan(pvalue)) ||
            throw(ArgumentError("P-value must be in [0, 1]: $pvalue"))
        new(test_name, region_id, statistic, pvalue, n_variants, n_samples,
            parameters, diagnostics)
    end
end

# Convenience constructor
function TestResult(;
    test_name::String,
    region_id::String,
    statistic::Float64,
    pvalue::Float64,
    n_variants::Int=0,
    n_samples::Int=0,
    parameters::Dict{String,Any}=Dict{String,Any}(),
    diagnostics::Dict{String,Any}=Dict{String,Any}()
)
    TestResult(test_name, region_id, statistic, pvalue, n_variants, n_samples,
               parameters, diagnostics)
end

"""
    BurdenResult

Specialized result type for burden tests with effect size information.

# Fields
- `test_name::String`: Name of burden test
- `region_id::String`: Gene/region identifier
- `statistic::Float64`: Test statistic
- `pvalue::Float64`: P-value
- `beta::Float64`: Effect size estimate
- `se::Float64`: Standard error of effect
- `n_variants::Int`: Number of variants
- `n_carriers::Int`: Number of carriers
- `n_samples::Int`: Number of samples
- `maf_burden::Float64`: Combined MAF of burden score
- `parameters::Dict{String,Any}`: Additional parameters

# Example
```julia
result = BurdenResult(
    test_name = "CMC",
    region_id = "APOE",
    statistic = 3.5,
    pvalue = 0.0004,
    beta = 0.25,
    se = 0.07,
    n_variants = 15,
    n_carriers = 120
)
```
"""
struct BurdenResult <: AbstractResult
    test_name::String
    region_id::String
    statistic::Float64
    pvalue::Float64
    beta::Float64
    se::Float64
    n_variants::Int
    n_carriers::Int
    n_samples::Int
    maf_burden::Float64
    parameters::Dict{String,Any}

    function BurdenResult(test_name, region_id, statistic, pvalue, beta, se,
                          n_variants, n_carriers, n_samples, maf_burden, parameters)
        (0.0 <= pvalue <= 1.0 || isnan(pvalue)) ||
            throw(ArgumentError("P-value must be in [0, 1]"))
        new(test_name, region_id, statistic, pvalue, beta, se, n_variants,
            n_carriers, n_samples, maf_burden, parameters)
    end
end

# Convenience constructor
function BurdenResult(;
    test_name::String,
    region_id::String,
    statistic::Float64,
    pvalue::Float64,
    beta::Float64=NaN,
    se::Float64=NaN,
    n_variants::Int=0,
    n_carriers::Int=0,
    n_samples::Int=0,
    maf_burden::Float64=NaN,
    parameters::Dict{String,Any}=Dict{String,Any}()
)
    BurdenResult(test_name, region_id, statistic, pvalue, beta, se, n_variants,
                 n_carriers, n_samples, maf_burden, parameters)
end

"""
    SKATResult

Specialized result type for SKAT family of tests.

# Fields
- `test_name::String`: SKAT variant name (SKAT, SKAT-O, SKAT-CR)
- `region_id::String`: Gene/region identifier
- `Q_statistic::Float64`: SKAT Q statistic
- `pvalue::Float64`: P-value
- `rho::Float64`: Optimal rho (for SKAT-O)
- `pvalue_burden::Float64`: Burden component p-value
- `pvalue_skat::Float64`: SKAT component p-value
- `n_variants::Int`: Number of variants
- `n_samples::Int`: Number of samples
- `kernel::String`: Kernel used
- `method::String`: P-value computation method
- `eigenvalues::Vector{Float64}`: Eigenvalues for diagnostics
- `parameters::Dict{String,Any}`: Additional parameters

# Example
```julia
result = SKATResult(
    test_name = "SKAT-O",
    region_id = "PCSK9",
    Q_statistic = 25.3,
    pvalue = 1.5e-6,
    rho = 0.1,
    n_variants = 30
)
```
"""
struct SKATResult <: AbstractResult
    test_name::String
    region_id::String
    Q_statistic::Float64
    pvalue::Float64
    rho::Float64
    pvalue_burden::Float64
    pvalue_skat::Float64
    n_variants::Int
    n_samples::Int
    kernel::String
    method::String
    eigenvalues::Vector{Float64}
    parameters::Dict{String,Any}

    function SKATResult(test_name, region_id, Q, pvalue, rho, pvalue_burden, pvalue_skat,
                        n_variants, n_samples, kernel, method, eigenvalues, parameters)
        (0.0 <= pvalue <= 1.0 || isnan(pvalue)) ||
            throw(ArgumentError("P-value must be in [0, 1]"))
        new(test_name, region_id, Q, pvalue, rho, pvalue_burden, pvalue_skat,
            n_variants, n_samples, kernel, method, eigenvalues, parameters)
    end
end

# Convenience constructor
function SKATResult(;
    test_name::String="SKAT",
    region_id::String,
    Q_statistic::Float64,
    pvalue::Float64,
    rho::Float64=NaN,
    pvalue_burden::Float64=NaN,
    pvalue_skat::Float64=NaN,
    n_variants::Int=0,
    n_samples::Int=0,
    kernel::String="linear_weighted",
    method::String="davies",
    eigenvalues::Vector{Float64}=Float64[],
    parameters::Dict{String,Any}=Dict{String,Any}()
)
    SKATResult(test_name, region_id, Q_statistic, pvalue, rho, pvalue_burden, pvalue_skat,
               n_variants, n_samples, kernel, method, eigenvalues, parameters)
end

"""
    MetaAnalysisResult

Result from meta-analysis combining multiple studies.

# Fields
- `test_name::String`: Meta-analysis method name
- `region_id::String`: Gene/region identifier
- `statistic::Float64`: Combined test statistic
- `pvalue::Float64`: Meta-analysis p-value
- `beta_meta::Float64`: Meta-analyzed effect size
- `se_meta::Float64`: Standard error of meta effect
- `n_studies::Int`: Number of studies included
- `n_variants::Int`: Number of variants
- `n_samples_total::Int`: Total sample size
- `i_squared::Float64`: I² heterogeneity statistic
- `q_statistic::Float64`: Cochran's Q statistic
- `q_pvalue::Float64`: P-value for heterogeneity
- `study_results::Vector{TestResult}`: Individual study results
- `parameters::Dict{String,Any}`: Additional parameters

# Example
```julia
result = MetaAnalysisResult(
    test_name = "seqMeta_burden",
    region_id = "FTO",
    pvalue = 5e-8,
    beta_meta = 0.15,
    se_meta = 0.025,
    n_studies = 5,
    i_squared = 0.12
)
```
"""
struct MetaAnalysisResult <: AbstractResult
    test_name::String
    region_id::String
    statistic::Float64
    pvalue::Float64
    beta_meta::Float64
    se_meta::Float64
    n_studies::Int
    n_variants::Int
    n_samples_total::Int
    i_squared::Float64
    q_statistic::Float64
    q_pvalue::Float64
    study_results::Vector{<:AbstractResult}
    parameters::Dict{String,Any}
end

# Convenience constructor
function MetaAnalysisResult(;
    test_name::String,
    region_id::String,
    statistic::Float64=NaN,
    pvalue::Float64,
    beta_meta::Float64=NaN,
    se_meta::Float64=NaN,
    n_studies::Int=0,
    n_variants::Int=0,
    n_samples_total::Int=0,
    i_squared::Float64=NaN,
    q_statistic::Float64=NaN,
    q_pvalue::Float64=NaN,
    study_results::Vector{<:AbstractResult}=TestResult[],
    parameters::Dict{String,Any}=Dict{String,Any}()
)
    MetaAnalysisResult(test_name, region_id, statistic, pvalue, beta_meta, se_meta,
                       n_studies, n_variants, n_samples_total, i_squared, q_statistic,
                       q_pvalue, study_results, parameters)
end

"""
    ACATResult

Result from ACAT p-value combination.

# Fields
- `test_name::String`: ACAT variant (ACAT, ACAT-V, ACAT-O)
- `region_id::String`: Gene/region identifier
- `statistic::Float64`: ACAT statistic
- `pvalue::Float64`: Combined p-value
- `component_pvalues::Vector{Float64}`: Input p-values
- `component_weights::Vector{Float64}`: Weights used
- `component_names::Vector{String}`: Names of component tests
- `parameters::Dict{String,Any}`: Additional parameters

# Example
```julia
result = ACATResult(
    test_name = "ACAT-O",
    region_id = "TP53",
    pvalue = 0.0002,
    component_pvalues = [0.05, 0.001, 0.1],
    component_names = ["Burden", "SKAT", "VT"]
)
```
"""
struct ACATResult <: AbstractResult
    test_name::String
    region_id::String
    statistic::Float64
    pvalue::Float64
    component_pvalues::Vector{Float64}
    component_weights::Vector{Float64}
    component_names::Vector{String}
    parameters::Dict{String,Any}
end

# Convenience constructor
function ACATResult(;
    test_name::String="ACAT",
    region_id::String,
    statistic::Float64=NaN,
    pvalue::Float64,
    component_pvalues::Vector{Float64},
    component_weights::Vector{Float64}=Float64[],
    component_names::Vector{String}=String[],
    parameters::Dict{String,Any}=Dict{String,Any}()
)
    weights = isempty(component_weights) ? ones(length(component_pvalues)) : component_weights
    names = isempty(component_names) ? ["test_$i" for i in 1:length(component_pvalues)] : component_names
    ACATResult(test_name, region_id, statistic, pvalue, component_pvalues, weights, names, parameters)
end

"""
    AnalysisResults

Container for results from a complete analysis run.

# Fields
- `analysis_name::String`: Name/description of analysis
- `results::Vector{<:AbstractResult}`: Individual test results
- `timestamp::DateTime`: Analysis timestamp
- `parameters::Dict{String,Any}`: Analysis parameters
- `summary::Dict{String,Any}`: Summary statistics
"""
struct AnalysisResults
    analysis_name::String
    results::Vector{<:AbstractResult}
    timestamp::DateTime
    parameters::Dict{String,Any}
    summary::Dict{String,Any}

    function AnalysisResults(analysis_name, results, timestamp, parameters)
        # Compute summary statistics
        pvalues = [get_pvalue(r) for r in results]
        valid_pvalues = filter(!isnan, pvalues)

        summary = Dict{String,Any}(
            "n_tests" => length(results),
            "n_significant_bonferroni" => sum(valid_pvalues .< (0.05 / length(valid_pvalues))),
            "n_significant_nominal" => sum(valid_pvalues .< 0.05),
            "min_pvalue" => isempty(valid_pvalues) ? NaN : minimum(valid_pvalues),
            "lambda_gc" => isempty(valid_pvalues) ? NaN : compute_lambda_gc(valid_pvalues)
        )

        new(analysis_name, results, timestamp, parameters, summary)
    end
end

# Convenience constructor
function AnalysisResults(;
    analysis_name::String,
    results::Vector{<:AbstractResult},
    parameters::Dict{String,Any}=Dict{String,Any}()
)
    AnalysisResults(analysis_name, results, now(), parameters)
end

# ==============================================================================
# Accessor Functions
# ==============================================================================

"""
    get_pvalue(result::AbstractResult) -> Float64

Get the p-value from any result type.
"""
get_pvalue(r::TestResult) = r.pvalue
get_pvalue(r::BurdenResult) = r.pvalue
get_pvalue(r::SKATResult) = r.pvalue
get_pvalue(r::MetaAnalysisResult) = r.pvalue
get_pvalue(r::ACATResult) = r.pvalue

"""
    get_statistic(result::AbstractResult) -> Float64

Get the test statistic from any result type.
"""
get_statistic(r::TestResult) = r.statistic
get_statistic(r::BurdenResult) = r.statistic
get_statistic(r::SKATResult) = r.Q_statistic
get_statistic(r::MetaAnalysisResult) = r.statistic
get_statistic(r::ACATResult) = r.statistic

"""
    get_region_id(result::AbstractResult) -> String

Get the region/gene identifier from any result type.
"""
get_region_id(r::TestResult) = r.region_id
get_region_id(r::BurdenResult) = r.region_id
get_region_id(r::SKATResult) = r.region_id
get_region_id(r::MetaAnalysisResult) = r.region_id
get_region_id(r::ACATResult) = r.region_id

"""
    get_test_name(result::AbstractResult) -> String

Get the test name from any result type.
"""
get_test_name(r::TestResult) = r.test_name
get_test_name(r::BurdenResult) = r.test_name
get_test_name(r::SKATResult) = r.test_name
get_test_name(r::MetaAnalysisResult) = r.test_name
get_test_name(r::ACATResult) = r.test_name

"""
    is_significant(result::AbstractResult; threshold::Float64=0.05) -> Bool

Check if result is significant at given threshold.
"""
function is_significant(result::AbstractResult; threshold::Float64=0.05)::Bool
    pval = get_pvalue(result)
    return !isnan(pval) && pval < threshold
end

# ==============================================================================
# Utility Functions
# ==============================================================================

"""
    compute_lambda_gc(pvalues::Vector{Float64}) -> Float64

Compute genomic inflation factor (λGC) from p-values.
λGC = median(χ²) / 0.456
where χ² is computed from p-values assuming 1 df.
"""
function compute_lambda_gc(pvalues::Vector{Float64})::Float64
    valid = filter(p -> !isnan(p) && p > 0 && p < 1, pvalues)
    isempty(valid) && return NaN

    # Convert p-values to chi-squared statistics
    chisq = [quantile(Chisq(1), 1 - p) for p in valid]

    # Lambda GC is median chi-squared divided by expected median (0.456 for 1 df)
    return median(chisq) / 0.4549364  # qchisq(0.5, 1)
end

"""
    bonferroni_threshold(results::AnalysisResults; alpha::Float64=0.05) -> Float64

Compute Bonferroni significance threshold.
"""
function bonferroni_threshold(results::AnalysisResults; alpha::Float64=0.05)::Float64
    n = length(results.results)
    return alpha / n
end

"""
    get_significant_results(results::AnalysisResults;
                           method::Symbol=:bonferroni,
                           alpha::Float64=0.05) -> Vector{<:AbstractResult}

Get results passing significance threshold.

# Arguments
- `method`: Correction method (:bonferroni, :fdr, :nominal)
- `alpha`: Significance level
"""
function get_significant_results(results::AnalysisResults;
                                  method::Symbol=:bonferroni,
                                  alpha::Float64=0.05)::Vector{<:AbstractResult}
    pvalues = [get_pvalue(r) for r in results.results]

    threshold = if method == :bonferroni
        alpha / length(pvalues)
    elseif method == :fdr
        # Benjamini-Hochberg
        sorted_idx = sortperm(pvalues)
        n = length(pvalues)
        bh_threshold = alpha
        for (rank, idx) in enumerate(sorted_idx)
            if pvalues[idx] <= (rank / n) * alpha
                bh_threshold = pvalues[idx]
            end
        end
        bh_threshold
    else  # :nominal
        alpha
    end

    return [r for r in results.results if get_pvalue(r) <= threshold]
end

"""
    sort_results(results::AnalysisResults; by::Symbol=:pvalue) -> AnalysisResults

Return results sorted by specified field.
"""
function sort_results(results::AnalysisResults; by::Symbol=:pvalue)::AnalysisResults
    sorted = if by == :pvalue
        sort(results.results, by=get_pvalue)
    elseif by == :statistic
        sort(results.results, by=get_statistic, rev=true)
    elseif by == :region
        sort(results.results, by=get_region_id)
    else
        results.results
    end

    AnalysisResults(
        results.analysis_name,
        sorted,
        results.timestamp,
        results.parameters
    )
end

"""
    filter_results(results::AnalysisResults, predicate::Function) -> AnalysisResults

Filter results using a predicate function.
"""
function filter_results(results::AnalysisResults, predicate::Function)::AnalysisResults
    filtered = filter(predicate, results.results)
    AnalysisResults(
        results.analysis_name,
        filtered,
        results.timestamp,
        results.parameters
    )
end

"""
    to_dataframe(results::AnalysisResults) -> DataFrame

Convert results to a DataFrame for export.
"""
function to_dataframe(results::AnalysisResults)::DataFrame
    data = Dict{Symbol, Vector{Any}}(
        :region_id => String[],
        :test_name => String[],
        :statistic => Float64[],
        :pvalue => Float64[],
        :n_variants => Int[],
        :n_samples => Int[]
    )

    for r in results.results
        push!(data[:region_id], get_region_id(r))
        push!(data[:test_name], get_test_name(r))
        push!(data[:statistic], get_statistic(r))
        push!(data[:pvalue], get_pvalue(r))

        # Handle different result types
        if r isa BurdenResult
            push!(data[:n_variants], r.n_variants)
            push!(data[:n_samples], r.n_samples)
        elseif r isa SKATResult
            push!(data[:n_variants], r.n_variants)
            push!(data[:n_samples], r.n_samples)
        elseif r isa TestResult
            push!(data[:n_variants], r.n_variants)
            push!(data[:n_samples], r.n_samples)
        else
            push!(data[:n_variants], 0)
            push!(data[:n_samples], 0)
        end
    end

    DataFrame(data)
end

"""
    top_results(results::AnalysisResults, n::Int=10) -> Vector{<:AbstractResult}

Get top n results by p-value.
"""
function top_results(results::AnalysisResults, n::Int=10)::Vector{<:AbstractResult}
    sorted = sort(results.results, by=get_pvalue)
    return sorted[1:min(n, length(sorted))]
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

Base.length(ar::AnalysisResults) = length(ar.results)
Base.getindex(ar::AnalysisResults, i::Int) = ar.results[i]
Base.iterate(ar::AnalysisResults) = iterate(ar.results)
Base.iterate(ar::AnalysisResults, state) = iterate(ar.results, state)

function Base.show(io::IO, r::TestResult)
    print(io, "TestResult($(r.test_name), $(r.region_id), p=$(r.pvalue))")
end

function Base.show(io::IO, r::BurdenResult)
    print(io, "BurdenResult($(r.test_name), $(r.region_id), p=$(r.pvalue), β=$(r.beta))")
end

function Base.show(io::IO, r::SKATResult)
    print(io, "SKATResult($(r.test_name), $(r.region_id), Q=$(r.Q_statistic), p=$(r.pvalue))")
end

function Base.show(io::IO, r::MetaAnalysisResult)
    print(io, "MetaAnalysisResult($(r.region_id), $(r.n_studies) studies, p=$(r.pvalue))")
end

function Base.show(io::IO, r::ACATResult)
    print(io, "ACATResult($(r.test_name), $(r.region_id), p=$(r.pvalue))")
end

function Base.show(io::IO, ar::AnalysisResults)
    n = length(ar.results)
    min_p = ar.summary["min_pvalue"]
    n_sig = ar.summary["n_significant_bonferroni"]
    print(io, "AnalysisResults($(ar.analysis_name), $n tests, $n_sig Bonferroni-significant, min_p=$min_p)")
end

"""
    summary(results::AnalysisResults)

Print a summary of analysis results.
"""
function Base.summary(io::IO, results::AnalysisResults)
    println(io, "═" ^ 60)
    println(io, "Analysis: $(results.analysis_name)")
    println(io, "Timestamp: $(results.timestamp)")
    println(io, "═" ^ 60)
    println(io, "")
    println(io, "Summary Statistics:")
    println(io, "  Total tests:              $(results.summary["n_tests"])")
    println(io, "  Nominal significant:      $(results.summary["n_significant_nominal"])")
    println(io, "  Bonferroni significant:   $(results.summary["n_significant_bonferroni"])")
    println(io, "  Minimum p-value:          $(results.summary["min_pvalue"])")
    println(io, "  Lambda GC:                $(round(results.summary["lambda_gc"], digits=3))")
    println(io, "")

    # Top 10 results
    top = top_results(results, 10)
    println(io, "Top 10 Results:")
    println(io, "-" ^ 60)
    for (i, r) in enumerate(top)
        @printf(io, "%2d. %-20s p = %.2e\n", i, get_region_id(r), get_pvalue(r))
    end
    println(io, "═" ^ 60)
end
