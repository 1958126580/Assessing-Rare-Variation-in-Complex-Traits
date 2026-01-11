# ==============================================================================
# Configuration Management
# ==============================================================================
#
# Utilities for managing analysis configuration and parameters.
#
# Based on: Zeggini & Morris, Chapter 12 - Computational Considerations
# ==============================================================================

"""
    AnalysisConfig

Configuration for rare variant analysis.

# Fields
- `test_type::Symbol`: Primary test type (:skat, :skat_o, :burden)
- `alpha::Float64`: Significance threshold
- `maf_threshold::Float64`: MAF threshold for rare variants
- `weights::Symbol`: Weighting scheme (:beta, :mb, :uniform)
- `kernel::Symbol`: Kernel type for SKAT
- `n_permutations::Int`: Number of permutations (0 = analytical)
- `parallel::Bool`: Use parallel processing
- `n_threads::Int`: Number of threads
- `output_dir::String`: Output directory
- `output_prefix::String`: Output file prefix
- `verbose::Bool`: Verbose output
- `custom::Dict{String, Any}`: Custom parameters
"""
@kwdef struct AnalysisConfig
    test_type::Symbol = :skat_o
    alpha::Float64 = 5e-8
    maf_threshold::Float64 = 0.01
    weights::Symbol = :beta
    kernel::Symbol = :linear
    n_permutations::Int = 0
    parallel::Bool = true
    n_threads::Int = Threads.nthreads()
    output_dir::String = "results"
    output_prefix::String = "analysis"
    verbose::Bool = true
    custom::Dict{String, Any} = Dict{String, Any}()
end

"""
    load_config(filename::String) -> AnalysisConfig

Load configuration from file.

# Arguments
- `filename`: Path to config file (JSON or TOML)

# Returns
- AnalysisConfig
"""
function load_config(filename::String)::AnalysisConfig
    if endswith(filename, ".json")
        return load_config_json(filename)
    else
        error("Unsupported config format: $filename")
    end
end

"""
    load_config_json(filename::String) -> AnalysisConfig

Load configuration from JSON file.
"""
function load_config_json(filename::String)::AnalysisConfig
    config_dict = JSON.parsefile(filename)

    return AnalysisConfig(
        test_type = Symbol(get(config_dict, "test_type", "skat_o")),
        alpha = get(config_dict, "alpha", 5e-8),
        maf_threshold = get(config_dict, "maf_threshold", 0.01),
        weights = Symbol(get(config_dict, "weights", "beta")),
        kernel = Symbol(get(config_dict, "kernel", "linear")),
        n_permutations = get(config_dict, "n_permutations", 0),
        parallel = get(config_dict, "parallel", true),
        n_threads = get(config_dict, "n_threads", Threads.nthreads()),
        output_dir = get(config_dict, "output_dir", "results"),
        output_prefix = get(config_dict, "output_prefix", "analysis"),
        verbose = get(config_dict, "verbose", true),
        custom = get(config_dict, "custom", Dict{String, Any}())
    )
end

"""
    save_config(config::AnalysisConfig, filename::String)

Save configuration to file.

# Arguments
- `config`: AnalysisConfig to save
- `filename`: Output file path
"""
function save_config(config::AnalysisConfig, filename::String)
    config_dict = Dict{String, Any}(
        "test_type" => string(config.test_type),
        "alpha" => config.alpha,
        "maf_threshold" => config.maf_threshold,
        "weights" => string(config.weights),
        "kernel" => string(config.kernel),
        "n_permutations" => config.n_permutations,
        "parallel" => config.parallel,
        "n_threads" => config.n_threads,
        "output_dir" => config.output_dir,
        "output_prefix" => config.output_prefix,
        "verbose" => config.verbose,
        "custom" => config.custom
    )

    open(filename, "w") do f
        JSON.print(f, config_dict, 2)
    end
end

"""
    validate_config(config::AnalysisConfig) -> Tuple{Bool, Vector{String}}

Validate configuration parameters.

# Arguments
- `config`: Configuration to validate

# Returns
- Tuple of (is_valid, error_messages)
"""
function validate_config(config::AnalysisConfig)::Tuple{Bool, Vector{String}}
    errors = String[]

    # Validate test type
    valid_tests = [:skat, :skat_o, :burden, :cast, :cmc, :wss, :kbac, :vt, :acat_o]
    if config.test_type ∉ valid_tests
        push!(errors, "Invalid test_type: $(config.test_type)")
    end

    # Validate alpha
    if config.alpha <= 0 || config.alpha >= 1
        push!(errors, "alpha must be between 0 and 1")
    end

    # Validate MAF threshold
    if config.maf_threshold <= 0 || config.maf_threshold >= 0.5
        push!(errors, "maf_threshold must be between 0 and 0.5")
    end

    # Validate weights
    valid_weights = [:beta, :mb, :uniform, :cadd, :custom]
    if config.weights ∉ valid_weights
        push!(errors, "Invalid weights: $(config.weights)")
    end

    # Validate kernel
    valid_kernels = [:linear, :ibs, :quadratic, :polynomial, :gaussian]
    if config.kernel ∉ valid_kernels
        push!(errors, "Invalid kernel: $(config.kernel)")
    end

    # Validate n_permutations
    if config.n_permutations < 0
        push!(errors, "n_permutations must be non-negative")
    end

    # Validate n_threads
    if config.n_threads < 1
        push!(errors, "n_threads must be at least 1")
    end

    is_valid = isempty(errors)
    return (is_valid, errors)
end

"""
    default_config(; preset::Symbol=:standard) -> AnalysisConfig

Get default configuration for common scenarios.

# Arguments
- `preset`: Configuration preset (:standard, :quick, :thorough, :permutation)

# Returns
- AnalysisConfig
"""
function default_config(; preset::Symbol=:standard)::AnalysisConfig
    if preset == :standard
        return AnalysisConfig()
    elseif preset == :quick
        return AnalysisConfig(
            test_type = :burden,
            n_permutations = 0,
            parallel = true
        )
    elseif preset == :thorough
        return AnalysisConfig(
            test_type = :skat_o,
            n_permutations = 10000,
            parallel = true
        )
    elseif preset == :permutation
        return AnalysisConfig(
            test_type = :skat,
            n_permutations = 10000,
            parallel = true
        )
    else
        return AnalysisConfig()
    end
end

"""
    merge_configs(base::AnalysisConfig, override::Dict{String, Any}) -> AnalysisConfig

Merge configuration with override values.

# Arguments
- `base`: Base configuration
- `override`: Dictionary of override values

# Returns
- Merged AnalysisConfig
"""
function merge_configs(base::AnalysisConfig, override::Dict{String, Any})::AnalysisConfig
    return AnalysisConfig(
        test_type = Symbol(get(override, "test_type", base.test_type)),
        alpha = get(override, "alpha", base.alpha),
        maf_threshold = get(override, "maf_threshold", base.maf_threshold),
        weights = Symbol(get(override, "weights", base.weights)),
        kernel = Symbol(get(override, "kernel", base.kernel)),
        n_permutations = get(override, "n_permutations", base.n_permutations),
        parallel = get(override, "parallel", base.parallel),
        n_threads = get(override, "n_threads", base.n_threads),
        output_dir = get(override, "output_dir", base.output_dir),
        output_prefix = get(override, "output_prefix", base.output_prefix),
        verbose = get(override, "verbose", base.verbose),
        custom = merge(base.custom, get(override, "custom", Dict{String, Any}()))
    )
end

"""
    config_summary(config::AnalysisConfig) -> String

Generate human-readable configuration summary.

# Arguments
- `config`: Configuration

# Returns
- Summary string
"""
function config_summary(config::AnalysisConfig)::String
    lines = [
        "Analysis Configuration",
        "=" ^ 40,
        "Test type: $(config.test_type)",
        "Significance: $(config.alpha)",
        "MAF threshold: $(config.maf_threshold)",
        "Weights: $(config.weights)",
        "Kernel: $(config.kernel)",
        "Permutations: $(config.n_permutations)",
        "Parallel: $(config.parallel)",
        "Threads: $(config.n_threads)",
        "Output: $(config.output_dir)/$(config.output_prefix)",
        "=" ^ 40
    ]

    return join(lines, "\n")
end

"""
    create_output_paths(config::AnalysisConfig) -> Dict{String, String}

Create output file paths based on configuration.

# Arguments
- `config`: Configuration

# Returns
- Dictionary of output file paths
"""
function create_output_paths(config::AnalysisConfig)::Dict{String, String}
    mkpath(config.output_dir)

    prefix = joinpath(config.output_dir, config.output_prefix)

    return Dict{String, String}(
        "results" => "$(prefix)_results.tsv",
        "summary" => "$(prefix)_summary.txt",
        "manhattan" => "$(prefix)_manhattan.json",
        "qq" => "$(prefix)_qq.json",
        "log" => "$(prefix).log",
        "config" => "$(prefix)_config.json"
    )
end

"""
    print_config(config::AnalysisConfig)

Print configuration to console.

# Arguments
- `config`: Configuration
"""
function print_config(config::AnalysisConfig)
    println(config_summary(config))
end

