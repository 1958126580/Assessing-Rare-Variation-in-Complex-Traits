# ==============================================================================
# Study Data Structures
# ==============================================================================
#
# This module defines comprehensive data structures for representing complete
# genetic studies including cohort data, family studies, and multi-study designs.
#
# Based on: Zeggini & Morris, Chapter 4 - Study Design Considerations
# ==============================================================================

"""
    AbstractStudy

Abstract supertype for all study types.
"""
abstract type AbstractStudy end

"""
    StudyDesign

Enumeration of study design types.
"""
@enum StudyDesign begin
    CASE_CONTROL = 1
    COHORT = 2
    FAMILY_BASED = 3
    POPULATION_BASED = 4
    ASCERTAINED = 5
end

"""
    SequencingPlatform

Enumeration of sequencing technologies.
"""
@enum SequencingPlatform begin
    ILLUMINA = 1
    PACBIO = 2
    ONT = 3  # Oxford Nanopore
    BGI = 4
    COMPLETE_GENOMICS = 5
    OTHER_PLATFORM = 6
end

"""
    SequencingType

Enumeration of sequencing coverage types.
"""
@enum SequencingType begin
    WHOLE_GENOME = 1
    WHOLE_EXOME = 2
    TARGETED = 3
    LOW_PASS = 4
    CHIP_IMPUTED = 5
end

"""
    GeneticStudy

Complete representation of a genetic study combining genotypes, phenotypes,
and metadata.

# Fields
- `name::String`: Study name/identifier
- `genotypes::AbstractGenotypes`: Genotype data
- `phenotype::PhenotypeData`: Phenotype and covariate data
- `variants::VariantCollection`: Variant information
- `sample_info::DataFrame`: Sample-level metadata
- `design::StudyDesign`: Study design type
- `sequencing_platform::SequencingPlatform`: Sequencing technology
- `sequencing_type::SequencingType`: Coverage type
- `reference_genome::String`: Reference genome build
- `metadata::Dict{String,Any}`: Additional study metadata

# Example
```julia
study = GeneticStudy(
    name = "MyStudy_WES",
    genotypes = genotype_data,
    phenotype = phenotype_data,
    variants = variant_info,
    sample_info = sample_metadata,
    design = CASE_CONTROL,
    sequencing_type = WHOLE_EXOME,
    reference_genome = "GRCh38"
)
```
"""
struct GeneticStudy <: AbstractStudy
    name::String
    genotypes::AbstractGenotypes
    phenotype::PhenotypeData
    variants::VariantCollection
    sample_info::DataFrame
    design::StudyDesign
    sequencing_platform::SequencingPlatform
    sequencing_type::SequencingType
    reference_genome::String
    metadata::Dict{String,Any}

    function GeneticStudy(name, genotypes, phenotype, variants, sample_info,
                          design, seq_platform, seq_type, ref_genome, metadata)
        # Validate sample alignment
        geno_samples = genotypes isa GenotypeMatrix ? genotypes.sample_ids :
                       genotypes isa DosageMatrix ? genotypes.sample_ids :
                       genotypes.sample_ids
        pheno_samples = phenotype.sample_ids

        geno_samples == pheno_samples ||
            @warn "Sample order differs between genotypes and phenotypes"

        new(name, genotypes, phenotype, variants, sample_info, design,
            seq_platform, seq_type, ref_genome, metadata)
    end
end

# Convenience constructor
function GeneticStudy(;
    name::String,
    genotypes::AbstractGenotypes,
    phenotype::PhenotypeData,
    variants::Union{VariantCollection, Vector{<:AbstractVariant}},
    sample_info::DataFrame=DataFrame(),
    design::StudyDesign=COHORT,
    sequencing_platform::SequencingPlatform=ILLUMINA,
    sequencing_type::SequencingType=WHOLE_EXOME,
    reference_genome::String="GRCh38",
    metadata::Dict{String,Any}=Dict{String,Any}()
)
    var_collection = variants isa VariantCollection ? variants : VariantCollection(variants)

    # Create minimal sample info if not provided
    if nrow(sample_info) == 0
        sample_ids = genotypes isa GenotypeMatrix ? genotypes.sample_ids :
                     genotypes isa DosageMatrix ? genotypes.sample_ids :
                     genotypes.sample_ids
        sample_info = DataFrame(sample_id = sample_ids)
    end

    GeneticStudy(name, genotypes, phenotype, var_collection, sample_info, design,
                 sequencing_platform, sequencing_type, reference_genome, metadata)
end

"""
    CohortData

Simplified cohort data structure for single cohort analysis.

# Fields
- `name::String`: Cohort name
- `genotypes::AbstractGenotypes`: Genotype matrix
- `phenotype::AbstractPhenotype`: Phenotype vector
- `covariates::Union{Covariates, Nothing}`: Optional covariates
- `sample_ids::Vector{String}`: Sample identifiers
- `n_samples::Int`: Number of samples
- `n_variants::Int`: Number of variants

# Example
```julia
cohort = CohortData(
    name = "UK_Biobank_subset",
    genotypes = geno_matrix,
    phenotype = bmi_phenotype,
    covariates = age_sex_pcs
)
```
"""
struct CohortData <: AbstractStudy
    name::String
    genotypes::AbstractGenotypes
    phenotype::AbstractPhenotype
    covariates::Union{Covariates, Nothing}
    sample_ids::Vector{String}
    n_samples::Int
    n_variants::Int

    function CohortData(name, genotypes, phenotype, covariates)
        nsamp = n_samples(genotypes)
        nvar = n_variants(genotypes)

        # Get sample IDs from genotypes
        sample_ids = if genotypes isa GenotypeMatrix
            genotypes.sample_ids
        elseif genotypes isa DosageMatrix
            genotypes.sample_ids
        else
            genotypes.sample_ids
        end

        new(name, genotypes, phenotype, covariates, sample_ids, nsamp, nvar)
    end
end

# Convenience constructor
function CohortData(;
    name::String,
    genotypes::AbstractGenotypes,
    phenotype::AbstractPhenotype,
    covariates::Union{Covariates, Nothing}=nothing
)
    CohortData(name, genotypes, phenotype, covariates)
end

"""
    FamilyStudy

Study with family/pedigree structure for family-based analysis.

# Fields
- `name::String`: Study name
- `genotypes::AbstractGenotypes`: Genotype data
- `phenotype::AbstractPhenotype`: Phenotype data
- `covariates::Union{Covariates, Nothing}`: Covariates
- `pedigree::DataFrame`: Pedigree information (FID, IID, Father, Mother, Sex, Affected)
- `kinship_matrix::Matrix{Float64}`: Kinship coefficient matrix
- `family_ids::Vector{String}`: Unique family identifiers
- `n_families::Int`: Number of families

# Example
```julia
family_study = FamilyStudy(
    name = "Family_WES",
    genotypes = geno_data,
    phenotype = disease_status,
    pedigree = ped_data,
    kinship_matrix = kinship
)
```
"""
struct FamilyStudy <: AbstractStudy
    name::String
    genotypes::AbstractGenotypes
    phenotype::AbstractPhenotype
    covariates::Union{Covariates, Nothing}
    pedigree::DataFrame
    kinship_matrix::Matrix{Float64}
    family_ids::Vector{String}
    n_families::Int

    function FamilyStudy(name, genotypes, phenotype, covariates, pedigree, kinship)
        # Validate pedigree columns
        required_cols = [:FID, :IID, :Father, :Mother, :Sex]
        for col in required_cols
            hasproperty(pedigree, col) ||
                throw(ArgumentError("Pedigree missing required column: $col"))
        end

        family_ids = unique(pedigree.FID)
        n_families = length(family_ids)

        # Validate kinship matrix dimensions
        nsamp = n_samples(genotypes)
        size(kinship) == (nsamp, nsamp) ||
            throw(DimensionMismatch("Kinship matrix must be n_samples × n_samples"))

        new(name, genotypes, phenotype, covariates, pedigree, kinship, family_ids, n_families)
    end
end

# Convenience constructor
function FamilyStudy(;
    name::String,
    genotypes::AbstractGenotypes,
    phenotype::AbstractPhenotype,
    covariates::Union{Covariates, Nothing}=nothing,
    pedigree::DataFrame,
    kinship_matrix::Union{Matrix{Float64}, Nothing}=nothing
)
    # Compute kinship if not provided
    kinship = if kinship_matrix === nothing
        nsamp = n_samples(genotypes)
        Matrix{Float64}(I, nsamp, nsamp) * 0.5  # Identity kinship as placeholder
    else
        kinship_matrix
    end

    FamilyStudy(name, genotypes, phenotype, covariates, pedigree, kinship)
end

"""
    MultiStudyCollection

Collection of multiple studies for meta-analysis.

# Fields
- `name::String`: Collection name
- `studies::Vector{<:AbstractStudy}`: Individual studies
- `study_names::Vector{String}`: Study identifiers
- `n_studies::Int`: Number of studies
- `total_samples::Int`: Total sample count
- `common_variants::Vector{String}`: Variants present in all studies
- `metadata::Dict{String,Any}`: Collection metadata

# Example
```julia
multi = MultiStudyCollection(
    name = "T2D_Meta",
    studies = [study1, study2, study3]
)
```
"""
struct MultiStudyCollection
    name::String
    studies::Vector{<:AbstractStudy}
    study_names::Vector{String}
    n_studies::Int
    total_samples::Int
    common_variants::Vector{String}
    metadata::Dict{String,Any}

    function MultiStudyCollection(name, studies, metadata)
        study_names = [get_name(s) for s in studies]
        n_studies = length(studies)
        total_samples = sum(get_n_samples(s) for s in studies)

        # Find common variants across all studies
        if n_studies > 0
            variant_sets = [Set(get_variant_ids(s)) for s in studies]
            common = intersect(variant_sets...)
            common_variants = collect(common)
        else
            common_variants = String[]
        end

        new(name, studies, study_names, n_studies, total_samples, common_variants, metadata)
    end
end

# Convenience constructor
function MultiStudyCollection(;
    name::String,
    studies::Vector{<:AbstractStudy},
    metadata::Dict{String,Any}=Dict{String,Any}()
)
    MultiStudyCollection(name, studies, metadata)
end

# ==============================================================================
# Accessor Functions
# ==============================================================================

"""
    get_name(study::AbstractStudy) -> String

Get the study name.
"""
get_name(s::GeneticStudy) = s.name
get_name(s::CohortData) = s.name
get_name(s::FamilyStudy) = s.name

"""
    get_n_samples(study::AbstractStudy) -> Int

Get the number of samples in a study.
"""
get_n_samples(s::GeneticStudy) = n_samples(s.genotypes)
get_n_samples(s::CohortData) = s.n_samples
get_n_samples(s::FamilyStudy) = n_samples(s.genotypes)

"""
    get_n_variants(study::AbstractStudy) -> Int

Get the number of variants in a study.
"""
get_n_variants(s::GeneticStudy) = length(s.variants)
get_n_variants(s::CohortData) = s.n_variants
get_n_variants(s::FamilyStudy) = n_variants(s.genotypes)

"""
    get_variant_ids(study::AbstractStudy) -> Vector{String}

Get variant identifiers from a study.
"""
function get_variant_ids(s::GeneticStudy)::Vector{String}
    [get_id(v) for v in s.variants]
end

function get_variant_ids(s::CohortData)::Vector{String}
    s.genotypes isa GenotypeMatrix ? s.genotypes.variant_ids :
    s.genotypes isa DosageMatrix ? s.genotypes.variant_ids :
    s.genotypes.variant_ids
end

function get_variant_ids(s::FamilyStudy)::Vector{String}
    s.genotypes isa GenotypeMatrix ? s.genotypes.variant_ids :
    s.genotypes isa DosageMatrix ? s.genotypes.variant_ids :
    s.genotypes.variant_ids
end

"""
    get_sample_ids(study::AbstractStudy) -> Vector{String}

Get sample identifiers from a study.
"""
get_sample_ids(s::GeneticStudy) = s.phenotype.sample_ids
get_sample_ids(s::CohortData) = s.sample_ids
get_sample_ids(s::FamilyStudy) = get_sample_ids(s.phenotype)

"""
    get_genotypes(study::AbstractStudy) -> AbstractGenotypes

Get genotype data from a study.
"""
get_genotypes(s::GeneticStudy) = s.genotypes
get_genotypes(s::CohortData) = s.genotypes
get_genotypes(s::FamilyStudy) = s.genotypes

"""
    get_phenotype(study::AbstractStudy) -> AbstractPhenotype

Get phenotype data from a study.
"""
get_phenotype(s::GeneticStudy) = s.phenotype.outcome
get_phenotype(s::CohortData) = s.phenotype
get_phenotype(s::FamilyStudy) = s.phenotype

"""
    get_covariates(study::AbstractStudy) -> Union{Covariates, Nothing}

Get covariate data from a study.
"""
get_covariates(s::GeneticStudy) = s.phenotype.covariates
get_covariates(s::CohortData) = s.covariates
get_covariates(s::FamilyStudy) = s.covariates

"""
    is_family_study(study::AbstractStudy) -> Bool

Check if study is family-based.
"""
is_family_study(::GeneticStudy) = false
is_family_study(::CohortData) = false
is_family_study(::FamilyStudy) = true

# ==============================================================================
# Study Operations
# ==============================================================================

"""
    subset_study(study::CohortData, sample_indices::Vector{Int}) -> CohortData

Create a subset of a study with selected samples.
"""
function subset_study(study::CohortData, sample_indices::Vector{Int})::CohortData
    new_geno = subset_samples(study.genotypes, sample_indices)
    new_pheno = subset_samples(study.phenotype, sample_indices)
    new_cov = study.covariates === nothing ? nothing :
              subset_samples(study.covariates, sample_indices)

    CohortData(
        name = "$(study.name)_subset",
        genotypes = new_geno,
        phenotype = new_pheno,
        covariates = new_cov
    )
end

"""
    subset_variants(study::CohortData, variant_indices::Vector{Int}) -> CohortData

Create a subset of a study with selected variants.
"""
function subset_variants(study::CohortData, variant_indices::Vector{Int})::CohortData
    new_geno = subset_variants(study.genotypes, variant_indices)

    CohortData(
        name = "$(study.name)_subset",
        genotypes = new_geno,
        phenotype = study.phenotype,
        covariates = study.covariates
    )
end

"""
    get_complete_cases(study::CohortData) -> CohortData

Return study subset with only complete cases (no missing phenotype/covariates).
"""
function get_complete_cases(study::CohortData)::CohortData
    # Find complete phenotype cases
    pheno_complete = get_complete_indices(study.phenotype)

    # Find complete covariate cases if covariates exist
    if study.covariates !== nothing
        cov_complete = findall(vec(all(.!isnan.(study.covariates.data), dims=2)))
        complete_idx = intersect(pheno_complete, cov_complete)
    else
        complete_idx = pheno_complete
    end

    subset_study(study, complete_idx)
end

"""
    merge_studies(studies::Vector{CohortData}; name::String="merged") -> CohortData

Merge multiple cohort studies with common variants.
Assumes studies have same variants in same order.
"""
function merge_studies(studies::Vector{CohortData}; name::String="merged")::CohortData
    length(studies) >= 1 || throw(ArgumentError("Need at least one study to merge"))

    if length(studies) == 1
        return studies[1]
    end

    # Concatenate genotypes
    all_geno_data = vcat([s.genotypes.data for s in studies]...)

    # Combine sample IDs with study prefix
    all_sample_ids = String[]
    for (i, s) in enumerate(studies)
        append!(all_sample_ids, ["$(s.name)_$id" for id in s.sample_ids])
    end

    # Concatenate phenotypes
    all_pheno_values = vcat([get_values(s.phenotype) for s in studies]...)

    # Create merged structures
    merged_geno = GenotypeMatrix(
        all_geno_data',
        all_sample_ids,
        studies[1].genotypes.variant_ids
    )

    merged_pheno = Phenotype(
        name = studies[1].phenotype isa Phenotype ? studies[1].phenotype.name :
               studies[1].phenotype isa BinaryPhenotype ? studies[1].phenotype.name : "phenotype",
        values = all_pheno_values,
        sample_ids = all_sample_ids
    )

    CohortData(
        name = name,
        genotypes = merged_geno,
        phenotype = merged_pheno,
        covariates = nothing  # Covariates need careful merging
    )
end

# ==============================================================================
# Study Statistics
# ==============================================================================

"""
    summarize_study(study::AbstractStudy) -> Dict{String,Any}

Generate summary statistics for a study.
"""
function summarize_study(study::CohortData)::Dict{String,Any}
    geno = study.genotypes
    pheno = study.phenotype

    # Compute variant statistics
    mafs = [compute_maf(geno, v) for v in 1:n_variants(geno)]
    call_rates = [compute_call_rate(geno, v) for v in 1:n_variants(geno)]

    Dict{String,Any}(
        "name" => study.name,
        "n_samples" => study.n_samples,
        "n_variants" => study.n_variants,
        "phenotype_summary" => summarize(pheno),
        "mean_maf" => mean(filter(!isnan, mafs)),
        "mean_call_rate" => mean(call_rates),
        "n_rare_variants" => sum(mafs .< 0.01),
        "n_common_variants" => sum(mafs .>= 0.01),
        "has_covariates" => study.covariates !== nothing,
        "n_covariates" => study.covariates === nothing ? 0 : size(study.covariates.data, 2)
    )
end

function summarize_study(study::FamilyStudy)::Dict{String,Any}
    base = summarize_study(CohortData(
        name = study.name,
        genotypes = study.genotypes,
        phenotype = study.phenotype,
        covariates = study.covariates
    ))

    merge(base, Dict{String,Any}(
        "n_families" => study.n_families,
        "family_sizes" => [sum(study.pedigree.FID .== fid) for fid in study.family_ids],
        "mean_family_size" => nrow(study.pedigree) / study.n_families
    ))
end

# ==============================================================================
# Base Method Overloads
# ==============================================================================

function Base.show(io::IO, s::GeneticStudy)
    nsamp = get_n_samples(s)
    nvar = get_n_variants(s)
    print(io, "GeneticStudy($(s.name), $nsamp samples, $nvar variants)")
end

function Base.show(io::IO, s::CohortData)
    print(io, "CohortData($(s.name), $(s.n_samples) samples, $(s.n_variants) variants)")
end

function Base.show(io::IO, s::FamilyStudy)
    nsamp = n_samples(s.genotypes)
    print(io, "FamilyStudy($(s.name), $nsamp samples, $(s.n_families) families)")
end

function Base.show(io::IO, mc::MultiStudyCollection)
    print(io, "MultiStudyCollection($(mc.name), $(mc.n_studies) studies, $(mc.total_samples) samples)")
end

"""
    summary(study::AbstractStudy)

Print a detailed summary of a study.
"""
function Base.summary(io::IO, study::CohortData)
    stats = summarize_study(study)

    println(io, "═" ^ 60)
    println(io, "Study: $(study.name)")
    println(io, "═" ^ 60)
    println(io, "")
    println(io, "Sample Information:")
    println(io, "  Total samples:        $(stats["n_samples"])")
    println(io, "  Has covariates:       $(stats["has_covariates"])")
    if stats["has_covariates"]
        println(io, "  Number of covariates: $(stats["n_covariates"])")
    end
    println(io, "")
    println(io, "Variant Information:")
    println(io, "  Total variants:       $(stats["n_variants"])")
    println(io, "  Rare (MAF<1%):        $(stats["n_rare_variants"])")
    println(io, "  Common (MAF≥1%):      $(stats["n_common_variants"])")
    println(io, "  Mean MAF:             $(round(stats["mean_maf"], digits=4))")
    println(io, "  Mean call rate:       $(round(stats["mean_call_rate"], digits=4))")
    println(io, "")
    println(io, "Phenotype Summary:")
    pheno_stats = stats["phenotype_summary"]
    for (key, value) in pheno_stats
        println(io, "  $key: $value")
    end
    println(io, "═" ^ 60)
end
