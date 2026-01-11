"""
    RareVariantAnalysis.jl

A comprehensive Julia package for assessing rare genetic variation in complex traits,
implementing methods from Zeggini & Morris (Eds.) "Assessing Rare Variation in Complex
Traits: Design and Analysis of Genetic Studies".

This package provides:
- Core data structures for genetic variants and genotype data
- Burden tests (CAST, CMC, WSS, KBAC, VT)
- Variance-component tests (SKAT, SKAT-O, SKAT-Common-Rare)
- Combined and adaptive tests (ACAT, Fisher's method)
- Meta-analysis methods (seqMeta, RAREMETAL)
- Power and sample size calculations
- Quality control and filtering utilities
- Functional annotation and variant weighting
- Family-based analysis methods
- Population genetics utilities
- Visualization tools

# Quick Start

```julia
using RareVariantAnalysis

# Load genetic data
data = load_vcf("study.vcf.gz")

# Define gene regions
genes = load_gene_regions("genes.bed")

# Run SKAT-O analysis
results = skato_analysis(data, genes, phenotype, covariates)

# Visualize results
manhattan_plot(results)
qq_plot(results)
```

# Key Modules

- `Types`: Core data structures
- `IO`: Input/output for VCF, PLINK, and other formats
- `BurdenTests`: Collapsing and burden-based methods
- `VarianceComponent`: SKAT family of tests
- `Combined`: Omnibus and adaptive testing
- `MetaAnalysis`: Multi-study rare variant meta-analysis
- `Power`: Sample size and power calculations
- `QualityControl`: Variant and sample filtering
- `Annotation`: Functional annotation integration
- `FamilyBased`: Family and pedigree-based methods
- `PopGen`: Population genetics utilities
- `Visualization`: Plotting and result display

# Citation

Please cite:
- Zeggini E, Morris A (Eds.). Assessing Rare Variation in Complex Traits. Springer, 2015.
- Wu MC et al. (2011). Rare-variant association testing for sequencing data with the
  sequence kernel association test. Am J Hum Genet.
- Lee S et al. (2012). Optimal unified approach for rare-variant association testing.
  Am J Hum Genet.
"""
module RareVariantAnalysis

using LinearAlgebra
using SparseArrays
using Statistics
using StatsBase
using Distributions
using SpecialFunctions
using StatsFuns
using Random
using Printf
using Dates
using DataFrames
using CSV
using JSON
using Tables
using HypothesisTests
using MultipleTesting
using Optim
using QuadGK
using FFTW
using Combinatorics
using NearestNeighbors
using Interpolations
using ProgressMeter
using PrettyTables
using Logging
using UUIDs

# ==============================================================================
# Core Types and Data Structures
# ==============================================================================

include("types/variants.jl")
include("types/genotypes.jl")
include("types/phenotypes.jl")
include("types/regions.jl")
include("types/results.jl")
include("types/study.jl")

# ==============================================================================
# Input/Output Modules
# ==============================================================================

include("io/vcf.jl")
include("io/plink.jl")
include("io/annotation.jl")
include("io/regions.jl")
include("io/results_export.jl")

# ==============================================================================
# Statistical Utilities
# ==============================================================================

include("stats/distributions.jl")
include("stats/kernels.jl")
include("stats/resampling.jl")
include("stats/regression.jl")
include("stats/eigendecomp.jl")

# ==============================================================================
# Burden Tests
# ==============================================================================

include("burden/cast.jl")
include("burden/cmc.jl")
include("burden/wss.jl")
include("burden/kbac.jl")
include("burden/vt.jl")
include("burden/burden_common.jl")

# ==============================================================================
# Variance-Component Tests
# ==============================================================================

include("skat/skat.jl")
include("skat/skat_o.jl")
include("skat/skat_cr.jl")
include("skat/kernel_functions.jl")
include("skat/pvalue_computation.jl")

# ==============================================================================
# Combined and Adaptive Tests
# ==============================================================================

include("combined/acat.jl")
include("combined/fisher.jl")
include("combined/adaptive.jl")
include("combined/omnibus.jl")

# ==============================================================================
# Meta-Analysis Methods
# ==============================================================================

include("meta/seqmeta.jl")
include("meta/raremetal.jl")
include("meta/effect_size.jl")
include("meta/heterogeneity.jl")

# ==============================================================================
# Power and Sample Size
# ==============================================================================

include("power/sample_size.jl")
include("power/power_analysis.jl")
include("power/effect_size_estimation.jl")
include("power/simulation.jl")

# ==============================================================================
# Quality Control
# ==============================================================================

include("qc/variant_filters.jl")
include("qc/sample_filters.jl")
include("qc/genotype_qc.jl")
include("qc/sequencing_qc.jl")

# ==============================================================================
# Annotation and Weighting
# ==============================================================================

include("annotation/functional.jl")
include("annotation/conservation.jl")
include("annotation/weights.jl")
include("annotation/pathogenicity.jl")

# ==============================================================================
# Family-Based Analysis
# ==============================================================================

include("family/pedigree.jl")
include("family/kinship.jl")
include("family/fbat.jl")
include("family/famrvtest.jl")

# ==============================================================================
# Population Genetics
# ==============================================================================

include("popgen/allele_frequency.jl")
include("popgen/hardy_weinberg.jl")
include("popgen/population_structure.jl")
include("popgen/ancestry.jl")

# ==============================================================================
# Visualization
# ==============================================================================

include("visualization/manhattan.jl")
include("visualization/qq_plot.jl")
include("visualization/regional.jl")
include("visualization/forest.jl")
include("visualization/summary_plots.jl")

# ==============================================================================
# Utilities and Pipelines
# ==============================================================================

include("utils/parallel.jl")
include("utils/logging.jl")
include("utils/config.jl")
include("pipeline/analysis_pipeline.jl")
include("pipeline/workflow.jl")

# ==============================================================================
# Exports - Core Types
# ==============================================================================

export Variant, VariantInfo, SNP, Indel, SV
export GenotypeMatrix, SparseGenotypes, DosageMatrix
export Phenotype, BinaryPhenotype, ContinuousPhenotype
export GeneRegion, GenomicRegion, VariantSet
export TestResult, AnalysisResults, MetaAnalysisResult
export GeneticStudy, CohortData, FamilyStudy

# ==============================================================================
# Exports - I/O Functions
# ==============================================================================

export load_vcf, load_vcf_region, write_vcf
export load_plink, load_plink_bfile, write_plink
export load_bed_regions, load_gene_annotations
export export_results, export_summary

# ==============================================================================
# Exports - Burden Tests
# ==============================================================================

export cast_test, cmc_test, wss_test, kbac_test, vt_test
export burden_test, weighted_burden_test

# ==============================================================================
# Exports - SKAT Family
# ==============================================================================

export skat, skat_o, skat_cr
export compute_skat_pvalue, skat_permutation
export linear_kernel, ibs_kernel, quadratic_kernel

# ==============================================================================
# Exports - Combined Tests
# ==============================================================================

export acat, acat_v, acat_o
export fisher_method, stouffer_method
export adaptive_combination_test, omnibus_test

# ==============================================================================
# Exports - Meta-Analysis
# ==============================================================================

export seqmeta_burden, seqmeta_skat
export raremetal_burden, raremetal_skat
export fixed_effects_meta, random_effects_meta
export cochran_q_test, i_squared

# ==============================================================================
# Exports - Power Analysis
# ==============================================================================

export power_burden_test, power_skat
export sample_size_burden, sample_size_skat
export power_simulation, effect_size_estimate

# ==============================================================================
# Exports - Quality Control
# ==============================================================================

export filter_variants, filter_samples
export maf_filter, call_rate_filter, hwe_filter
export depth_filter, quality_filter
export sample_qc, variant_qc, genotype_qc

# ==============================================================================
# Exports - Annotation
# ==============================================================================

export annotate_variants, functional_weights
export cadd_weights, polyphen_weights, sift_weights
export conservation_weights, combined_annotation_score

# ==============================================================================
# Exports - Family-Based
# ==============================================================================

export read_pedigree, construct_kinship
export fbat_rare, family_skat, famrvtest
export calculate_kinship_coefficient

# ==============================================================================
# Exports - Population Genetics
# ==============================================================================

export estimate_maf, estimate_mac
export hardy_weinberg_test, hwe_exact_test
export population_stratification, pca_correction
export ancestry_estimation, admixture_analysis

# ==============================================================================
# Exports - Visualization
# ==============================================================================

export manhattan_plot, qq_plot
export regional_plot, forest_plot
export gene_burden_plot, variant_effect_plot
export power_curve_plot, meta_forest_plot

# ==============================================================================
# Exports - Utilities
# ==============================================================================

export parallel_analysis, distributed_skat
export setup_logging, log_analysis
export AnalysisConfig, load_config, save_config

# ==============================================================================
# Exports - Pipelines
# ==============================================================================

export run_analysis_pipeline, gene_based_analysis
export rare_variant_workflow, complete_analysis

"""
    version()

Return the current version of RareVariantAnalysis.jl
"""
version() = v"1.0.0"

"""
    cite()

Print citation information for the package and underlying methods.
"""
function cite()
    println("""
    Please cite the following when using RareVariantAnalysis.jl:

    1. Zeggini E, Morris A (Eds.). Assessing Rare Variation in Complex Traits:
       Design and Analysis of Genetic Studies. Springer, 2015.

    2. Wu MC, Lee S, Cai T, Li Y, Boehnke M, Lin X. (2011). Rare-variant
       association testing for sequencing data with the sequence kernel
       association test. Am J Hum Genet. 89(1):82-93.

    3. Lee S, Emond MJ, Bamshad MJ, et al. (2012). Optimal unified approach
       for rare-variant association testing with application to small-sample
       case-control whole-exome sequencing studies. Am J Hum Genet. 91(2):224-237.

    4. Liu Y, Chen S, Li Z, Morrison AC, Boerwinkle E, Lin X. (2019). ACAT:
       A Fast and Powerful P Value Combination Method for Rare-Variant Analysis
       in Sequencing Studies. Am J Hum Genet. 104(3):410-421.
    """)
end

# Initialize module
function __init__()
    @info "RareVariantAnalysis.jl v$(version()) loaded"
    @info "For citation information, call RareVariantAnalysis.cite()"
end

end # module
