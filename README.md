# RareVariantAnalysis.jl

[![Julia](https://img.shields.io/badge/Julia-1.10%2B-blue.svg)](https://julialang.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

A comprehensive Julia package for assessing rare genetic variation in complex traits, implementing methods from **Zeggini & Morris (Eds.) "Assessing Rare Variation in Complex Traits: Design and Analysis of Genetic Studies"** (Springer, 2015).

## Overview

RareVariantAnalysis.jl provides a complete toolkit for:

- **Burden Tests**: CAST, CMC, WSS/Madsen-Browning, KBAC, VT
- **Variance-Component Tests**: SKAT, SKAT-O, SKAT-Common-Rare
- **Combined Tests**: ACAT, ACAT-V, ACAT-O, Fisher's method, Stouffer's method
- **Meta-Analysis**: seqMeta, RAREMETAL approaches
- **Power Analysis**: Sample size calculations, power simulations
- **Quality Control**: Variant and sample filtering
- **Family-Based Analysis**: TDT, FBAT, family SKAT
- **Visualization**: Manhattan plots, QQ plots, forest plots

## Installation

### Requirements

- Julia 1.10 or later (compatible with Julia 1.12.4)
- 4GB RAM minimum (8GB+ recommended for large datasets)

### Installation Steps

```julia
# Enter package mode by pressing ]
] add https://github.com/your-org/RareVariantAnalysis.jl

# Or for development
] dev https://github.com/your-org/RareVariantAnalysis.jl
```

### Manual Installation

```bash
git clone https://github.com/your-org/RareVariantAnalysis.jl.git
cd RareVariantAnalysis.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Quick Start

```julia
using RareVariantAnalysis

# Load genetic data from VCF
genotypes, samples, variants = load_vcf("study.vcf.gz")

# Load phenotype data
phenotype = load_phenotype("phenotypes.tsv", samples)
covariates = load_covariates("covariates.tsv", samples)

# Define gene regions
genes = load_gene_annotations("genes.gtf")

# Fit null model
null_model = fit_null_model(phenotype, covariates)

# Run gene-based SKAT-O analysis
results = run_skat_o_analysis(genotypes, null_model, genes)

# Export results
export_results(results, "skat_o_results.tsv")

# Generate plots
manhattan = manhattan_plot_data(results, genes=genes)
qq = qq_plot_data(results)
export_plot_data(manhattan, "manhattan.json")
export_plot_data(qq, "qq.json")
```

## Detailed Usage

### Loading Data

```julia
# VCF files (supports .vcf and .vcf.gz)
genotypes = load_vcf("data.vcf.gz")

# PLINK binary format
genotypes = load_plink("data")  # Reads data.bed, data.bim, data.fam

# Specific genomic region
genotypes = load_vcf_region("data.vcf.gz", "chr1", 1000000, 2000000)
```

### Burden Tests

```julia
# Simple burden test
result = burden_test(G, null_model)

# Weighted burden with beta weights (Wu et al. 2011)
weights = beta_weights(mafs)
result = burden_test(G, null_model, weights=weights)

# CAST (Cohort Allelic Sums Test)
result = cast_test(G, null_model)

# CMC (Combined Multivariate and Collapsing)
result = cmc_test(G, null_model)

# WSS (Weighted Sum Statistic / Madsen-Browning)
result = wss_test(G, null_model)

# VT (Variable Threshold)
result = vt_test(G, null_model, thresholds=[0.01, 0.02, 0.05])

# KBAC (Kernel-Based Adaptive Clustering)
result = kbac_test(G, null_model)
```

### SKAT Family

```julia
# Standard SKAT
result = skat(G, null_model)

# SKAT with different kernels
result = skat(G, null_model, kernel=:linear)
result = skat(G, null_model, kernel=:ibs)
result = skat(G, null_model, kernel=:quadratic)

# SKAT-O (optimal unified test)
result = skat_o(G, null_model)

# SKAT-O with custom rho grid
result = skat_o(G, null_model, rho_values=[0.0, 0.25, 0.5, 0.75, 1.0])

# SKAT-Common-Rare
result = skat_cr(G, null_model, maf_threshold=0.01)
```

### Combined and Adaptive Tests

```julia
# ACAT (Aggregated Cauchy Association Test)
pvalues = [burden_result.pvalue, skat_result.pvalue]
result = acat(pvalues)

# ACAT-V (single-variant combination)
result = acat_v(G, null_model)

# ACAT-O (omnibus combining burden, SKAT, ACAT-V)
result = acat_o(G, null_model)

# Other combination methods
result = fisher_combined(pvalues)
result = stouffer_combined(pvalues, weights=sample_sizes)
result = harmonic_mean_pvalue(pvalues)
result = simes_combined(pvalues)

# Omnibus test with all methods
result = omnibus_test(G, null_model, tests=[:burden, :skat, :skat_o])
```

### Meta-Analysis

```julia
# Prepare study summaries
summaries = [
    compute_seqmeta_summary(G1, null1, study_id="Study1"),
    compute_seqmeta_summary(G2, null2, study_id="Study2"),
    compute_seqmeta_summary(G3, null3, study_id="Study3")
]

# seqMeta-style burden meta-analysis
result = seqmeta_burden(summaries)

# seqMeta-style SKAT
result = seqmeta_skat(summaries)

# Effect size meta-analysis
betas = [study1.beta, study2.beta, study3.beta]
ses = [study1.se, study2.se, study3.se]

beta_meta, se_meta, pvalue = fixed_effect_meta(betas, ses)
beta_meta, se_meta, pvalue, tau_sq = random_effect_meta(betas, ses)

# Heterogeneity assessment
I2, Q, q_pvalue = compute_heterogeneity(betas, ses)
result = assess_heterogeneity(betas, ses, tau_method=:reml)
```

### Power and Sample Size

```julia
# Power calculation for burden test
result = power_burden(
    n_samples=10000,
    alpha=5e-8,
    cumulative_maf=0.01,
    effect_size=0.3
)

# Power for SKAT
result = power_skat(
    n_samples=10000,
    alpha=5e-8,
    n_variants=50,
    maf_mean=0.005,
    effect_variance=0.1,
    prop_causal=0.2
)

# Sample size calculation
n_required = sample_size_burden(
    alpha=5e-8,
    power=0.8,
    cumulative_maf=0.01,
    effect_size=0.3
)

# Power simulation
params = SimulationParams(
    n_samples=5000,
    n_variants=50,
    prop_causal=0.2,
    n_simulations=1000
)
power = power_simulation(params)
```

### Quality Control

```julia
# Variant QC
params = VariantQCParams(
    min_call_rate=0.95,
    hwe_pvalue=1e-6,
    min_maf=0.0,
    max_maf=0.5,
    min_mac=5
)
passing_idx, qc_results = filter_variants(G, params)

# Sample QC
sample_params = SampleQCParams(
    max_missing_rate=0.05,
    min_het_rate=0.0,
    max_het_rate=0.5
)
passing_samples, sample_qc = filter_samples(G, sample_params)

# Kinship/relatedness
kinship = compute_kinship_matrix(G, method=:gcta)
unrelated_idx = select_unrelated(kinship, threshold=0.125)
```

### Annotation and Weighting

```julia
# Load functional annotations
annotations = load_vep_annotations("vep_output.txt")
cadd_scores = load_cadd_scores("cadd_scores.tsv")

# Compute functional weights
weights = compute_variant_weights(annotations, mafs,
                                   method=:combined,
                                   maf_weight=:beta)

# Run weighted analysis
result = skat(G, null_model, weights=weights)
```

### Family-Based Analysis

```julia
# Load pedigree
pedigrees = load_pedigree("families.fam")

# TDT for single variant
result = tdt_test(child_geno, father_geno, mother_geno, affected)

# Family-based SKAT
result = fbskat(G, pedigrees, kinship=kinship_matrix)
```

## Output Formats

Results can be exported in multiple formats:

```julia
# Tab-separated (default)
export_results(results, "results.tsv")

# CSV
export_results(results, "results.csv", format=:csv)

# JSON (includes all parameters)
export_results(results, "results.json", format=:json)

# Manhattan plot format
export_for_manhattan(results, "manhattan_data.tsv", genes=genes)

# QQ plot format
export_for_qq(results, "qq_data.tsv")

# Complete report package
files = create_results_report(results, output_dir="results/", prefix="analysis")
```

## Performance Tips

1. **Memory Efficiency**: For large datasets, use SparseGenotypes:
   ```julia
   sparse_geno = to_sparse(genotypes)
   ```

2. **Parallel Processing**: Use Julia's built-in parallelism:
   ```julia
   using Distributed
   addprocs(4)
   @everywhere using RareVariantAnalysis
   results = pmap(gene -> gene_skat(study, gene), genes)
   ```

3. **Streaming VCF**: Process large VCF files without loading entirely:
   ```julia
   for record in VCFReader("large_file.vcf.gz")
       process_variant(record)
   end
   ```

## Citation

If you use RareVariantAnalysis.jl, please cite:

```bibtex
@book{zeggini2015assessing,
  title={Assessing Rare Variation in Complex Traits: Design and Analysis of Genetic Studies},
  editor={Zeggini, Eleftheria and Morris, Andrew},
  year={2015},
  publisher={Springer}
}

@article{wu2011rare,
  title={Rare-variant association testing for sequencing data with the sequence kernel association test},
  author={Wu, Michael C and Lee, Seunggeun and Cai, Tianxi and Li, Yun and Boehnke, Michael and Lin, Xihong},
  journal={The American Journal of Human Genetics},
  volume={89},
  number={1},
  pages={82--93},
  year={2011}
}

@article{lee2012optimal,
  title={Optimal unified approach for rare-variant association testing with application to small-sample case-control whole-exome sequencing studies},
  author={Lee, Seunggeun and Emond, Mary J and Bamshad, Michael J and others},
  journal={The American Journal of Human Genetics},
  volume={91},
  number={2},
  pages={224--237},
  year={2012}
}

@article{liu2019acat,
  title={ACAT: A fast and powerful p value combination method for rare-variant analysis in sequencing studies},
  author={Liu, Yaowu and Chen, Sixing and Li, Zilin and Morrison, Alanna C and Boerwinkle, Eric and Lin, Xihong},
  journal={The American Journal of Human Genetics},
  volume={104},
  number={3},
  pages={410--421},
  year={2019}
}
```

## Running Tests

```bash
cd RareVariantAnalysis.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

Or run specific test sets:
```julia
using Test
include("test/runtests.jl")
```

## Contributing

Contributions are welcome! Please:

1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Submit a pull request

## License

MIT License - see LICENSE file for details.

## Support

- **Issues**: GitHub Issues
- **Documentation**: https://your-org.github.io/RareVariantAnalysis.jl/

## Acknowledgments

This package implements methods from numerous published works. We thank the authors of:

- SKAT (Wu et al., 2011)
- SKAT-O (Lee et al., 2012)
- ACAT (Liu et al., 2019)
- seqMeta (Voorman et al.)
- RAREMETAL (Feng et al., 2014)
- And many others referenced in the documentation
