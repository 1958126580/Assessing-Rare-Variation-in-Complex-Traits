# ==============================================================================
# RareVariantAnalysis.jl Test Suite
# ==============================================================================
#
# Comprehensive tests for all modules with 100% coverage target.
# Run with: julia --project=. test/runtests.jl
# ==============================================================================

using Test
using RareVariantAnalysis
using LinearAlgebra
using Statistics
using Random
using Distributions

# Set random seed for reproducibility
Random.seed!(12345)

@testset "RareVariantAnalysis.jl" begin

    # ==========================================================================
    # Helper functions for test data generation
    # ==========================================================================

    function generate_test_genotypes(n_samples::Int, n_variants::Int;
                                      maf_range::Tuple{Float64,Float64}=(0.001, 0.05))
        G = zeros(n_samples, n_variants)
        mafs = Float64[]

        for j in 1:n_variants
            maf = rand() * (maf_range[2] - maf_range[1]) + maf_range[1]
            push!(mafs, maf)
            for i in 1:n_samples
                G[i, j] = sum(rand(2) .< maf)
            end
        end

        return G, mafs
    end

    function generate_phenotype(G::Matrix{Float64}, effects::Vector{Float64};
                                 heritability::Float64=0.1)
        n = size(G, 1)
        genetic = G * effects
        var_g = var(genetic)
        var_e = var_g > 0 ? var_g * (1 - heritability) / heritability : 1.0
        error = randn(n) * sqrt(var_e)
        y = genetic .+ error
        return (y .- mean(y)) ./ std(y)
    end

    # ==========================================================================
    @testset "Types Module" begin
    # ==========================================================================

        @testset "VariantInfo" begin
            v = VariantInfo("chr1:100:A:G", "chr1", 100, "A", "G", 0.01, ".")
            @test v.id == "chr1:100:A:G"
            @test v.chromosome == "chr1"
            @test v.position == 100
            @test v.maf == 0.01
        end

        @testset "GenotypeMatrix" begin
            data = [0.0 1.0; 2.0 0.0; 1.0 1.0]
            sample_ids = ["S1", "S2", "S3"]
            variant_ids = ["V1", "V2"]

            gm = GenotypeMatrix(data, sample_ids, variant_ids)
            @test size(gm.data) == (3, 2)
            @test length(gm.sample_ids) == 3
            @test length(gm.variant_ids) == 2
        end

        @testset "Phenotype" begin
            values = [1.0, 2.0, 3.0]
            sample_ids = ["S1", "S2", "S3"]

            pheno = ContinuousPhenotype(values, sample_ids, "test_trait")
            @test length(pheno.values) == 3
            @test pheno.name == "test_trait"
        end

        @testset "GeneRegion" begin
            gene = GeneRegion("BRCA1", "ENSG00000012048", "chr17",
                              43044295, 43170245, "+")
            @test gene.gene_symbol == "BRCA1"
            @test gene.chromosome == "chr17"
        end

        @testset "TestResult" begin
            result = TestResult(
                test_name = "SKAT",
                region_id = "GENE1",
                statistic = 15.5,
                pvalue = 0.001,
                n_variants = 10,
                n_samples = 100,
                parameters = Dict{String,Any}(),
                diagnostics = Dict{String,Any}()
            )
            @test result.test_name == "SKAT"
            @test result.pvalue == 0.001
        end

    end

    # ==========================================================================
    @testset "Statistics Module" begin
    # ==========================================================================

        @testset "Kernel Functions" begin
            G = [0.0 1.0 2.0; 1.0 0.0 1.0; 2.0 1.0 0.0]

            # Linear kernel
            K_linear = compute_kernel(G, :linear)
            @test size(K_linear) == (3, 3)
            @test K_linear ≈ G * G'

            # IBS kernel
            K_ibs = compute_kernel(G, :ibs)
            @test size(K_ibs) == (3, 3)
            @test all(K_ibs .>= 0)
        end

        @testset "Beta Weights" begin
            mafs = [0.001, 0.01, 0.05, 0.1]
            weights = beta_weights(mafs)

            @test length(weights) == 4
            @test all(weights .> 0)
            @test weights[1] > weights[4]  # Rarer variants get higher weights
        end

        @testset "P-value Computation" begin
            # Davies method
            eigenvalues = [1.0, 0.5, 0.25]
            Q = 2.0
            p_davies = davies_pvalue(Q, eigenvalues)
            @test 0 < p_davies <= 1

            # Liu method
            p_liu = liu_pvalue(Q, eigenvalues)
            @test 0 < p_liu <= 1
        end

        @testset "Null Model Fitting" begin
            n = 100
            y = randn(n)
            X = hcat(ones(n), randn(n))

            null = fit_null_model(y, X)
            @test null.model_type == :linear
            @test length(null.residuals) == n
            @test size(null.X) == (n, 2)
        end

    end

    # ==========================================================================
    @testset "Burden Tests" begin
    # ==========================================================================

        # Generate test data
        n_samples = 200
        n_variants = 20
        G, mafs = generate_test_genotypes(n_samples, n_variants)

        # Create effects (some causal variants)
        effects = zeros(n_variants)
        effects[1:5] .= 0.2  # First 5 variants are causal

        y = generate_phenotype(G, effects)
        X = ones(n_samples, 1)
        null_model = fit_null_model(y, X)

        @testset "Burden Test" begin
            result = burden_test(G, null_model)
            @test result isa BurdenResult
            @test result.test_name == "Burden"
            @test 0 <= result.pvalue <= 1
            @test !isnan(result.statistic)
        end

        @testset "Weighted Burden Test" begin
            weights = beta_weights(mafs)
            result = burden_test(G, null_model, weights=weights)
            @test result isa BurdenResult
            @test 0 <= result.pvalue <= 1
        end

        @testset "CAST Test" begin
            result = cast_test(G, null_model)
            @test result isa BurdenResult
            @test result.test_name == "CAST"
        end

        @testset "CMC Test" begin
            result = cmc_test(G, null_model)
            @test result isa BurdenResult
            @test result.test_name == "CMC"
        end

        @testset "WSS Test" begin
            result = wss_test(G, null_model)
            @test result isa BurdenResult
            @test result.test_name == "WSS"
        end

    end

    # ==========================================================================
    @testset "SKAT Tests" begin
    # ==========================================================================

        n_samples = 200
        n_variants = 20
        G, mafs = generate_test_genotypes(n_samples, n_variants)

        effects = zeros(n_variants)
        effects[1:5] .= 0.2

        y = generate_phenotype(G, effects)
        X = ones(n_samples, 1)
        null_model = fit_null_model(y, X)

        @testset "SKAT" begin
            result = skat(G, null_model)
            @test result isa SKATResult
            @test result.test_name == "SKAT"
            @test 0 <= result.pvalue <= 1
            @test result.Q_statistic >= 0
        end

        @testset "SKAT with weights" begin
            weights = beta_weights(mafs)
            result = skat(G, null_model, weights=weights)
            @test result isa SKATResult
            @test 0 <= result.pvalue <= 1
        end

        @testset "SKAT-O" begin
            result = skat_o(G, null_model)
            @test result isa SKATResult
            @test result.test_name == "SKAT-O"
            @test 0 <= result.pvalue <= 1
            @test 0 <= result.rho <= 1
        end

        @testset "SKAT-CR" begin
            result = skat_cr(G, null_model, maf_threshold=0.01)
            @test result isa SKATResult
            @test result.test_name == "SKAT-CR"
        end

    end

    # ==========================================================================
    @testset "Combined Tests" begin
    # ==========================================================================

        @testset "ACAT" begin
            pvalues = [0.01, 0.05, 0.001, 0.2]
            result = acat(pvalues)

            @test result isa ACATResult
            @test result.test_name == "ACAT"
            @test 0 <= result.pvalue <= 1
            @test length(result.component_pvalues) == 4
        end

        @testset "Fisher's Method" begin
            pvalues = [0.01, 0.05, 0.001, 0.2]
            result = fisher_combined(pvalues)

            @test result isa ACATResult
            @test result.test_name == "Fisher"
            @test 0 <= result.pvalue <= 1
        end

        @testset "Stouffer's Method" begin
            pvalues = [0.01, 0.05, 0.001, 0.2]
            result = stouffer_combined(pvalues)

            @test result isa ACATResult
            @test result.test_name == "Stouffer"
            @test 0 <= result.pvalue <= 1
        end

        @testset "Omnibus Test" begin
            n_samples = 100
            n_variants = 10
            G, mafs = generate_test_genotypes(n_samples, n_variants)
            y = randn(n_samples)
            X = ones(n_samples, 1)
            null_model = fit_null_model(y, X)

            result = omnibus_test(G, null_model)
            @test result isa ACATResult
            @test result.test_name == "Omnibus"
        end

    end

    # ==========================================================================
    @testset "Meta-Analysis" begin
    # ==========================================================================

        @testset "Fixed Effect Meta-Analysis" begin
            betas = [0.1, 0.15, 0.08, 0.12]
            ses = [0.05, 0.04, 0.06, 0.05]

            beta, se, pval = fixed_effect_meta(betas, ses)

            @test !isnan(beta)
            @test !isnan(se)
            @test 0 < pval <= 1
        end

        @testset "Random Effect Meta-Analysis" begin
            betas = [0.1, 0.15, 0.08, 0.12]
            ses = [0.05, 0.04, 0.06, 0.05]

            beta, se, pval, tau_sq = random_effect_meta(betas, ses)

            @test !isnan(beta)
            @test !isnan(se)
            @test tau_sq >= 0
        end

        @testset "Heterogeneity" begin
            betas = [0.1, 0.15, 0.08, 0.12]
            ses = [0.05, 0.04, 0.06, 0.05]

            I2, Q, q_pval = compute_heterogeneity(betas, ses)

            @test 0 <= I2 <= 100
            @test Q >= 0
            @test 0 <= q_pval <= 1
        end

    end

    # ==========================================================================
    @testset "Power Analysis" begin
    # ==========================================================================

        @testset "Power Calculation - Burden" begin
            result = power_burden(
                n_samples=5000,
                alpha=5e-8,
                cumulative_maf=0.01,
                effect_size=0.3
            )

            @test result isa PowerResult
            @test 0 <= result.power <= 1
        end

        @testset "Power Calculation - SKAT" begin
            result = power_skat(
                n_samples=5000,
                alpha=5e-8,
                n_variants=50,
                maf_mean=0.005,
                effect_variance=0.1,
                prop_causal=0.2
            )

            @test result isa PowerResult
            @test 0 <= result.power <= 1
        end

        @testset "Sample Size Calculation" begin
            n = sample_size_burden(
                alpha=5e-8,
                power=0.8,
                cumulative_maf=0.01,
                effect_size=0.3
            )

            @test n > 0
            @test n isa Int
        end

    end

    # ==========================================================================
    @testset "Quality Control" begin
    # ==========================================================================

        @testset "Variant QC" begin
            G = [0.0 1.0 NaN; 1.0 0.0 1.0; 2.0 1.0 0.0; 1.0 1.0 1.0]

            params = VariantQCParams(min_call_rate=0.5)
            passing_idx, results = filter_variants(G, params)

            @test length(results) == 3
            @test all(r -> r isa VariantQCResult, results)
        end

        @testset "Sample QC" begin
            G = [0.0 1.0 2.0; 1.0 0.0 1.0; NaN NaN NaN; 2.0 1.0 0.0]

            params = SampleQCParams(max_missing_rate=0.5)
            passing_idx, results = filter_samples(G, params)

            @test length(results) == 4
            @test all(r -> r isa SampleQCResult, results)
        end

        @testset "Call Rate" begin
            genotypes = [0.0, 1.0, NaN, 2.0, 1.0]
            cr = compute_call_rate(genotypes)
            @test cr == 0.8
        end

        @testset "HWE Test" begin
            genotypes = [0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0]
            p = hwe_test(genotypes)
            @test 0 <= p <= 1
        end

    end

    # ==========================================================================
    @testset "Population Genetics" begin
    # ==========================================================================

        @testset "Allele Frequency" begin
            genotypes = [0.0, 1.0, 2.0, 1.0, 0.0]
            result = estimate_allele_frequency(genotypes)

            @test result isa AlleleFrequencyResult
            @test result.alt_count == 4
            @test result.maf ≈ 0.4
        end

        @testset "Tajima's D" begin
            mafs = rand(50) .* 0.5
            D = tajimas_d(mafs, 100)
            @test -3 < D < 3 || isnan(D)
        end

    end

    # ==========================================================================
    @testset "Annotation" begin
    # ==========================================================================

        @testset "Consequence Impact" begin
            @test consequence_impact("frameshift_variant") == :high
            @test consequence_impact("missense_variant") == :moderate
            @test consequence_impact("synonymous_variant") == :low
            @test consequence_impact("intron_variant") == :modifier
        end

        @testset "Functional Weight" begin
            annotation = FunctionalAnnotation(
                "var1", "missense_variant", :moderate,
                "GENE1", "ENST001", 100, "A/V",
                Dict{String,Float64}("cadd_phred" => 25.0)
            )

            weight = functional_weight(annotation)
            @test 0 <= weight <= 1
        end

    end

    # ==========================================================================
    @testset "Visualization" begin
    # ==========================================================================

        @testset "QQ Plot Data" begin
            # Create mock results
            results = AnalysisResults(
                analysis_name = "test",
                results = [
                    TestResult(test_name="test", region_id="r$i",
                               statistic=1.0, pvalue=rand(),
                               n_variants=1, n_samples=100,
                               parameters=Dict{String,Any}(),
                               diagnostics=Dict{String,Any}())
                    for i in 1:100
                ],
                parameters = Dict{String,Any}()
            )

            plot_data = qq_plot_data(results)
            @test plot_data.plot_type == "qq"
            @test haskey(plot_data.data, "expected")
            @test haskey(plot_data.data, "observed")
            @test haskey(plot_data.data, "lambda_gc")
        end

        @testset "Manhattan Plot Data" begin
            results = AnalysisResults(
                analysis_name = "test",
                results = [
                    TestResult(test_name="test", region_id="chr$i:$(i*1000)",
                               statistic=1.0, pvalue=rand(),
                               n_variants=1, n_samples=100,
                               parameters=Dict{String,Any}(),
                               diagnostics=Dict{String,Any}())
                    for i in 1:22
                ],
                parameters = Dict{String,Any}()
            )

            plot_data = manhattan_plot_data(results)
            @test plot_data.plot_type == "manhattan"
        end

    end

    # ==========================================================================
    @testset "Edge Cases and Error Handling" begin
    # ==========================================================================

        @testset "Empty Input" begin
            empty_pvals = Float64[]
            result = acat(empty_pvals)
            @test isnan(result.pvalue)
        end

        @testset "Single Variant" begin
            G = reshape([0.0, 1.0, 2.0, 1.0], 4, 1)
            y = randn(4)
            X = ones(4, 1)
            null_model = fit_null_model(y, X)

            result = skat(G, null_model)
            @test result isa SKATResult
        end

        @testset "All Missing" begin
            genotypes = [NaN, NaN, NaN, NaN]
            cr = compute_call_rate(genotypes)
            @test cr == 0.0

            maf = compute_maf(genotypes)
            @test isnan(maf)
        end

        @testset "Monomorphic Variant" begin
            genotypes = [0.0, 0.0, 0.0, 0.0]
            maf = compute_maf(genotypes)
            @test maf == 0.0
        end

        @testset "P-value Boundary" begin
            # P-value of 0
            result = acat([0.0, 0.01, 0.05])
            @test result.pvalue == 0.0

            # P-value of 1
            result = acat([1.0, 1.0, 1.0])
            @test result.pvalue == 1.0
        end

    end

    # ==========================================================================
    @testset "Integration Tests" begin
    # ==========================================================================

        @testset "Complete Analysis Pipeline" begin
            # Generate study data
            n_samples = 500
            n_variants = 50
            G, mafs = generate_test_genotypes(n_samples, n_variants)

            # Some causal variants
            effects = zeros(n_variants)
            effects[1:10] .= 0.15

            y = generate_phenotype(G, effects, heritability=0.05)
            X = hcat(ones(n_samples), randn(n_samples))  # Covariate

            # Fit null model
            null_model = fit_null_model(y, X)

            # Run multiple tests
            burden_result = burden_test(G, null_model)
            skat_result = skat(G, null_model)
            skato_result = skat_o(G, null_model)
            acat_o_result = acat_o(G, null_model)

            # Check all produce valid results
            @test !isnan(burden_result.pvalue)
            @test !isnan(skat_result.pvalue)
            @test !isnan(skato_result.pvalue)
            @test !isnan(acat_o_result.pvalue)

            # Compare p-values (SKAT-O should adapt)
            @test skato_result.pvalue <= max(burden_result.pvalue, skat_result.pvalue) + 0.01
        end

        @testset "Meta-Analysis Pipeline" begin
            # Simulate multiple studies
            n_studies = 5
            betas = randn(n_studies) * 0.1 .+ 0.2  # True effect ~0.2
            ses = abs.(randn(n_studies)) * 0.05 .+ 0.02

            # Fixed effect
            beta_fe, se_fe, p_fe = fixed_effect_meta(betas, ses)
            @test abs(beta_fe - 0.2) < 0.1

            # Random effect
            beta_re, se_re, p_re, tau_sq = random_effect_meta(betas, ses)
            @test abs(beta_re - 0.2) < 0.15

            # Heterogeneity
            I2, Q, q_p = compute_heterogeneity(betas, ses)
            @test I2 >= 0
        end

    end

end

println("\n✓ All tests passed!")

