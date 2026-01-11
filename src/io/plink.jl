# ==============================================================================
# PLINK File Input/Output
# ==============================================================================
#
# This module provides functions for reading and writing PLINK format files,
# including binary bed/bim/fam and text ped/map formats.
#
# Based on: PLINK 1.9/2.0 file format specifications
# Reference: Purcell et al. (2007) PLINK: a tool set for whole-genome
#            association and population-based linkage analyses.
# ==============================================================================

"""
    PLINKBinaryHeader

Header information from PLINK binary (.bed) file.

# Fields
- `magic_number::UInt16`: File magic number (should be 0x1b6c)
- `mode::UInt8`: SNP-major (0x01) or individual-major (0x00)
- `n_samples::Int`: Number of samples
- `n_variants::Int`: Number of variants
"""
struct PLINKBinaryHeader
    magic_number::UInt16
    mode::UInt8
    n_samples::Int
    n_variants::Int
end

"""
    PLINKVariant

Variant information from .bim file.

# Fields
- `chromosome::String`: Chromosome
- `id::String`: Variant ID
- `cm_position::Float64`: Genetic position in centimorgans
- `bp_position::Int64`: Physical position in base pairs
- `allele1::String`: Allele 1 (typically minor/alternate)
- `allele2::String`: Allele 2 (typically major/reference)
"""
struct PLINKVariant
    chromosome::String
    id::String
    cm_position::Float64
    bp_position::Int64
    allele1::String
    allele2::String
end

"""
    PLINKSample

Sample information from .fam file.

# Fields
- `family_id::String`: Family ID
- `individual_id::String`: Individual ID
- `paternal_id::String`: Father's ID (0 = missing)
- `maternal_id::String`: Mother's ID (0 = missing)
- `sex::Int8`: Sex (1 = male, 2 = female, 0 = unknown)
- `phenotype::Float64`: Phenotype (-9/0 = missing, 1 = unaffected, 2 = affected, or quantitative)
"""
struct PLINKSample
    family_id::String
    individual_id::String
    paternal_id::String
    maternal_id::String
    sex::Int8
    phenotype::Float64
end

# ==============================================================================
# BIM File Functions
# ==============================================================================

"""
    read_bim(filename::String) -> Vector{PLINKVariant}

Read variant information from a PLINK .bim file.

# Arguments
- `filename`: Path to .bim file

# Returns
- Vector of PLINKVariant structures

# File Format
Tab-separated with columns:
1. Chromosome (1-22, X, Y, XY, MT)
2. Variant ID
3. Genetic position (cM)
4. Physical position (bp)
5. Allele 1
6. Allele 2
"""
function read_bim(filename::String)::Vector{PLINKVariant}
    variants = PLINKVariant[]

    open(filename, "r") do io
        for line in eachline(io)
            fields = split(line, '\t')
            length(fields) >= 6 || continue

            variant = PLINKVariant(
                String(fields[1]),                          # chromosome
                String(fields[2]),                          # id
                parse(Float64, fields[3]),                  # cm_position
                parse(Int64, fields[4]),                    # bp_position
                String(fields[5]),                          # allele1
                String(fields[6])                           # allele2
            )

            push!(variants, variant)
        end
    end

    return variants
end

"""
    write_bim(filename::String, variants::Vector{PLINKVariant})

Write variant information to a PLINK .bim file.
"""
function write_bim(filename::String, variants::Vector{PLINKVariant})
    open(filename, "w") do io
        for v in variants
            println(io, join([v.chromosome, v.id, v.cm_position, v.bp_position,
                             v.allele1, v.allele2], '\t'))
        end
    end
end

# ==============================================================================
# FAM File Functions
# ==============================================================================

"""
    read_fam(filename::String) -> Vector{PLINKSample}

Read sample information from a PLINK .fam file.

# Arguments
- `filename`: Path to .fam file

# Returns
- Vector of PLINKSample structures

# File Format
Space/tab-separated with columns:
1. Family ID
2. Individual ID
3. Paternal ID
4. Maternal ID
5. Sex (1=male, 2=female, 0=unknown)
6. Phenotype (-9/0=missing, 1=unaffected, 2=affected, or quantitative)
"""
function read_fam(filename::String)::Vector{PLINKSample}
    samples = PLINKSample[]

    open(filename, "r") do io
        for line in eachline(io)
            fields = split(line)
            length(fields) >= 6 || continue

            sample = PLINKSample(
                String(fields[1]),                          # family_id
                String(fields[2]),                          # individual_id
                String(fields[3]),                          # paternal_id
                String(fields[4]),                          # maternal_id
                parse(Int8, fields[5]),                     # sex
                parse(Float64, fields[6])                   # phenotype
            )

            push!(samples, sample)
        end
    end

    return samples
end

"""
    write_fam(filename::String, samples::Vector{PLINKSample})

Write sample information to a PLINK .fam file.
"""
function write_fam(filename::String, samples::Vector{PLINKSample})
    open(filename, "w") do io
        for s in samples
            println(io, join([s.family_id, s.individual_id, s.paternal_id,
                             s.maternal_id, s.sex, s.phenotype], ' '))
        end
    end
end

# ==============================================================================
# BED File Functions
# ==============================================================================

# PLINK genotype encoding (2-bit per genotype)
# 00 = homozygous A1 (usually minor allele) - coded as 2
# 01 = missing - coded as -1
# 10 = heterozygous - coded as 1
# 11 = homozygous A2 (usually major allele) - coded as 0
const PLINK_GENO_DECODE = Int8[2, -1, 1, 0]

"""
    read_bed_header(filename::String, n_samples::Int) -> PLINKBinaryHeader

Read and validate PLINK .bed file header.
"""
function read_bed_header(filename::String, n_samples::Int)::PLINKBinaryHeader
    open(filename, "r") do io
        # Read magic number (2 bytes)
        magic1 = read(io, UInt8)
        magic2 = read(io, UInt8)

        magic1 == 0x6c && magic2 == 0x1b ||
            throw(ArgumentError("Invalid PLINK .bed file: bad magic number"))

        # Read mode byte
        mode = read(io, UInt8)

        mode == 0x01 ||
            throw(ArgumentError("Only SNP-major mode is supported"))

        # Calculate number of variants from file size
        bytes_per_variant = div(n_samples + 3, 4)
        file_size = filesize(filename)
        data_size = file_size - 3  # Subtract header bytes

        n_variants = div(data_size, bytes_per_variant)

        PLINKBinaryHeader(0x1b6c, mode, n_samples, n_variants)
    end
end

"""
    read_bed(filename::String, n_samples::Int, n_variants::Int) -> Matrix{Int8}

Read genotype data from PLINK .bed file.

# Arguments
- `filename`: Path to .bed file
- `n_samples`: Number of samples
- `n_variants`: Number of variants

# Returns
- Matrix{Int8}: Genotype matrix (variants × samples)
  - -1: missing
  - 0: homozygous reference
  - 1: heterozygous
  - 2: homozygous alternate
"""
function read_bed(filename::String, n_samples::Int, n_variants::Int)::Matrix{Int8}
    bytes_per_variant = div(n_samples + 3, 4)
    genotypes = zeros(Int8, n_variants, n_samples)

    open(filename, "r") do io
        # Skip header
        seek(io, 3)

        buffer = zeros(UInt8, bytes_per_variant)

        for v in 1:n_variants
            read!(io, buffer)

            sample_idx = 1
            for byte_idx in 1:bytes_per_variant
                byte = buffer[byte_idx]

                for shift in 0:2:6
                    sample_idx > n_samples && break

                    geno_bits = (byte >> shift) & 0x03
                    genotypes[v, sample_idx] = PLINK_GENO_DECODE[geno_bits + 1]

                    sample_idx += 1
                end
            end
        end
    end

    return genotypes
end

"""
    write_bed(filename::String, genotypes::Matrix{Int8})

Write genotype data to PLINK .bed file (SNP-major mode).

# Arguments
- `filename`: Output file path
- `genotypes`: Genotype matrix (variants × samples)
"""
function write_bed(filename::String, genotypes::Matrix{Int8})
    n_variants, n_samples = size(genotypes)
    bytes_per_variant = div(n_samples + 3, 4)

    # Encoding: 0->11, 1->10, 2->00, -1->01
    encode_geno = Dict{Int8, UInt8}(Int8(0) => 0x03, Int8(1) => 0x02,
                                     Int8(2) => 0x00, Int8(-1) => 0x01)

    open(filename, "w") do io
        # Write header
        write(io, UInt8(0x6c))  # Magic byte 1
        write(io, UInt8(0x1b))  # Magic byte 2
        write(io, UInt8(0x01))  # SNP-major mode

        for v in 1:n_variants
            sample_idx = 1
            for byte_idx in 1:bytes_per_variant
                byte = UInt8(0)

                for shift in 0:2:6
                    sample_idx > n_samples && break

                    geno = genotypes[v, sample_idx]
                    geno_bits = encode_geno[geno]
                    byte |= (geno_bits << shift)

                    sample_idx += 1
                end

                write(io, byte)
            end
        end
    end
end

# ==============================================================================
# High-Level I/O Functions
# ==============================================================================

"""
    load_plink(prefix::String; kwargs...) -> Tuple{GenotypeMatrix, Vector{VariantInfo}, DataFrame}

Load PLINK binary files (.bed/.bim/.fam).

# Arguments
- `prefix`: File prefix (without extensions)
- `variants`: Optional vector of variant indices to load
- `samples`: Optional vector of sample indices to load
- `maf_filter`: Minimum MAF threshold (default: 0.0)
- `max_missing`: Maximum missing rate (default: 1.0)

# Returns
- `GenotypeMatrix`: Genotype data
- `Vector{VariantInfo}`: Variant information
- `DataFrame`: Sample information (pedigree)

# Example
```julia
geno, variants, samples = load_plink("study_data")
```
"""
function load_plink(prefix::String;
                    variant_indices::Union{Vector{Int}, Nothing}=nothing,
                    sample_indices::Union{Vector{Int}, Nothing}=nothing,
                    maf_filter::Float64=0.0,
                    max_missing::Float64=1.0)::Tuple{GenotypeMatrix, Vector{VariantInfo}, DataFrame}

    bed_file = "$prefix.bed"
    bim_file = "$prefix.bim"
    fam_file = "$prefix.fam"

    # Check files exist
    isfile(bed_file) || throw(ArgumentError("BED file not found: $bed_file"))
    isfile(bim_file) || throw(ArgumentError("BIM file not found: $bim_file"))
    isfile(fam_file) || throw(ArgumentError("FAM file not found: $fam_file"))

    # Read metadata
    plink_variants = read_bim(bim_file)
    plink_samples = read_fam(fam_file)

    n_samples_total = length(plink_samples)
    n_variants_total = length(plink_variants)

    # Read genotypes
    genotypes = read_bed(bed_file, n_samples_total, n_variants_total)

    # Apply sample filter
    if sample_indices !== nothing
        genotypes = genotypes[:, sample_indices]
        plink_samples = plink_samples[sample_indices]
    end

    # Convert to VariantInfo
    variants = VariantInfo[]
    for (i, pv) in enumerate(plink_variants)
        # Calculate MAF and missing rate
        gt_vec = genotypes[i, :]
        valid_gt = filter(g -> g >= 0, gt_vec)

        if isempty(valid_gt)
            continue
        end

        missing_rate = 1.0 - length(valid_gt) / length(gt_vec)
        if missing_rate > max_missing
            continue
        end

        af = sum(valid_gt) / (2 * length(valid_gt))
        maf = min(af, 1.0 - af)

        if maf < maf_filter
            continue
        end

        var_info = VariantInfo(
            id = pv.id,
            chromosome = pv.chromosome,
            position = pv.bp_position,
            ref = pv.allele2,  # A2 is typically major/reference
            alt = [pv.allele1], # A1 is typically minor/alternate
            info = Dict{String,Any}(
                "MAF" => maf,
                "cM" => pv.cm_position
            )
        )

        push!(variants, var_info)
    end

    # Apply variant filter
    if variant_indices !== nothing
        keep_idx = intersect(variant_indices, 1:n_variants_total)
        genotypes = genotypes[keep_idx, :]
    end

    # Create sample DataFrame
    sample_df = DataFrame(
        FID = [s.family_id for s in plink_samples],
        IID = [s.individual_id for s in plink_samples],
        Father = [s.paternal_id for s in plink_samples],
        Mother = [s.maternal_id for s in plink_samples],
        Sex = [s.sex for s in plink_samples],
        Phenotype = [s.phenotype for s in plink_samples]
    )

    # Create sample IDs (FID_IID)
    sample_ids = ["$(s.family_id)_$(s.individual_id)" for s in plink_samples]
    variant_ids = [v.id for v in variants]

    geno = GenotypeMatrix(genotypes, sample_ids, variant_ids)

    return (geno, variants, sample_df)
end

"""
    load_plink_bfile(prefix::String; kwargs...) -> CohortData

Convenience function to load PLINK files into a CohortData structure.

# Arguments
- `prefix`: File prefix

# Returns
- `CohortData`: Complete cohort data object
"""
function load_plink_bfile(prefix::String; kwargs...)::CohortData
    geno, variants, sample_df = load_plink(prefix; kwargs...)

    # Extract phenotype from FAM file
    pheno_values = sample_df.Phenotype
    sample_ids = geno.sample_ids

    # Convert PLINK phenotype coding
    # -9 or 0 = missing, 1 = unaffected, 2 = affected
    is_binary = all(p -> p in (-9.0, 0.0, 1.0, 2.0), pheno_values)

    phenotype = if is_binary
        binary_values = Int8[]
        for p in pheno_values
            if p in (-9.0, 0.0)
                push!(binary_values, Int8(-1))
            elseif p == 1.0
                push!(binary_values, Int8(0))
            else
                push!(binary_values, Int8(1))
            end
        end
        BinaryPhenotype(
            name = "phenotype",
            values = binary_values,
            sample_ids = sample_ids
        )
    else
        # Continuous phenotype
        cont_values = Float64[]
        for p in pheno_values
            push!(cont_values, p in (-9.0,) ? NaN : p)
        end
        Phenotype(
            name = "phenotype",
            values = cont_values,
            sample_ids = sample_ids
        )
    end

    # Create covariates from sex (if not missing)
    sex_values = sample_df.Sex
    if any(s -> s > 0, sex_values)
        sex_cov = Float64.(sex_values)
        sex_cov[sex_values .== 0] .= NaN
        sex_cov[sex_values .== 1] .= 0.0  # Male = 0
        sex_cov[sex_values .== 2] .= 1.0  # Female = 1

        covariates = Covariates(
            names = ["sex"],
            data = reshape(sex_cov, length(sex_cov), 1),
            sample_ids = sample_ids,
            categorical = [true]
        )
    else
        covariates = nothing
    end

    CohortData(
        name = basename(prefix),
        genotypes = geno,
        phenotype = phenotype,
        covariates = covariates
    )
end

"""
    write_plink(prefix::String, genotypes::GenotypeMatrix,
                variants::Vector{VariantInfo}, phenotype::AbstractPhenotype;
                family_ids::Union{Vector{String}, Nothing}=nothing)

Write data to PLINK binary format.

# Arguments
- `prefix`: Output file prefix
- `genotypes`: Genotype data
- `variants`: Variant information
- `phenotype`: Phenotype data
- `family_ids`: Optional family IDs (defaults to "0")
"""
function write_plink(prefix::String, genotypes::GenotypeMatrix,
                     variants::Vector{VariantInfo}, phenotype::AbstractPhenotype;
                     family_ids::Union{Vector{String}, Nothing}=nothing)

    n_variants, n_samples = size(genotypes.data)

    # Validate dimensions
    length(variants) == n_variants ||
        throw(DimensionMismatch("Variant count mismatch"))
    length(phenotype) == n_samples ||
        throw(DimensionMismatch("Sample count mismatch"))

    # Default family IDs
    if family_ids === nothing
        family_ids = fill("0", n_samples)
    end

    # Write BIM file
    plink_variants = PLINKVariant[]
    for v in variants
        pv = PLINKVariant(
            v.chromosome,
            v.id,
            0.0,  # cM position (unknown)
            v.position,
            length(v.alt) > 0 ? v.alt[1] : ".",
            v.ref
        )
        push!(plink_variants, pv)
    end
    write_bim("$prefix.bim", plink_variants)

    # Write FAM file
    pheno_values = get_values(phenotype)
    is_binary = phenotype isa BinaryPhenotype

    plink_samples = PLINKSample[]
    for (i, sample_id) in enumerate(genotypes.sample_ids)
        fid = family_ids[i]
        iid = sample_id

        # Convert phenotype to PLINK coding
        pval = pheno_values[i]
        plink_pheno = if is_binary
            pval == 1.0 ? 2.0 : (pval == 0.0 ? 1.0 : -9.0)
        else
            isnan(pval) ? -9.0 : pval
        end

        ps = PLINKSample(fid, iid, "0", "0", Int8(0), plink_pheno)
        push!(plink_samples, ps)
    end
    write_fam("$prefix.fam", plink_samples)

    # Write BED file
    write_bed("$prefix.bed", genotypes.data)
end

# ==============================================================================
# Utility Functions
# ==============================================================================

"""
    plink_allele_count(geno::GenotypeMatrix, variant_idx::Int) -> NamedTuple

Calculate allele counts for a variant in PLINK format.
"""
function plink_allele_count(geno::GenotypeMatrix, variant_idx::Int)
    gt = geno.data[variant_idx, :]
    valid = gt[gt .>= 0]

    n_aa = sum(valid .== 2)  # A1/A1
    n_ab = sum(valid .== 1)  # A1/A2
    n_bb = sum(valid .== 0)  # A2/A2
    n_missing = sum(gt .< 0)

    (n_aa=n_aa, n_ab=n_ab, n_bb=n_bb, n_missing=n_missing,
     maf=(2*n_aa + n_ab) / (2*(n_aa + n_ab + n_bb)))
end

"""
    convert_vcf_to_plink(vcf_file::String, output_prefix::String; kwargs...)

Convert VCF file to PLINK binary format.
"""
function convert_vcf_to_plink(vcf_file::String, output_prefix::String; kwargs...)
    geno, variants = load_vcf(vcf_file; kwargs...)

    # Create dummy phenotype
    phenotype = Phenotype(
        name = "pheno",
        values = fill(-9.0, n_samples(geno)),
        sample_ids = geno.sample_ids
    )

    write_plink(output_prefix, geno, variants, phenotype)
end
