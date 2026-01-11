# ==============================================================================
# Pedigree Data Structures and Utilities
# ==============================================================================
#
# Implementation of pedigree handling for family-based rare variant analysis.
#
# Based on: Zeggini & Morris, Chapter 11 - Family-Based Studies
# ==============================================================================

"""
    Individual

Individual in a pedigree.

# Fields
- `id::String`: Individual ID
- `family_id::String`: Family ID
- `father_id::String`: Father's ID (0 if unknown)
- `mother_id::String`: Mother's ID (0 if unknown)
- `sex::Int`: Sex (1=male, 2=female, 0=unknown)
- `affection::Int`: Affection status (1=unaffected, 2=affected, 0=unknown)
"""
struct Individual
    id::String
    family_id::String
    father_id::String
    mother_id::String
    sex::Int
    affection::Int
end

"""
    Pedigree

Collection of individuals forming a pedigree.

# Fields
- `individuals::Vector{Individual}`: All individuals
- `family_id::String`: Family identifier
- `id_to_idx::Dict{String,Int}`: Map from ID to index
"""
struct Pedigree
    individuals::Vector{Individual}
    family_id::String
    id_to_idx::Dict{String, Int}

    function Pedigree(individuals::Vector{Individual})
        fam_id = isempty(individuals) ? "" : individuals[1].family_id
        id_map = Dict(ind.id => i for (i, ind) in enumerate(individuals))
        new(individuals, fam_id, id_map)
    end
end

"""
    PedigreeCollection

Collection of multiple pedigrees.

# Fields
- `pedigrees::Dict{String,Pedigree}`: Pedigrees indexed by family ID
- `all_individuals::Vector{Individual}`: All individuals across families
"""
struct PedigreeCollection
    pedigrees::Dict{String, Pedigree}
    all_individuals::Vector{Individual}

    function PedigreeCollection(pedigrees::Dict{String, Pedigree})
        all = Individual[]
        for (_, ped) in pedigrees
            append!(all, ped.individuals)
        end
        new(pedigrees, all)
    end
end

"""
    load_pedigree(filename::String) -> PedigreeCollection

Load pedigree from PLINK .fam or PED file.

# Arguments
- `filename`: Path to pedigree file

# Returns
- `PedigreeCollection`: Loaded pedigrees
"""
function load_pedigree(filename::String)::PedigreeCollection
    individuals = Individual[]

    open(filename, "r") do io
        for line in eachline(io)
            fields = split(strip(line))
            if length(fields) >= 6
                push!(individuals, Individual(
                    fields[2],  # Individual ID
                    fields[1],  # Family ID
                    fields[3],  # Father ID
                    fields[4],  # Mother ID
                    parse(Int, fields[5]),  # Sex
                    parse(Int, fields[6])   # Affection
                ))
            end
        end
    end

    # Group by family
    families = Dict{String, Vector{Individual}}()
    for ind in individuals
        if !haskey(families, ind.family_id)
            families[ind.family_id] = Individual[]
        end
        push!(families[ind.family_id], ind)
    end

    # Create pedigrees
    pedigrees = Dict{String, Pedigree}()
    for (fam_id, members) in families
        pedigrees[fam_id] = Pedigree(members)
    end

    PedigreeCollection(pedigrees)
end

"""
    is_founder(ind::Individual) -> Bool

Check if individual is a founder (no parents in pedigree).
"""
function is_founder(ind::Individual)::Bool
    return ind.father_id == "0" && ind.mother_id == "0"
end

"""
    get_parents(ped::Pedigree, ind::Individual) -> Tuple{Union{Individual,Nothing}, Union{Individual,Nothing}}

Get parents of an individual.

# Returns
- Tuple of (father, mother), Nothing if not in pedigree
"""
function get_parents(ped::Pedigree, ind::Individual)::Tuple{Union{Individual,Nothing}, Union{Individual,Nothing}}
    father = haskey(ped.id_to_idx, ind.father_id) ?
             ped.individuals[ped.id_to_idx[ind.father_id]] : nothing
    mother = haskey(ped.id_to_idx, ind.mother_id) ?
             ped.individuals[ped.id_to_idx[ind.mother_id]] : nothing
    return (father, mother)
end

"""
    get_children(ped::Pedigree, ind::Individual) -> Vector{Individual}

Get children of an individual.
"""
function get_children(ped::Pedigree, ind::Individual)::Vector{Individual}
    children = Individual[]
    for i in ped.individuals
        if i.father_id == ind.id || i.mother_id == ind.id
            push!(children, i)
        end
    end
    return children
end

"""
    get_siblings(ped::Pedigree, ind::Individual; full_only::Bool=true) -> Vector{Individual}

Get siblings of an individual.

# Arguments
- `ped`: Pedigree
- `ind`: Individual
- `full_only`: Only return full siblings (same parents)
"""
function get_siblings(ped::Pedigree, ind::Individual; full_only::Bool=true)::Vector{Individual}
    siblings = Individual[]

    for i in ped.individuals
        if i.id == ind.id
            continue
        end

        if full_only
            if i.father_id == ind.father_id && i.mother_id == ind.mother_id &&
               i.father_id != "0" && i.mother_id != "0"
                push!(siblings, i)
            end
        else
            if (i.father_id == ind.father_id && i.father_id != "0") ||
               (i.mother_id == ind.mother_id && i.mother_id != "0")
                push!(siblings, i)
            end
        end
    end

    return siblings
end

"""
    is_trio(ped::Pedigree) -> Bool

Check if pedigree is a simple trio (child + both parents).
"""
function is_trio(ped::Pedigree)::Bool
    if length(ped.individuals) != 3
        return false
    end

    n_founders = count(is_founder, ped.individuals)
    n_children = 3 - n_founders

    return n_founders == 2 && n_children == 1
end

"""
    get_trios(peds::PedigreeCollection) -> Vector{Tuple{Individual,Individual,Individual}}

Extract all complete trios from pedigree collection.

# Returns
- Vector of (child, father, mother) tuples
"""
function get_trios(peds::PedigreeCollection)::Vector{Tuple{Individual,Individual,Individual}}
    trios = Tuple{Individual,Individual,Individual}[]

    for (_, ped) in peds.pedigrees
        for ind in ped.individuals
            if !is_founder(ind) &&
               haskey(ped.id_to_idx, ind.father_id) &&
               haskey(ped.id_to_idx, ind.mother_id)

                father = ped.individuals[ped.id_to_idx[ind.father_id]]
                mother = ped.individuals[ped.id_to_idx[ind.mother_id]]
                push!(trios, (ind, father, mother))
            end
        end
    end

    return trios
end

"""
    compute_kinship_coefficient(ped::Pedigree, ind1::Individual, ind2::Individual) -> Float64

Compute kinship coefficient between two individuals.

# Returns
- Kinship coefficient (0.5 for self, 0.25 for parent-child, 0.125 for half-sibs, etc.)
"""
function compute_kinship_coefficient(ped::Pedigree, ind1::Individual, ind2::Individual)::Float64
    # Same individual
    if ind1.id == ind2.id
        return 0.5
    end

    # Both founders - assume unrelated
    if is_founder(ind1) && is_founder(ind2)
        return 0.0
    end

    # Recursive computation
    # φ(A,B) = 0.5 * (φ(A, father(B)) + φ(A, mother(B)))

    if !is_founder(ind2)
        father, mother = get_parents(ped, ind2)
        k_father = father !== nothing ? compute_kinship_coefficient(ped, ind1, father) : 0.0
        k_mother = mother !== nothing ? compute_kinship_coefficient(ped, ind1, mother) : 0.0
        return 0.5 * (k_father + k_mother)
    else
        # ind2 is founder, ind1 is not
        father, mother = get_parents(ped, ind1)
        k_father = father !== nothing ? compute_kinship_coefficient(ped, father, ind2) : 0.0
        k_mother = mother !== nothing ? compute_kinship_coefficient(ped, mother, ind2) : 0.0
        return 0.5 * (k_father + k_mother)
    end
end

"""
    compute_kinship_matrix(ped::Pedigree) -> Matrix{Float64}

Compute pedigree-based kinship matrix.

# Returns
- Kinship matrix (2 × kinship = expected IBD sharing)
"""
function compute_kinship_matrix(ped::Pedigree)::Matrix{Float64}
    n = length(ped.individuals)
    K = zeros(n, n)

    for i in 1:n
        for j in i:n
            k = compute_kinship_coefficient(ped, ped.individuals[i], ped.individuals[j])
            K[i, j] = k
            K[j, i] = k
        end
    end

    return K
end

"""
    identify_informative_families(peds::PedigreeCollection;
                                   min_affected::Int=1,
                                   require_unaffected::Bool=true) -> Vector{String}

Identify families informative for association testing.

# Arguments
- `peds`: Pedigree collection
- `min_affected`: Minimum number of affected individuals
- `require_unaffected`: Require at least one unaffected

# Returns
- Vector of informative family IDs
"""
function identify_informative_families(peds::PedigreeCollection;
                                        min_affected::Int=1,
                                        require_unaffected::Bool=true)::Vector{String}
    informative = String[]

    for (fam_id, ped) in peds.pedigrees
        n_affected = count(i -> i.affection == 2, ped.individuals)
        n_unaffected = count(i -> i.affection == 1, ped.individuals)

        if n_affected >= min_affected
            if !require_unaffected || n_unaffected >= 1
                push!(informative, fam_id)
            end
        end
    end

    return informative
end

"""
    summarize_pedigrees(peds::PedigreeCollection) -> Dict{String, Any}

Summarize pedigree collection.
"""
function summarize_pedigrees(peds::PedigreeCollection)::Dict{String, Any}
    n_families = length(peds.pedigrees)
    n_individuals = length(peds.all_individuals)

    family_sizes = [length(ped.individuals) for (_, ped) in peds.pedigrees]

    n_affected = count(i -> i.affection == 2, peds.all_individuals)
    n_unaffected = count(i -> i.affection == 1, peds.all_individuals)
    n_founders = count(is_founder, peds.all_individuals)

    trios = get_trios(peds)

    Dict{String, Any}(
        "n_families" => n_families,
        "n_individuals" => n_individuals,
        "n_affected" => n_affected,
        "n_unaffected" => n_unaffected,
        "n_founders" => n_founders,
        "n_trios" => length(trios),
        "mean_family_size" => mean(family_sizes),
        "max_family_size" => maximum(family_sizes),
        "family_size_distribution" => family_sizes
    )
end

