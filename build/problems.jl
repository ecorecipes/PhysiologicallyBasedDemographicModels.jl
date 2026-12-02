"""
    PBDMProblem

Central problem type for physiologically based demographic models.
Parameterized by trait types following the StructuredPopulationCore convention.

# Type parameters
- `S`: AbstractPBDMStructure (SingleSpeciesPBDM or MultiSpeciesPBDM)
- `D`: AbstractDensityDependence (DensityIndependent or DensityDependent)
- `T`: AbstractStochasticity (Deterministic or StochasticParameterResampled)
- `Pop`: Population or Vector{Population} type
- `W`: Weather/forcing type
- `P`: Parameters type
"""
struct PBDMProblem{
        S <: AbstractPBDMStructure, D <: AbstractDensityDependence,
        St <: AbstractStochasticity, Pop, W, P,
    }
    structure::S
    density::D
    stochasticity::St
    populations::Pop        # Population or Vector{Population}
    weather::W              # WeatherSeries or function
    tspan::Tuple{Int, Int}   # (day_start, day_end) in calendar days
    p::P                    # Additional parameters
end

# Master constructor
function PBDMProblem(
        structure::AbstractPBDMStructure,
        density::AbstractDensityDependence,
        stochasticity::AbstractStochasticity,
        populations, weather, tspan;
        p = nothing
    )
    return PBDMProblem(
        structure, density, stochasticity,
        populations, weather, tspan, p
    )
end

# Convenience: single population, DI, deterministic
function PBDMProblem(population::Population, weather, tspan::Tuple{Int, Int}; kwargs...)
    return PBDMProblem(
        SingleSpeciesPBDM(), DensityIndependent(), Deterministic(),
        population, weather, tspan; kwargs...
    )
end

# Convenience: single population, density-dependent
function PBDMProblem(
        density::DensityDependent,
        population::Population, weather, tspan::Tuple{Int, Int}; kwargs...
    )
    return PBDMProblem(
        SingleSpeciesPBDM(), density, Deterministic(),
        population, weather, tspan; kwargs...
    )
end

# Convenience: vector of populations → multi-species
function PBDMProblem(
        populations::AbstractVector{<:Population}, weather,
        tspan::Tuple{Int, Int}; kwargs...
    )
    return PBDMProblem(
        MultiSpeciesPBDM(), DensityDependent(), Deterministic(),
        populations, weather, tspan; kwargs...
    )
end

"""
    remake(prob::PBDMProblem; kwargs...)

Create a new PBDMProblem with selected fields replaced.
"""
function remake(
        prob::PBDMProblem;
        structure = prob.structure, density = prob.density,
        stochasticity = prob.stochasticity,
        populations = prob.populations, weather = prob.weather,
        tspan = prob.tspan, p = prob.p
    )
    return PBDMProblem(
        structure, density, stochasticity,
        populations, weather, tspan, p
    )
end

function Base.show(io::IO, prob::PBDMProblem)
    sname = typeof(prob.structure).name.name
    dname = typeof(prob.density).name.name
    stname = typeof(prob.stochasticity).name.name
    return print(io, "PBDMProblem($sname, $dname, $stname, tspan=$(prob.tspan))")
end
