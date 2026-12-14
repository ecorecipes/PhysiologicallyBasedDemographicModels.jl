"""
OrdinaryDiffEq extension for PhysiologicallyBasedDemographicModels.jl

Provides `solve` methods for:
1. `ContinuousPBDMProblem` — aggregate-biomass ODEs (linear chain trick)
2. `PSPMProblem` — McKendrick–von Foerster PDE via method of lines

Activated automatically when `using OrdinaryDiffEq` is called alongside
the main package.
"""
module OrdinaryDiffEqExt

using PhysiologicallyBasedDemographicModels
using OrdinaryDiffEq

import PhysiologicallyBasedDemographicModels:
    solve_continuous, solve_pspm, staged_species_stage_totals,
    ContinuousPBDMProblem, ContinuousPBDMSolution,
    PSPMProblem, PSPMSpecies, AbstractPSPMSpecies,
    PSPMStage, StagedPSPMSpecies, n_pspm_stages,
    FixedMeshUpwind, EscalatorBoxcarTrain, CharacteristicMethod,
    ImplicitFixedMeshUpwind, ImplicitEscalatorBoxcarTrain, ImplicitCharacteristicMethod,
    LaxFriedrichsUpwind, ImplicitLaxFriedrichsUpwind,
    ContinuousSpecies, ContinuousTrophicLink,
    _total_substages, _get_temperature, species_total_ranges, DEFAULT_N_MESH,
    FraserGilbertResponse, HollingTypeII, HollingTypeIII,
    development_rate, respiration_rate, acquire

# ============================================================================
# 1. ContinuousPBDMProblem → ODEProblem (Linear Chain Trick)
# ============================================================================

"""
    _build_ode_rhs(prob::ContinuousPBDMProblem)

Build the ODE right-hand-side function for the linear chain trick formulation.

State vector layout: for each species, for each stage j, k_j substage masses
W_{j,1}, ..., W_{j,k_j} are concatenated.

The ODE for substage ℓ of stage j of species i is:

  dW/dt = r_j · g_j(T) · W_{prev} - (r_j · g_j(T) + μ_j · g_j(T) + σ_i) · W

where:
- r_j = k_j / τ_j (Erlang flow rate)
- g_j(T) = development_rate(dev_j, T(t)) (degree-day rate)
- μ_j = background mortality per degree-day
- σ_i = trophic stress (consumption by predators)
- W_{prev} is the previous substage (or inflow for ℓ=1)

For basal resources (species with intrinsic_rate > 0), the first substage
additionally receives logistic growth input.
"""
function _build_ode_rhs(prob::ContinuousPBDMProblem)
    species = prob.species
    links = prob.links
    T_forcing = prob.T_forcing
    n_sp = length(species)

    # Pre-compute index ranges for each species and each stage
    # species_offsets[i] = starting index for species i
    # stage_ranges[i][j] = UnitRange for substages of stage j of species i
    species_offsets = Int[]
    stage_ranges = Vector{Vector{UnitRange{Int}}}()
    idx = 1
    for sp in species
        push!(species_offsets, idx)
        sr = UnitRange{Int}[]
        for j in 1:sp.n_stages
            push!(sr, idx:(idx + sp.k[j] - 1))
            idx += sp.k[j]
        end
        push!(stage_ranges, sr)
    end

    # Build name → index lookup
    name_to_idx = Dict{Symbol, Int}(sp.name => i for (i, sp) in enumerate(species))

    # Build consumer/resource link lookup
    # consumers_of[i] = [(consumer_idx, consumer_species), ...]
    consumers_of = Dict{Int, Vector{Int}}()
    resources_of = Dict{Int, Vector{Int}}()
    for link in links
        ci = get(name_to_idx, link.consumer, 0)
        ri = get(name_to_idx, link.resource, 0)
        ci > 0 && ri > 0 || continue
        push!(get!(consumers_of, ri, Int[]), ci)
        push!(get!(resources_of, ci, Int[]), ri)
    end

    function rhs!(du, u, p, t)
        T_c = _get_temperature(T_forcing, t)

        # Phase 1: Compute total biomass per species
        totals = zeros(n_sp)
        for i in 1:n_sp
            offset = species_offsets[i]
            n_sub = _total_substages(species[i])
            for idx in offset:(offset + n_sub - 1)
                totals[i] += u[idx]
            end
        end

        # Phase 2: Compute trophic acquisition and consumption
        # acquisition[i] = total biomass acquired by species i from resources
        # consumed_from[i] = total biomass consumed from species i by predators
        acquisition = zeros(n_sp)
        consumed_from = zeros(n_sp)

        for i in 1:n_sp
            sp = species[i]
            if haskey(resources_of, i) && !isempty(resources_of[i])
                # Consumer: compute demand-driven acquisition from each resource
                demand = sp.demand_rate * totals[i]
                for ri in resources_of[i]
                    supply = totals[ri]
                    acq = _ode_acquire(sp.fr, supply, demand)
                    acquisition[i] += sp.conversion_efficiency * acq
                    consumed_from[ri] += acq
                end
            end
        end

        # Phase 3: Compute du/dt for each substage
        for i in 1:n_sp
            sp = species[i]
            total_i = totals[i]

            # Per-capita consumption rate from predators
            predation_rate = total_i > 0 ? consumed_from[i] / total_i : 0.0

            # Per-capita acquisition rate (for consumers)
            acq_rate = total_i > 0 ? acquisition[i] / total_i : 0.0

            for j in 1:sp.n_stages
                r = stage_ranges[i][j]
                k_j = sp.k[j]
                r_j = k_j / sp.τ[j]  # Erlang flow rate
                g_j = development_rate(sp.dev_rate[j], T_c)  # DD/day at current T
                μ_j = sp.μ[j]

                # Respiration rate (per-capita per day)
                R_i = respiration_rate(sp.resp, T_c)

                for ℓ in 1:k_j
                    idx = r[ℓ]
                    W = u[idx]

                    # Developmental flow
                    flow_rate = r_j * g_j
                    mortality = μ_j * g_j

                    # Inflow from previous substage
                    if ℓ == 1 && j == 1
                        # First substage of first stage
                        if sp.intrinsic_rate > 0
                            # Basal resource: logistic growth as inflow
                            inflow = sp.intrinsic_rate * total_i * (1.0 - total_i / sp.carrying_capacity)
                            inflow = max(0.0, inflow)
                        else
                            # Consumer: acquisition feeds into first substage
                            inflow = acq_rate * total_i
                        end
                    elseif ℓ == 1
                        # First substage of stage j: receives outflow from last substage of stage j-1
                        prev_r = stage_ranges[i][j - 1]
                        prev_last = prev_r[end]
                        prev_flow_rate = sp.k[j - 1] / sp.τ[j - 1]
                        prev_g = development_rate(sp.dev_rate[j - 1], T_c)
                        inflow = prev_flow_rate * prev_g * u[prev_last]
                    else
                        # Internal substage: receives from previous substage
                        inflow = flow_rate * u[idx - 1]
                    end

                    # Outflow + mortality + predation + respiration
                    du[idx] = inflow - flow_rate * W - mortality * W - predation_rate * W - R_i * W
                end
            end
        end
        return
    end

    return rhs!
end

"""
Acquire biomass (ODE-safe, no branching on zero for AD compatibility).
"""
function _ode_acquire(fr::FraserGilbertResponse, supply, demand)
    (demand <= 0 || supply <= 0) && return 0.0
    return demand * (1.0 - exp(-fr.a * supply / demand))
end

function _ode_acquire(fr::HollingTypeII, supply, demand)
    supply <= 0 && return 0.0
    return fr.a * supply / (1.0 + fr.a * fr.h * supply) * (demand > 0 ? demand / (demand + 1.0e-10) : 0.0)
end

function _ode_acquire(fr, supply, demand)
    return acquire(fr, supply, demand)
end

"""
    PhysiologicallyBasedDemographicModels.solve_continuous(
        prob::ContinuousPBDMProblem; alg=nothing, kwargs...)

Solve an aggregate-biomass ODE PBDM problem.

# Arguments
- `prob`: The continuous PBDM problem
- `alg`: ODE solver algorithm (default: auto-selected by OrdinaryDiffEq)
- `kwargs...`: Passed to OrdinaryDiffEq.solve (e.g., `abstol`, `reltol`, `saveat`)

# Returns
`ContinuousPBDMSolution` with time series, species trajectories, and the raw SciML solution.
"""
function PhysiologicallyBasedDemographicModels.solve_continuous(
        prob::ContinuousPBDMProblem;
        alg = nothing, kwargs...
    )

    rhs! = _build_ode_rhs(prob)

    ode_prob = ODEProblem(rhs!, prob.u0, prob.tspan, prob.p)

    if alg === nothing
        sol = OrdinaryDiffEq.solve(ode_prob; kwargs...)
    else
        sol = OrdinaryDiffEq.solve(ode_prob, alg; kwargs...)
    end

    # Convert to ContinuousPBDMSolution
    t_vec = Float64.(sol.t)
    n_states = length(prob.u0)
    n_t = length(t_vec)

    u_mat = zeros(n_states, n_t)
    for (j, ui) in enumerate(sol.u)
        u_mat[:, j] = ui
    end

    sp_ranges = species_total_ranges(prob)
    sp_names = [sp.name for sp in prob.species]
    retcode = Symbol(string(sol.retcode))

    return ContinuousPBDMSolution{Float64, typeof(sol)}(
        t_vec, u_mat, sp_names, sp_ranges, retcode, sol
    )
end

# ============================================================================
# 2. PSPMProblem → ODEProblem (McKendrick–von Foerster PDE discretization)
# ============================================================================

"""
    PhysiologicallyBasedDemographicModels.solve_pspm(
        prob::PSPMProblem; alg=nothing, kwargs...)

Solve a size-structured population model by discretizing the
McKendrick–von Foerster PDE and solving the resulting ODE system.

Dispatches on `prob.method` — eight methods following Joshi et al. (2023):

**Explicit methods** (default `Tsit5()` solver):
- `FixedMeshUpwind`: first-order upwind finite differences on a fixed grid
- `EscalatorBoxcarTrain`: cohort-tracking method (de Roos 1988)
- `CharacteristicMethod`: boundary-tracking along characteristics
- `LaxFriedrichsUpwind`: Lax-Friedrichs flux for extra diffusive stability

**Semi-implicit methods** (default `Rosenbrock23()` stiff solver):
- `ImplicitFixedMeshUpwind`: IFMU with implicit mortality
- `ImplicitEscalatorBoxcarTrain`: IEBT with implicit mortality
- `ImplicitCharacteristicMethod`: ICM with implicit mortality
- `ImplicitLaxFriedrichsUpwind`: IFMU-LF with implicit mortality

# Returns
`ContinuousPBDMSolution` with size-density state trajectories.
"""
function PhysiologicallyBasedDemographicModels.solve_pspm(
        prob::PSPMProblem; alg = nothing, kwargs...
    )
    return _solve_pspm(prob, prob.method; alg = alg, kwargs...)
end

# ============================================================================
# Helper: wrap ODE solution into ContinuousPBDMSolution
# ============================================================================

function _wrap_pspm_solution(sol, u0, prob, sp_ranges)
    t_vec = Float64.(sol.t)
    n_states = length(u0)
    n_t = length(t_vec)
    u_mat = zeros(n_states, n_t)
    for (j, ui) in enumerate(sol.u)
        u_mat[:, j] = ui
    end
    sp_names = [sp.name for sp in prob.species]
    retcode = Symbol(string(sol.retcode))
    return ContinuousPBDMSolution{Float64, typeof(sol)}(
        t_vec, u_mat, sp_names, sp_ranges, retcode, sol
    )
end

# ============================================================================
# Helper: solve an ODEProblem with default algorithm selection
# ============================================================================

function _solve_ode(ode_prob, alg, stiff::Bool; kwargs...)
    if alg !== nothing
        return OrdinaryDiffEq.solve(ode_prob, alg; kwargs...)
    elseif stiff
        return OrdinaryDiffEq.solve(ode_prob, Rosenbrock23(); kwargs...)
    else
        return OrdinaryDiffEq.solve(ode_prob; kwargs...)
    end
end

function _make_ode_problem(rhs!, u0, tspan, p)
    ode_fn = OrdinaryDiffEq.SciMLBase.ODEFunction{true, OrdinaryDiffEq.SciMLBase.NoSpecialize}(rhs!)
    return ODEProblem(ode_fn, u0, tspan, p)
end

function _solve_cohort_pspm(
        rhs!, u0, prob, sp_ranges, alg, stiff::Bool,
        tstops::Vector{Float64}, internalize!; kwargs...
    )
    t0, t1 = float(prob.tspan[1]), float(prob.tspan[2])
    if isempty(tstops)
        ode_prob = _make_ode_problem(rhs!, u0, prob.tspan, prob.p)
        sol = _solve_ode(ode_prob, alg, stiff; kwargs...)
        return _wrap_pspm_solution(sol, u0, prob, sp_ranges)
    end

    # Parse optional saveat from kwargs so piecewise integration respects caller's saveat
    kw_dict = Dict{Symbol, Any}(kwargs)
    has_saveat = haskey(kw_dict, :saveat)
    save_times = nothing
    if has_saveat
        sa = pop!(kw_dict, :saveat)
        if sa isa Number
            dt_s = float(sa)
            save_times = dt_s > 0.0 ? collect(t0:dt_s:t1) : [t0, t1]
        elseif sa isa AbstractVector
            save_times = Float64.(sa)
        else
            has_saveat = false
        end
    end
    base_kwargs = (; kw_dict...)

    # Build piecewise intervals [t0, tstops[1]], ..., [tstops[end], t1]
    edges = Float64[t0]
    append!(edges, tstops)
    push!(edges, t1)

    t_out = Float64[]
    u_out = Vector{Vector{Float64}}()
    u_curr = copy(u0)
    last_sol = nothing
    retcode = :Success
    eps_t = 1.0e-11 * max(1.0, abs(t0), abs(t1))

    if has_saveat
        # Save t0 if requested
        if any(ts -> abs(ts - t0) <= eps_t, save_times)
            push!(t_out, t0)
            push!(u_out, copy(u_curr))
        end
    else
        push!(t_out, t0)
        push!(u_out, copy(u_curr))
    end

    ode_fn = OrdinaryDiffEq.SciMLBase.ODEFunction{true, OrdinaryDiffEq.SciMLBase.NoSpecialize}(rhs!)
    n_seg = length(edges) - 1
    for seg in 1:n_seg
        ta = edges[seg]
        tb = edges[seg + 1]
        ode_prob = ODEProblem(ode_fn, u_curr, (ta, tb), prob.p)
        if has_saveat
            seg_saves = [ts for ts in save_times if ts > ta + eps_t && ts <= tb + eps_t]
            if isempty(seg_saves)
                seg_sol = _solve_ode(
                    ode_prob, alg, stiff;
                    save_everystep = false, save_start = false, save_end = true, base_kwargs...
                )
            else
                seg_sol = _solve_ode(
                    ode_prob, alg, stiff;
                    saveat = seg_saves, save_start = false, save_end = true, base_kwargs...
                )
                for ts in seg_saves
                    idx_s = findfirst(tj -> abs(Float64(tj) - ts) <= eps_t, seg_sol.t)
                    if idx_s !== nothing
                        push!(t_out, Float64(seg_sol.t[idx_s]))
                        push!(u_out, copy(seg_sol.u[idx_s]))
                    end
                end
            end
        else
            seg_sol = _solve_ode(ode_prob, alg, stiff; base_kwargs...)
            for (tj, uj) in zip(seg_sol.t, seg_sol.u)
                if tj > ta + eps_t
                    push!(t_out, Float64(tj))
                    push!(u_out, copy(uj))
                end
            end
        end

        last_sol = seg_sol
        rc = Symbol(string(seg_sol.retcode))
        if rc != :Success && rc != :ReturnCode_Success
            retcode = rc
            break
        end

        u_curr = copy(seg_sol.u[end])
        if seg < n_seg
            internalize!(u_curr, tb)
        end
    end

    n_states = length(u0)
    n_t = length(t_out)
    u_mat = zeros(n_states, n_t)
    for (j, uj) in enumerate(u_out)
        u_mat[:, j] = uj
    end
    sp_names = [sp.name for sp in prob.species]
    return ContinuousPBDMSolution{Float64, typeof(last_sol)}(
        t_out, u_mat, sp_names, sp_ranges, retcode, last_sol
    )
end

# ============================================================================
# 2a. Fixed Mesh Upwind (FMU) — explicit
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::FixedMeshUpwind;
        alg = nothing, kwargs...
    )
    n_mesh = something(method.n_mesh, DEFAULT_N_MESH)
    if _has_staged(prob)
        meshes, u0, sp_ranges = _init_staged_fmu_state(prob, n_mesh)
        rhs! = _build_staged_fmu_rhs(prob, meshes, n_mesh, :upwind)
    else
        meshes, u0, sp_ranges = _init_fmu_state(prob, n_mesh)
        rhs! = _build_fmu_rhs(prob, meshes, n_mesh, :upwind)
    end
    ode_prob = _make_ode_problem(rhs!, u0, prob.tspan, prob.p)
    sol = _solve_ode(ode_prob, alg, false; kwargs...)
    return _wrap_pspm_solution(sol, u0, prob, sp_ranges)
end

# ============================================================================
# 2b. Implicit Fixed Mesh Upwind (IFMU) — semi-implicit / stiff
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::ImplicitFixedMeshUpwind;
        alg = nothing, kwargs...
    )
    n_mesh = method.n_mesh
    if _has_staged(prob)
        meshes, u0, sp_ranges = _init_staged_fmu_state(prob, n_mesh)
        rhs! = _build_staged_fmu_rhs(prob, meshes, n_mesh, :upwind)
    else
        meshes, u0, sp_ranges = _init_fmu_state(prob, n_mesh)
        rhs! = _build_fmu_rhs(prob, meshes, n_mesh, :upwind)
    end
    ode_prob = _make_ode_problem(rhs!, u0, prob.tspan, prob.p)
    sol = _solve_ode(ode_prob, alg, true; kwargs...)
    return _wrap_pspm_solution(sol, u0, prob, sp_ranges)
end

# ============================================================================
# 2c. Lax-Friedrichs Upwind (FMU-LF) — explicit with numerical diffusion
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::LaxFriedrichsUpwind;
        alg = nothing, kwargs...
    )
    n_mesh = method.n_mesh
    if _has_staged(prob)
        meshes, u0, sp_ranges = _init_staged_fmu_state(prob, n_mesh)
        rhs! = _build_staged_fmu_rhs(prob, meshes, n_mesh, :lax_friedrichs)
    else
        meshes, u0, sp_ranges = _init_fmu_state(prob, n_mesh)
        rhs! = _build_fmu_rhs(prob, meshes, n_mesh, :lax_friedrichs)
    end
    ode_prob = _make_ode_problem(rhs!, u0, prob.tspan, prob.p)
    sol = _solve_ode(ode_prob, alg, false; kwargs...)
    return _wrap_pspm_solution(sol, u0, prob, sp_ranges)
end

# ============================================================================
# 2d. Implicit Lax-Friedrichs Upwind (IFMU-LF) — semi-implicit LF
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::ImplicitLaxFriedrichsUpwind;
        alg = nothing, kwargs...
    )
    n_mesh = method.n_mesh
    if _has_staged(prob)
        meshes, u0, sp_ranges = _init_staged_fmu_state(prob, n_mesh)
        rhs! = _build_staged_fmu_rhs(prob, meshes, n_mesh, :lax_friedrichs)
    else
        meshes, u0, sp_ranges = _init_fmu_state(prob, n_mesh)
        rhs! = _build_fmu_rhs(prob, meshes, n_mesh, :lax_friedrichs)
    end
    ode_prob = _make_ode_problem(rhs!, u0, prob.tspan, prob.p)
    sol = _solve_ode(ode_prob, alg, true; kwargs...)
    return _wrap_pspm_solution(sol, u0, prob, sp_ranges)
end

function _cohort_tstops(tspan, dt_cb::Float64)
    t0, t1 = float(tspan[1]), float(tspan[2])
    span = t1 - t0
    span <= 0.0 && return Float64[]
    dt = dt_cb > 0.0 ? min(dt_cb, span / 2.0) : span / 20.0
    return collect((t0 + dt):dt:(t1 - 1.0e-9 * max(1.0, abs(t1))))
end

function _ebt_internalize_species!(u, offset::Int, max_c::Int, x_birth::Float64, x_max::Float64, g_birth::Float64, dt_cb::Float64; next_n1_idx::Int = 0)
    # 1. Remove cohorts that have reached x_max (transferring to next stage if staged)
    for c in 2:max_c
        xi = offset + 2 * (c - 1) + 1
        ni = offset + 2 * (c - 1) + 2
        if u[xi] >= x_max || u[ni] <= 0.0
            if next_n1_idx > 0 && u[xi] >= x_max && u[ni] > 0.0
                u[next_n1_idx] += u[ni]
            end
            u[xi] = x_birth
            u[ni] = 0.0
        end
    end

    # 2. Internalize boundary cohort (slot 1) if it has positive mass
    x1 = offset + 1
    n1 = offset + 2
    n_new = u[n1]
    if n_new > 0.0 && max_c >= 2
        # Find an empty interior slot
        free_c = 0
        for c in 2:max_c
            if u[offset + 2 * (c - 1) + 2] <= 0.0
                free_c = c
                break
            end
        end
        # If full, merge the two interior cohorts with closest size
        if free_c == 0
            best_a = 2
            best_b = 3
            best_dx = Inf
            for a in 2:(max_c - 1)
                xa = u[offset + 2 * (a - 1) + 1]
                for b in (a + 1):max_c
                    d = abs(xa - u[offset + 2 * (b - 1) + 1])
                    if d < best_dx
                        best_dx = d
                        best_a = a
                        best_b = b
                    end
                end
            end
            xa_i = offset + 2 * (best_a - 1) + 1
            na_i = offset + 2 * (best_a - 1) + 2
            xb_i = offset + 2 * (best_b - 1) + 1
            nb_i = offset + 2 * (best_b - 1) + 2
            n_tot = u[na_i] + u[nb_i]
            if n_tot > 0.0
                u[xa_i] = (u[na_i] * u[xa_i] + u[nb_i] * u[xb_i]) / n_tot
                u[na_i] = n_tot
            end
            free_c = best_b
        end
        x_new = min(x_max, x_birth + 0.5 * max(g_birth, 0.0) * dt_cb)
        u[offset + 2 * (free_c - 1) + 1] = x_new
        u[offset + 2 * (free_c - 1) + 2] = n_new
        u[x1] = x_birth
        u[n1] = 0.0
    end
    return nothing
end

function _cm_internalize_species!(u, offset::Int, max_c::Int, x_birth::Float64, x_max::Float64; next_n1_idx::Int = 0)
    # 1. Remove cohorts whose midpoint has reached x_max (transferring to next stage if staged)
    for c in 2:max_c
        lo_i = offset + 3 * (c - 1) + 1
        hi_i = offset + 3 * (c - 1) + 2
        n_i = offset + 3 * (c - 1) + 3
        x_mid = 0.5 * (u[lo_i] + u[hi_i])
        if x_mid >= x_max || u[n_i] <= 0.0
            if next_n1_idx > 0 && x_mid >= x_max && u[n_i] > 0.0
                u[next_n1_idx] += u[n_i]
            end
            u[lo_i] = x_birth
            u[hi_i] = x_birth
            u[n_i] = 0.0
        end
    end

    # 2. Internalize boundary cohort (slot 1) if it has positive mass
    lo1 = offset + 1
    hi1 = offset + 2
    n1 = offset + 3
    n_new = u[n1]
    if n_new > 0.0 && max_c >= 2
        free_c = 0
        for c in 2:max_c
            if u[offset + 3 * (c - 1) + 3] <= 0.0
                free_c = c
                break
            end
        end
        if free_c == 0
            best_a = 2
            best_b = 3
            best_dx = Inf
            for a in 2:(max_c - 1)
                ma = 0.5 * (u[offset + 3 * (a - 1) + 1] + u[offset + 3 * (a - 1) + 2])
                for b in (a + 1):max_c
                    mb = 0.5 * (u[offset + 3 * (b - 1) + 1] + u[offset + 3 * (b - 1) + 2])
                    d = abs(ma - mb)
                    if d < best_dx
                        best_dx = d
                        best_a = a
                        best_b = b
                    end
                end
            end
            loa = offset + 3 * (best_a - 1) + 1
            hia = offset + 3 * (best_a - 1) + 2
            na = offset + 3 * (best_a - 1) + 3
            lob = offset + 3 * (best_b - 1) + 1
            hib = offset + 3 * (best_b - 1) + 2
            nb = offset + 3 * (best_b - 1) + 3
            u[loa] = min(u[loa], u[lob])
            u[hia] = max(u[hia], u[hib])
            u[na] = u[na] + u[nb]
            free_c = best_b
        end
        u[offset + 3 * (free_c - 1) + 1] = u[lo1]
        u[offset + 3 * (free_c - 1) + 2] = min(x_max, max(u[hi1], u[lo1]))
        u[offset + 3 * (free_c - 1) + 3] = n_new
        u[lo1] = x_birth
        u[hi1] = x_birth
        u[n1] = 0.0
    end
    return nothing
end

function _build_ebt_internalizer(prob, max_c::Int, dt_cb::Float64)
    return function (u, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        offset = 0
        for sp in prob.species
            if sp isa StagedPSPMSpecies
                n_stages = length(sp.stages)
                vps = 2 * max_c
                # Reverse stage order so exits from stage s enter stage s+1 cleanly
                for s in n_stages:-1:1
                    stage = sp.stages[s]
                    s_off = offset + (s - 1) * vps
                    next_n1 = s < n_stages ? (offset + s * vps + 2) : 0
                    g_b = Float64(stage.growth_rate(stage.x_birth, E, t))
                    _ebt_internalize_species!(
                        u, s_off, max_c, stage.x_birth, stage.x_max, g_b, dt_cb;
                        next_n1_idx = next_n1
                    )
                end
                offset += n_stages * vps
            else
                g_b = Float64(sp.growth_rate(sp.x_birth, E, t))
                _ebt_internalize_species!(u, offset, max_c, sp.x_birth, sp.x_max, g_b, dt_cb)
                offset += 2 * max_c
            end
        end
        return nothing
    end
end

function _build_cm_internalizer(prob, max_c::Int)
    return function (u, t)
        offset = 0
        for sp in prob.species
            if sp isa StagedPSPMSpecies
                n_stages = length(sp.stages)
                vps = 3 * max_c
                for s in n_stages:-1:1
                    stage = sp.stages[s]
                    s_off = offset + (s - 1) * vps
                    next_n1 = s < n_stages ? (offset + s * vps + 3) : 0
                    _cm_internalize_species!(
                        u, s_off, max_c, stage.x_birth, stage.x_max;
                        next_n1_idx = next_n1
                    )
                end
                offset += n_stages * vps
            else
                _cm_internalize_species!(u, offset, max_c, sp.x_birth, sp.x_max)
                offset += 3 * max_c
            end
        end
        return nothing
    end
end

# ============================================================================
# 2e. Escalator Boxcar Train (EBT) — explicit
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::EscalatorBoxcarTrain;
        alg = nothing, kwargs...
    )
    max_c = method.max_cohorts
    dt_cb = _has_staged(prob) ? min(method.cohort_interval, 0.25) : method.cohort_interval
    if _has_staged(prob)
        u0, sp_ranges = _init_staged_ebt_state(prob, max_c)
        rhs! = _build_staged_ebt_rhs(prob, max_c)
    else
        u0, sp_ranges = _init_ebt_state(prob, max_c)
        rhs! = _build_ebt_rhs(prob, max_c)
    end
    tstops = _cohort_tstops(prob.tspan, dt_cb)
    internalize! = _build_ebt_internalizer(prob, max_c, dt_cb)
    return _solve_cohort_pspm(rhs!, u0, prob, sp_ranges, alg, false, tstops, internalize!; kwargs...)
end

# ============================================================================
# 2f. Implicit EBT (IEBT) — semi-implicit / stiff
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::ImplicitEscalatorBoxcarTrain;
        alg = nothing, kwargs...
    )
    max_c = method.max_cohorts
    dt_cb = _has_staged(prob) ? min(method.cohort_interval, 0.25) : method.cohort_interval
    if _has_staged(prob)
        u0, sp_ranges = _init_staged_ebt_state(prob, max_c)
        rhs! = _build_staged_ebt_rhs(prob, max_c)
    else
        u0, sp_ranges = _init_ebt_state(prob, max_c)
        rhs! = _build_ebt_rhs(prob, max_c)
    end
    tstops = _cohort_tstops(prob.tspan, dt_cb)
    internalize! = _build_ebt_internalizer(prob, max_c, dt_cb)
    return _solve_cohort_pspm(rhs!, u0, prob, sp_ranges, alg, true, tstops, internalize!; kwargs...)
end

# ============================================================================
# 2g. Characteristic Method (CM) — explicit, boundary-tracking
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::CharacteristicMethod;
        alg = nothing, kwargs...
    )
    max_c = method.max_cohorts
    dt_cb = _has_staged(prob) ? 0.25 : min(1.0, (prob.tspan[2] - prob.tspan[1]) / max(max_c, 20))
    if _has_staged(prob)
        u0, sp_ranges = _init_staged_cm_state(prob, max_c)
        rhs! = _build_staged_cm_rhs(prob, max_c)
    else
        u0, sp_ranges = _init_cm_state(prob, max_c)
        rhs! = _build_cm_rhs(prob, max_c)
    end
    tstops = _cohort_tstops(prob.tspan, dt_cb)
    internalize! = _build_cm_internalizer(prob, max_c)
    return _solve_cohort_pspm(rhs!, u0, prob, sp_ranges, alg, false, tstops, internalize!; kwargs...)
end

# ============================================================================
# 2h. Implicit Characteristic Method (ICM) — semi-implicit
# ============================================================================

function _solve_pspm(
        prob::PSPMProblem, method::ImplicitCharacteristicMethod;
        alg = nothing, kwargs...
    )
    max_c = method.max_cohorts
    dt_cb = _has_staged(prob) ? 0.25 : min(1.0, (prob.tspan[2] - prob.tspan[1]) / max(max_c, 20))
    if _has_staged(prob)
        u0, sp_ranges = _init_staged_cm_state(prob, max_c)
        rhs! = _build_staged_cm_rhs(prob, max_c)
    else
        u0, sp_ranges = _init_cm_state(prob, max_c)
        rhs! = _build_cm_rhs(prob, max_c)
    end
    tstops = _cohort_tstops(prob.tspan, dt_cb)
    internalize! = _build_cm_internalizer(prob, max_c)
    return _solve_cohort_pspm(rhs!, u0, prob, sp_ranges, alg, true, tstops, internalize!; kwargs...)
end

# ============================================================================
# Shared initialisation: FMU-family (FMU, IFMU, FMU-LF, IFMU-LF)
# ============================================================================

function _init_fmu_state(prob, n_mesh)
    meshes = []
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1
    for sp in prob.species
        dx = (sp.x_max - sp.x_birth) / n_mesh
        x_centers = [sp.x_birth + (i - 0.5) * dx for i in 1:n_mesh]
        push!(meshes, (x_centers = x_centers, dx = dx, x_b = sp.x_birth, x_m = sp.x_max))
        n0 = [sp.init_density(x) for x in x_centers]
        append!(u0, n0)
        sp_ranges[sp.name] = idx:(idx + n_mesh - 1)
        idx += n_mesh
    end
    return meshes, u0, sp_ranges
end

"""
    _build_fmu_rhs(prob, meshes, n_mesh, flux_type)

Build the RHS for fixed-mesh methods.

`flux_type` is `:upwind` (pure first-order upwind) or `:lax_friedrichs`
(Lax-Friedrichs flux with numerical diffusion α = max|g|).
"""
function _build_fmu_rhs(prob, meshes, n_mesh, flux_type::Symbol)
    function fmu_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0
        for (si, sp) in enumerate(prob.species)
            mesh = meshes[si]
            dx = mesh.dx
            n_m = n_mesh

            # Compute birth flux (boundary condition at x = x_birth)
            birth_flux = zero(T)
            for i in 1:n_m
                x = mesh.x_centers[i]
                birth_flux += sp.fecundity_rate(x, E, t) * u[offset + i] * dx
            end

            if flux_type == :lax_friedrichs
                # Compute max wave speed α = max|g(x)| across the mesh
                α = zero(T)
                for i in 1:n_m
                    α = max(α, abs(sp.growth_rate(mesh.x_centers[i], E, t)))
                end

                for i in 1:n_m
                    x = mesh.x_centers[i]
                    g_i = sp.growth_rate(x, E, t)
                    μ_i = sp.mortality_rate(x, E, t)
                    n_i = u[offset + i]

                    # Left interface: exact boundary inflow B at x_birth,
                    # conservative Lax-Friedrichs at internal interfaces
                    if i == 1
                        f_left = birth_flux
                    else
                        x_l = mesh.x_centers[i - 1]
                        g_l = sp.growth_rate(x_l, E, t)
                        n_l = u[offset + i - 1]
                        f_left = 0.5 * (g_l * n_l + g_i * n_i) - 0.5 * α * (n_i - n_l)
                    end

                    # Right interface: boundary outflow at x_max or shared LF flux
                    if i == n_m
                        g_max = sp.growth_rate(mesh.x_m, E, t)
                        f_right = g_max > zero(g_max) ? g_max * n_i : zero(T)
                    else
                        x_r = mesh.x_centers[i + 1]
                        g_r = sp.growth_rate(x_r, E, t)
                        n_r = u[offset + i + 1]
                        f_right = 0.5 * (g_i * n_i + g_r * n_r) - 0.5 * α * (n_r - n_i)
                    end

                    du[offset + i] = -(f_right - f_left) / dx - μ_i * n_i
                end
            else  # :upwind (conservative finite-volume interface fluxes)
                flux_left = birth_flux
                for i in 1:n_m
                    x = mesh.x_centers[i]
                    μ_i = sp.mortality_rate(x, E, t)
                    n_i = u[offset + i]
                    if i < n_m
                        x_face = mesh.x_b + i * dx
                        g_face = sp.growth_rate(x_face, E, t)
                        flux_right = g_face >= zero(g_face) ? g_face * n_i :
                            g_face * u[offset + i + 1]
                    else
                        g_max = sp.growth_rate(mesh.x_m, E, t)
                        flux_right = g_max > zero(g_max) ? g_max * n_i : zero(T)
                    end

                    du[offset + i] = -(flux_right - flux_left) / dx - μ_i * n_i
                    flux_left = flux_right
                end
            end
            offset += n_m
        end
        return
    end
    return fmu_rhs!
end

# ============================================================================
# Shared initialisation: EBT-family (EBT, IEBT)
# ============================================================================

function _init_ebt_state(prob, max_c)
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1
    for sp in prob.species
        # Slot 1 is the boundary cohort (accumulates newborns at x_birth);
        # slots 2:max_c partition [x_birth, x_max] into initial interior cohorts.
        push!(u0, sp.x_birth)
        push!(u0, 0.0)
        n_init = max_c - 1
        if n_init > 0
            dx = (sp.x_max - sp.x_birth) / n_init
            for c in 1:n_init
                x_c = sp.x_birth + (c - 0.5) * dx
                n_c = sp.init_density(x_c) * dx
                push!(u0, x_c)   # position (mean size)
                push!(u0, n_c)   # number
            end
        end
        sp_ranges[sp.name] = idx:(idx + 2 * max_c - 1)
        idx += 2 * max_c
    end
    return u0, sp_ranges
end

function _build_ebt_rhs(prob, max_c)
    function ebt_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0
        for sp in prob.species
            # Total birth flux from all active cohorts
            birth_flux = zero(T)
            for c in 1:max_c
                xi = offset + 2 * (c - 1) + 1
                ni = offset + 2 * (c - 1) + 2
                n = u[ni]
                if n > zero(T)
                    x = min(u[xi], T(sp.x_max))
                    birth_flux += sp.fecundity_rate(x, E, t) * n
                end
            end

            # Slot 1: boundary cohort accumulates newborns at x_birth
            x1 = offset + 1
            n1 = offset + 2
            du[x1] = zero(T)
            du[n1] = birth_flux - sp.mortality_rate(sp.x_birth, E, t) * u[n1]

            # Slots 2:max_c: interior cohorts grow and experience mortality smoothly between internalizations
            for c in 2:max_c
                xi = offset + 2 * (c - 1) + 1
                ni = offset + 2 * (c - 1) + 2
                n = u[ni]
                if n > zero(T)
                    x = min(u[xi], T(sp.x_max))
                    g = sp.growth_rate(x, E, t)
                    μ = sp.mortality_rate(x, E, t)
                    du[xi] = g
                    du[ni] = -μ * n
                else
                    du[xi] = zero(T)
                    du[ni] = zero(T)
                end
            end
            offset += 2 * max_c
        end
        return
    end
    return ebt_rhs!
end

# ============================================================================
# Characteristic Method (CM) — boundary-tracking
#
# State per cohort: (x_lower, x_upper, N_count) — 3 variables.
# Slot 1 is the boundary cohort (x_lower anchored at x_birth, x_upper growing
# at g(x_upper), accumulating births); slots 2:max_c are interior cohorts.
# ============================================================================

function _init_cm_state(prob, max_c)
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1
    for sp in prob.species
        push!(u0, sp.x_birth)
        push!(u0, sp.x_birth)
        push!(u0, 0.0)
        n_init = max_c - 1
        if n_init > 0
            dx = (sp.x_max - sp.x_birth) / n_init
            for c in 1:n_init
                x_lo = sp.x_birth + (c - 1) * dx
                x_hi = sp.x_birth + c * dx
                x_mid = 0.5 * (x_lo + x_hi)
                n_c = sp.init_density(x_mid) * dx
                push!(u0, x_lo)  # lower boundary
                push!(u0, x_hi)  # upper boundary
                push!(u0, n_c)   # number in cohort
            end
        end
        sp_ranges[sp.name] = idx:(idx + 3 * max_c - 1)
        idx += 3 * max_c
    end
    return u0, sp_ranges
end

function _build_cm_rhs(prob, max_c)
    function cm_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0
        for sp in prob.species
            birth_flux = zero(T)
            for c in 1:max_c
                lo_i = offset + 3 * (c - 1) + 1
                hi_i = offset + 3 * (c - 1) + 2
                n_i = offset + 3 * (c - 1) + 3
                N = u[n_i]
                if N > zero(T)
                    x_mid = min(0.5 * (u[lo_i] + u[hi_i]), T(sp.x_max))
                    birth_flux += sp.fecundity_rate(x_mid, E, t) * N
                end
            end

            # Slot 1: boundary cohort anchored at x_birth on lower edge
            lo1 = offset + 1
            hi1 = offset + 2
            n1 = offset + 3
            x_hi1 = min(u[hi1], T(sp.x_max))
            g_hi1 = sp.growth_rate(x_hi1, E, t)
            μ_b = sp.mortality_rate(0.5 * (u[lo1] + x_hi1), E, t)
            du[lo1] = zero(T)
            du[hi1] = max(g_hi1, zero(g_hi1))
            du[n1] = birth_flux - μ_b * u[n1]

            # Slots 2:max_c: interior characteristic cohorts
            for c in 2:max_c
                lo_i = offset + 3 * (c - 1) + 1
                hi_i = offset + 3 * (c - 1) + 2
                n_i = offset + 3 * (c - 1) + 3
                N = u[n_i]
                if N > zero(T)
                    x_lo = min(u[lo_i], T(sp.x_max))
                    x_hi = min(u[hi_i], T(sp.x_max))
                    x_mid = 0.5 * (x_lo + x_hi)
                    du[lo_i] = sp.growth_rate(x_lo, E, t)
                    du[hi_i] = sp.growth_rate(x_hi, E, t)
                    du[n_i] = -sp.mortality_rate(x_mid, E, t) * N
                else
                    du[lo_i] = zero(T)
                    du[hi_i] = zero(T)
                    du[n_i] = zero(T)
                end
            end
            offset += 3 * max_c
        end
        return
    end
    return cm_rhs!
end

# ============================================================================
# 3. Staged PSPM species support
# ============================================================================

"""Check whether any species in the problem is a StagedPSPMSpecies."""
_has_staged(prob::PSPMProblem) = any(sp -> sp isa StagedPSPMSpecies, prob.species)

# ============================================================================
# 3a. Staged FMU initialisation
# ============================================================================

"""
    _init_staged_fmu_state(prob, n_mesh)

Initialise the FMU state vector for problems with `StagedPSPMSpecies`.

For a staged species with `ns` stages, each stage gets `n_mesh` cells,
giving `ns × n_mesh` state variables per species.  The species range
covers all stages.
"""
function _init_staged_fmu_state(prob, n_mesh)
    meshes = []      # list of (per-species) lists of per-stage mesh info
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1

    for sp in prob.species
        if sp isa StagedPSPMSpecies
            stage_meshes = []
            n_stages = length(sp.stages)
            sp_start = idx
            for (si, stage) in enumerate(sp.stages)
                dx = (stage.x_max - stage.x_birth) / n_mesh
                x_centers = [stage.x_birth + (i - 0.5) * dx for i in 1:n_mesh]
                push!(
                    stage_meshes, (
                        x_centers = x_centers, dx = dx,
                        x_b = stage.x_birth, x_m = stage.x_max,
                    )
                )
                n0 = [sp.init_density(si, x) for x in x_centers]
                append!(u0, n0)
                idx += n_mesh
            end
            push!(meshes, stage_meshes)
            sp_ranges[sp.name] = sp_start:(idx - 1)
        else
            # Regular PSPMSpecies — single PDE
            dx = (sp.x_max - sp.x_birth) / n_mesh
            x_centers = [sp.x_birth + (i - 0.5) * dx for i in 1:n_mesh]
            push!(
                meshes, [
                    (
                        x_centers = x_centers, dx = dx,
                        x_b = sp.x_birth, x_m = sp.x_max,
                    ),
                ]
            )
            n0 = [sp.init_density(x) for x in x_centers]
            append!(u0, n0)
            sp_ranges[sp.name] = idx:(idx + n_mesh - 1)
            idx += n_mesh
        end
    end
    return meshes, u0, sp_ranges
end

# ============================================================================
# 3b. Staged FMU RHS builder
# ============================================================================

"""
    _build_staged_fmu_rhs(prob, meshes, n_mesh, flux_type)

Build the RHS for FMU methods with `StagedPSPMSpecies`.

For each staged species, the inter-stage boundary conditions are:
- Stage 1: influx = `sp.reproduction_flux(E, t, stage_totals)`
- Stage i>1: influx = outflow from stage i-1 at x = x_max

`flux_type` is `:upwind` or `:lax_friedrichs`.
"""
function _build_staged_fmu_rhs(prob, meshes, n_mesh, flux_type::Symbol)
    function staged_fmu_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0

        for (si, sp) in enumerate(prob.species)
            sp_meshes = meshes[si]

            if sp isa StagedPSPMSpecies
                n_stages = length(sp.stages)
                n_m = n_mesh

                # Compute stage totals for reproduction_flux and
                # density-dependent mortality (AD-safe: use eltype(u))
                stage_totals = zeros(T, n_stages)
                for s in 1:n_stages
                    s_off = offset + (s - 1) * n_m
                    dx_s = sp_meshes[s].dx
                    for j in 1:n_m
                        stage_totals[s] += u[s_off + j] * dx_s
                    end
                end

                for s in 1:n_stages
                    stage = sp.stages[s]
                    mesh = sp_meshes[s]
                    dx = mesh.dx
                    s_off = offset + (s - 1) * n_m

                    # Compute boundary influx
                    if s == 1
                        influx = sp.reproduction_flux(E, t, stage_totals)
                    else
                        # Exact outflow from previous stage at x_max: max(g_{s-1}(x_max), 0) * n_{s-1, n_m}
                        prev_stage = sp.stages[s - 1]
                        prev_mesh = sp_meshes[s - 1]
                        prev_off = offset + (s - 2) * n_m
                        g_prev_max = prev_stage.growth_rate(prev_mesh.x_m, E, t)
                        n_prev_max = u[prev_off + n_m]
                        influx = g_prev_max > zero(g_prev_max) ? g_prev_max * n_prev_max : zero(T)
                    end

                    if flux_type == :lax_friedrichs
                        α = zero(T)
                        for j in 1:n_m
                            x = mesh.x_centers[j]
                            α = max(α, abs(stage.growth_rate(x, E, t)))
                        end

                        for j in 1:n_m
                            x = mesh.x_centers[j]
                            g_j = stage.growth_rate(x, E, t)
                            μ_j = stage.mortality_rate(x, E, t)
                            n_j = u[s_off + j]

                            if j == 1
                                f_left = influx
                            else
                                x_l = mesh.x_centers[j - 1]
                                g_l = stage.growth_rate(x_l, E, t)
                                n_l = u[s_off + j - 1]
                                f_left = 0.5 * (g_l * n_l + g_j * n_j) -
                                    0.5 * α * (n_j - n_l)
                            end

                            if j == n_m
                                g_max = stage.growth_rate(mesh.x_m, E, t)
                                f_right = g_max > zero(g_max) ? g_max * n_j : zero(T)
                            else
                                x_r = mesh.x_centers[j + 1]
                                g_r = stage.growth_rate(x_r, E, t)
                                n_r = u[s_off + j + 1]
                                f_right = 0.5 * (g_j * n_j + g_r * n_r) -
                                    0.5 * α * (n_r - n_j)
                            end

                            du[s_off + j] = -(f_right - f_left) / dx - μ_j * n_j
                        end
                    else  # :upwind (conservative finite-volume interface fluxes)
                        flux_left = influx
                        for j in 1:n_m
                            x = mesh.x_centers[j]
                            μ_j = stage.mortality_rate(x, E, t)
                            n_j = u[s_off + j]
                            if j < n_m
                                x_face = mesh.x_b + j * dx
                                g_face = stage.growth_rate(x_face, E, t)
                                flux_right = g_face >= zero(g_face) ? g_face * n_j :
                                    g_face * u[s_off + j + 1]
                            else
                                g_max = stage.growth_rate(mesh.x_m, E, t)
                                flux_right = g_max > zero(g_max) ? g_max * n_j : zero(T)
                            end

                            du[s_off + j] = -(flux_right - flux_left) / dx - μ_j * n_j
                            flux_left = flux_right
                        end
                    end
                end
                offset += n_stages * n_m

            else
                # Regular PSPMSpecies — conservative finite-volume fluxes
                mesh = sp_meshes[1]
                dx = mesh.dx
                n_m = n_mesh

                birth_flux = zero(T)
                for j in 1:n_m
                    x = mesh.x_centers[j]
                    birth_flux += sp.fecundity_rate(x, E, t) * u[offset + j] * dx
                end

                if flux_type == :lax_friedrichs
                    α = zero(T)
                    for j in 1:n_m
                        α = max(α, abs(sp.growth_rate(mesh.x_centers[j], E, t)))
                    end
                    for j in 1:n_m
                        x = mesh.x_centers[j]
                        g_j = sp.growth_rate(x, E, t)
                        μ_j = sp.mortality_rate(x, E, t)
                        n_j = u[offset + j]
                        if j == 1
                            f_left = birth_flux
                        else
                            x_l = mesh.x_centers[j - 1]
                            g_l = sp.growth_rate(x_l, E, t)
                            n_l = u[offset + j - 1]
                            f_left = 0.5 * (g_l * n_l + g_j * n_j) -
                                0.5 * α * (n_j - n_l)
                        end
                        if j == n_m
                            g_max = sp.growth_rate(mesh.x_m, E, t)
                            f_right = g_max > zero(g_max) ? g_max * n_j : zero(T)
                        else
                            x_r = mesh.x_centers[j + 1]
                            g_r = sp.growth_rate(x_r, E, t)
                            n_r = u[offset + j + 1]
                            f_right = 0.5 * (g_j * n_j + g_r * n_r) -
                                0.5 * α * (n_r - n_j)
                        end
                        du[offset + j] = -(f_right - f_left) / dx - μ_j * n_j
                    end
                else
                    flux_left = birth_flux
                    for j in 1:n_m
                        x = mesh.x_centers[j]
                        μ_j = sp.mortality_rate(x, E, t)
                        n_j = u[offset + j]
                        if j < n_m
                            x_face = mesh.x_b + j * dx
                            g_face = sp.growth_rate(x_face, E, t)
                            flux_right = g_face >= zero(g_face) ? g_face * n_j :
                                g_face * u[offset + j + 1]
                        else
                            g_max = sp.growth_rate(mesh.x_m, E, t)
                            flux_right = g_max > zero(g_max) ? g_max * n_j : zero(T)
                        end
                        du[offset + j] = -(flux_right - flux_left) / dx - μ_j * n_j
                        flux_left = flux_right
                    end
                end
                offset += n_m
            end
        end
        return
    end
    return staged_fmu_rhs!
end

# ============================================================================
# 3c. Staged EBT initialisation and RHS
# ============================================================================

function _init_staged_ebt_state(prob, max_c)
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1

    for sp in prob.species
        if sp isa StagedPSPMSpecies
            sp_start = idx
            n_init = max_c - 1
            for (si, stage) in enumerate(sp.stages)
                push!(u0, stage.x_birth)
                push!(u0, 0.0)
                if n_init > 0
                    dx = (stage.x_max - stage.x_birth) / n_init
                    for c in 1:n_init
                        x_c = stage.x_birth + (c - 0.5) * dx
                        n_c = sp.init_density(si, x_c) * dx
                        push!(u0, x_c)
                        push!(u0, n_c)
                    end
                end
            end
            n_total = length(sp.stages) * 2 * max_c
            sp_ranges[sp.name] = sp_start:(sp_start + n_total - 1)
            idx = sp_start + n_total
        else
            push!(u0, sp.x_birth)
            push!(u0, 0.0)
            n_init = max_c - 1
            if n_init > 0
                dx = (sp.x_max - sp.x_birth) / n_init
                for c in 1:n_init
                    x_c = sp.x_birth + (c - 0.5) * dx
                    n_c = sp.init_density(x_c) * dx
                    push!(u0, x_c)
                    push!(u0, n_c)
                end
            end
            sp_ranges[sp.name] = idx:(idx + 2 * max_c - 1)
            idx += 2 * max_c
        end
    end
    return u0, sp_ranges
end

function _build_staged_ebt_rhs(prob, max_c)
    function staged_ebt_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0

        for sp in prob.species
            if sp isa StagedPSPMSpecies
                n_stages = length(sp.stages)
                vars_per_stage = 2 * max_c

                stage_totals = zeros(T, n_stages)
                for s in 1:n_stages
                    s_off = offset + (s - 1) * vars_per_stage
                    for c in 1:max_c
                        ni = s_off + 2 * (c - 1) + 2
                        if u[ni] > zero(T)
                            stage_totals[s] += u[ni]
                        end
                    end
                end

                repro_flux = sp.reproduction_flux(E, t, stage_totals)
                for s in 1:n_stages
                    stage = sp.stages[s]
                    s_off = offset + (s - 1) * vars_per_stage
                    # Slot 1: boundary cohort (stage 1 gets reproduction; s > 1 gets stage transfers at tstops)
                    du[s_off + 1] = zero(T)
                    influx = s == 1 ? repro_flux : zero(T)
                    du[s_off + 2] = influx - stage.mortality_rate(stage.x_birth, E, t) * u[s_off + 2]
                    for c in 2:max_c
                        xi = s_off + 2 * (c - 1) + 1
                        ni = s_off + 2 * (c - 1) + 2
                        n = u[ni]
                        if n > zero(T)
                            x = min(u[xi], T(stage.x_max))
                            du[xi] = stage.growth_rate(x, E, t)
                            du[ni] = -stage.mortality_rate(x, E, t) * n
                        else
                            du[xi] = zero(T)
                            du[ni] = zero(T)
                        end
                    end
                end
                offset += n_stages * vars_per_stage
            else
                birth_flux = zero(T)
                for c in 1:max_c
                    xi = offset + 2 * (c - 1) + 1
                    ni = offset + 2 * (c - 1) + 2
                    if u[ni] > zero(T)
                        birth_flux += sp.fecundity_rate(min(u[xi], T(sp.x_max)), E, t) * u[ni]
                    end
                end
                du[offset + 1] = zero(T)
                du[offset + 2] = birth_flux - sp.mortality_rate(sp.x_birth, E, t) * u[offset + 2]
                for c in 2:max_c
                    xi = offset + 2 * (c - 1) + 1
                    ni = offset + 2 * (c - 1) + 2
                    n = u[ni]
                    if n > zero(T)
                        x = min(u[xi], T(sp.x_max))
                        du[xi] = sp.growth_rate(x, E, t)
                        du[ni] = -sp.mortality_rate(x, E, t) * n
                    else
                        du[xi] = zero(T)
                        du[ni] = zero(T)
                    end
                end
                offset += 2 * max_c
            end
        end
        return
    end
    return staged_ebt_rhs!
end

# ============================================================================
# 3d. Staged CM initialisation and RHS
# ============================================================================

function _init_staged_cm_state(prob, max_c)
    u0 = Float64[]
    sp_ranges = Dict{Symbol, UnitRange{Int}}()
    idx = 1

    for sp in prob.species
        if sp isa StagedPSPMSpecies
            sp_start = idx
            n_init = max_c - 1
            for (si, stage) in enumerate(sp.stages)
                push!(u0, stage.x_birth)
                push!(u0, stage.x_birth)
                push!(u0, 0.0)
                if n_init > 0
                    dx = (stage.x_max - stage.x_birth) / n_init
                    for c in 1:n_init
                        x_lo = stage.x_birth + (c - 1) * dx
                        x_hi = stage.x_birth + c * dx
                        x_mid = 0.5 * (x_lo + x_hi)
                        n_c = sp.init_density(si, x_mid) * dx
                        push!(u0, x_lo)
                        push!(u0, x_hi)
                        push!(u0, n_c)
                    end
                end
            end
            n_total = length(sp.stages) * 3 * max_c
            sp_ranges[sp.name] = sp_start:(sp_start + n_total - 1)
            idx = sp_start + n_total
        else
            push!(u0, sp.x_birth)
            push!(u0, sp.x_birth)
            push!(u0, 0.0)
            n_init = max_c - 1
            if n_init > 0
                dx = (sp.x_max - sp.x_birth) / n_init
                for c in 1:n_init
                    x_lo = sp.x_birth + (c - 1) * dx
                    x_hi = sp.x_birth + c * dx
                    x_mid = 0.5 * (x_lo + x_hi)
                    n_c = sp.init_density(x_mid) * dx
                    push!(u0, x_lo)
                    push!(u0, x_hi)
                    push!(u0, n_c)
                end
            end
            sp_ranges[sp.name] = idx:(idx + 3 * max_c - 1)
            idx += 3 * max_c
        end
    end
    return u0, sp_ranges
end

function _build_staged_cm_rhs(prob, max_c)
    function staged_cm_rhs!(du, u, p, t)
        E = prob.environment !== nothing ? prob.environment(u, t) : nothing
        T = eltype(u)
        offset = 0

        for sp in prob.species
            if sp isa StagedPSPMSpecies
                n_stages = length(sp.stages)
                vars_per_stage = 3 * max_c

                stage_totals = zeros(T, n_stages)
                for s in 1:n_stages
                    s_off = offset + (s - 1) * vars_per_stage
                    for c in 1:max_c
                        n_i = s_off + 3 * (c - 1) + 3
                        if u[n_i] > zero(T)
                            stage_totals[s] += u[n_i]
                        end
                    end
                end

                repro_flux = sp.reproduction_flux(E, t, stage_totals)
                for s in 1:n_stages
                    stage = sp.stages[s]
                    s_off = offset + (s - 1) * vars_per_stage
                    lo1 = s_off + 1
                    hi1 = s_off + 2
                    n1 = s_off + 3
                    x_hi1 = min(u[hi1], T(stage.x_max))
                    g_hi1 = stage.growth_rate(x_hi1, E, t)
                    μ_b = stage.mortality_rate(0.5 * (u[lo1] + x_hi1), E, t)
                    du[lo1] = zero(T)
                    du[hi1] = max(g_hi1, zero(g_hi1))
                    influx = s == 1 ? repro_flux : zero(T)
                    du[n1] = influx - μ_b * u[n1]

                    for c in 2:max_c
                        lo_i = s_off + 3 * (c - 1) + 1
                        hi_i = s_off + 3 * (c - 1) + 2
                        n_i = s_off + 3 * (c - 1) + 3
                        N = u[n_i]
                        if N > zero(T)
                            x_lo = min(u[lo_i], T(stage.x_max))
                            x_hi = min(u[hi_i], T(stage.x_max))
                            x_mid = 0.5 * (x_lo + x_hi)
                            du[lo_i] = stage.growth_rate(x_lo, E, t)
                            du[hi_i] = stage.growth_rate(x_hi, E, t)
                            du[n_i] = -stage.mortality_rate(x_mid, E, t) * N
                        else
                            du[lo_i] = zero(T)
                            du[hi_i] = zero(T)
                            du[n_i] = zero(T)
                        end
                    end
                end
                offset += n_stages * vars_per_stage
            else
                birth_flux = zero(T)
                for c in 1:max_c
                    lo_i = offset + 3 * (c - 1) + 1
                    hi_i = offset + 3 * (c - 1) + 2
                    n_i = offset + 3 * (c - 1) + 3
                    if u[n_i] > zero(T)
                        x_mid = min(0.5 * (u[lo_i] + u[hi_i]), T(sp.x_max))
                        birth_flux += sp.fecundity_rate(x_mid, E, t) * u[n_i]
                    end
                end
                lo1 = offset + 1
                hi1 = offset + 2
                n1 = offset + 3
                x_hi1 = min(u[hi1], T(sp.x_max))
                g_hi1 = sp.growth_rate(x_hi1, E, t)
                μ_b = sp.mortality_rate(0.5 * (u[lo1] + x_hi1), E, t)
                du[lo1] = zero(T)
                du[hi1] = max(g_hi1, zero(g_hi1))
                du[n1] = birth_flux - μ_b * u[n1]

                for c in 2:max_c
                    lo_i = offset + 3 * (c - 1) + 1
                    hi_i = offset + 3 * (c - 1) + 2
                    n_i = offset + 3 * (c - 1) + 3
                    N = u[n_i]
                    if N > zero(T)
                        x_lo = min(u[lo_i], T(sp.x_max))
                        x_hi = min(u[hi_i], T(sp.x_max))
                        x_mid = 0.5 * (x_lo + x_hi)
                        du[lo_i] = sp.growth_rate(x_lo, E, t)
                        du[hi_i] = sp.growth_rate(x_hi, E, t)
                        du[n_i] = -sp.mortality_rate(x_mid, E, t) * N
                    else
                        du[lo_i] = zero(T)
                        du[hi_i] = zero(T)
                        du[n_i] = zero(T)
                    end
                end
                offset += 3 * max_c
            end
        end
        return
    end
    return staged_cm_rhs!
end

# ============================================================================
# 3e. Staged PSPM solution accessors
# ============================================================================

"""
    staged_species_stage_totals(sol::ContinuousPBDMSolution,
                                 sp::StagedPSPMSpecies, n_mesh::Int)

Extract per-stage total abundance trajectories from a staged PSPM solution.

Returns a matrix `(n_timepoints × n_stages)` where each column is the total
abundance in that life stage over time.
"""
function PhysiologicallyBasedDemographicModels.staged_species_stage_totals(
        sol::ContinuousPBDMSolution,
        sp::StagedPSPMSpecies, n_mesh::Int
    )
    r = sol.species_ranges[sp.name]
    n_stages = length(sp.stages)
    n_t = length(sol.t)
    totals = zeros(n_t, n_stages)
    for s in 1:n_stages
        stage = sp.stages[s]
        dx = (stage.x_max - stage.x_birth) / n_mesh
        s_start = r.start + (s - 1) * n_mesh
        for k in 1:n_t
            for j in 1:n_mesh
                totals[k, s] += sol.u[s_start + j - 1, k] * dx
            end
        end
    end
    return totals
end

end # module OrdinaryDiffEqExt
