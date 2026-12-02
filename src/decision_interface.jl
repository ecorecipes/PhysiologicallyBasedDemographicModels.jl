# ============================================================================
# Layer 16: EcologicalInterfaces.jl decision-analysis adapter
#
# Implements `with_parameters`, `apply_action`, `simulate`, and `outcome`
# from `EcologicalInterfaces` for core PBDM problem and solution types
# (`PBDMProblem`, `PBDMSolution`, `CoupledPBDMSolution`, `PBDMControlProblem`,
# `ManagementSolution`, `ContinuousPBDMSolution`) without mutating inputs.
# ============================================================================

# Internal record for a scheduled single-species or coupled management control
struct _ScheduledPBDMControl{A <: AbstractManagementAction}
    action::A
    days::Union{Nothing, Vector{Int}}
    rate::Float64
end

_ScheduledPBDMControl(a::AbstractManagementAction; days = nothing, rate::Real = a.max_rate) =
    _ScheduledPBDMControl(a, days === nothing ? nothing : collect(Int, days), Float64(rate))

_is_active_day(sc::_ScheduledPBDMControl, day::Int) =
    sc.days === nothing || (day in sc.days)

# ----------------------------------------------------------------------------
# Pure weather & population parameter helpers
# ----------------------------------------------------------------------------

function _shift_weather(w::DailyWeather, ΔT::Real)
    T = promote_type(typeof(w.T_mean), typeof(ΔT))
    return DailyWeather(
        T(w.T_mean + ΔT), T(w.T_min + ΔT), T(w.T_max + ΔT);
        radiation = T(w.radiation), photoperiod = T(w.photoperiod),
        rainfall = T(w.rainfall), humidity = T(w.humidity),
    )
end

function _shift_weather(w::WeatherSeries, ΔT::Real)
    shifted = [_shift_weather(d, ΔT) for d in w.days]
    return WeatherSeries(shifted; day_offset = w.day_offset)
end

function _shift_weather(w::SinusoidalWeather, ΔT::Real)
    T = promote_type(typeof(w.T_mean), typeof(ΔT))
    return SinusoidalWeather(
        T(w.T_mean + ΔT), T(w.amplitude);
        phase = T(w.phase), radiation = T(w.radiation)
    )
end

function _shift_weather(w::Function, ΔT::Real)
    return day -> _shift_weather(w(day), ΔT)
end

function _update_pop_mortality(
        pop::Population{T}; scale::Union{Nothing, Real} = nothing,
        value::Union{Nothing, Real} = nothing
    ) where {T}
    new_stages = LifeStage{T}[]
    for s in pop.stages
        new_μ = value !== nothing ? T(value) :
            scale !== nothing ? T(s.μ * scale) : s.μ
        push!(new_stages, LifeStage(s.name, deepcopy(s.delay), s.dev_rate, max(zero(T), new_μ)))
    end
    return Population(pop.name, new_stages)
end

function _update_system_mortality!(sys::PopulationSystem; scale = nothing, value = nothing)
    for name in keys(sys)
        comp = sys[name]
        if comp.population isa Population
            new_pop = _update_pop_mortality(comp.population; scale = scale, value = value)
            sys.components[name] = PopulationComponent(
                new_pop; species = comp.species, type = comp.type, patch = comp.patch
            )
        end
    end
    return sys
end

function _merge_user_params(existing, θ::NamedTuple)
    if existing === nothing
        return θ
    elseif existing isa NamedTuple
        return merge(existing, θ)
    elseif existing isa AbstractDict
        d = copy(existing)
        for (k, v) in pairs(θ)
            if haskey(d, k)
                d[k] = v
            elseif haskey(d, string(k))
                d[string(k)] = v
            else
                d[k] = v
            end
        end
        return d
    else
        return θ
    end
end

_as_namedtuple(θ::NamedTuple) = θ
_as_namedtuple(θ::AbstractDict) = NamedTuple(Symbol(k) => v for (k, v) in θ)

function _get_param(p, key::Symbol, default = nothing)
    p === nothing && return default
    if p isa NamedTuple
        return haskey(p, key) ? getproperty(p, key) : default
    elseif p isa AbstractDict
        haskey(p, key) && return p[key]
        haskey(p, string(key)) && return p[string(key)]
        return default
    end
    return default
end

function _extract_user_p(prob::PBDMProblem)
    if prob.structure isa MultiPopulationPBDM && prob.p isa NamedTuple && haskey(prob.p, :user_p)
        return prob.p.user_p
    end
    return prob.p
end

function _with_updated_user_p(
        prob::PBDMProblem, new_user_p;
        populations = deepcopy(prob.populations),
        weather = prob.weather,
        tspan = prob.tspan
    )
    if prob.structure isa MultiPopulationPBDM && prob.p isa NamedTuple && haskey(prob.p, :user_p)
        new_p = merge(prob.p, (user_p = new_user_p,))
        return remake(prob; populations = populations, weather = weather, tspan = tspan, p = new_p)
    else
        return remake(prob; populations = populations, weather = weather, tspan = tspan, p = new_user_p)
    end
end

# ----------------------------------------------------------------------------
# 1. EcologicalInterfaces verbs for PBDMProblem
# ----------------------------------------------------------------------------

function EcologicalInterfaces.with_parameters(prob::PBDMProblem, θ)
    nt = _as_namedtuple(θ)
    pops = deepcopy(prob.populations)
    weather = prob.weather
    tspan = prob.tspan

    if haskey(nt, :weather)
        weather = nt.weather
    end
    if haskey(nt, :temperature_offset)
        weather = _shift_weather(weather, nt.temperature_offset)
    end
    if haskey(nt, :tspan)
        tspan = (Int(nt.tspan[1]), Int(nt.tspan[2]))
    end
    if haskey(nt, :u0)
        pops = set_full_state!(pops, nt.u0)
    end
    if haskey(nt, :mortality_scale)
        if pops isa Population
            pops = _update_pop_mortality(pops; scale = nt.mortality_scale)
        elseif pops isa PopulationSystem
            _update_system_mortality!(pops; scale = nt.mortality_scale)
        end
    end
    if haskey(nt, :mortality) && nt.mortality isa Real
        if pops isa Population
            pops = _update_pop_mortality(pops; value = nt.mortality)
        elseif pops isa PopulationSystem
            _update_system_mortality!(pops; value = nt.mortality)
        end
    end

    new_user_p = _merge_user_params(_extract_user_p(prob), nt)
    return _with_updated_user_p(
        prob, new_user_p;
        populations = pops, weather = weather, tspan = tspan
    )
end

EcologicalInterfaces.apply_action(prob::PBDMProblem, ::EcologicalInterfaces.NoIntervention) = prob

function _attach_single_species_action(prob::PBDMProblem, item)
    user_p = _extract_user_p(prob)
    existing = _get_param(user_p, :_pbdm_actions, Any[])
    new_actions = vcat(Any[x for x in existing], Any[item])
    new_user_p = _merge_user_params(user_p, (_pbdm_actions = new_actions,))
    return _with_updated_user_p(prob, new_user_p)
end

function _target_component_symbol(sys::PopulationSystem, target::Int, fallback::Symbol)
    names = collect(keys(sys))
    1 <= target <= length(names) && return names[target]
    fallback in names && return fallback
    return first(names)
end

function _attach_coupled_control(prob::PBDMProblem, sc::_ScheduledPBDMControl)
    sys = deepcopy(prob.populations)
    act = sc.action
    target_sym = _target_component_symbol(sys, act.target, act.name)
    t0, tf = prob.tspan
    active_days = sc.days === nothing ? collect(t0:tf) : sc.days

    new_events = copy(prob.p.events)
    if act isa PesticideControl
        kill = clamp(act.efficacy * sc.rate, 0.0, 1.0)
        push!(new_events, SprayEvent([target_sym], [kill], active_days; name = act.name))
    elseif act isa HarvestControl
        frac = clamp(sc.rate, 0.0, 1.0)
        push!(new_events, SprayEvent([target_sym], [frac], active_days; name = act.name))
    elseif act isa BiologicalReleaseControl
        if sc.days === nothing
            push!(
                new_events, PulseRelease(
                    target_sym, sc.rate, 1;
                    start_day = t0, end_day = tf, name = act.name
                )
            )
        else
            for d in active_days
                push!(new_events, SingleDayRelease(target_sym, sc.rate, d; name = act.name))
            end
        end
    end

    user_p = _extract_user_p(prob)
    existing = _get_param(user_p, :_pbdm_actions, Any[])
    new_actions = vcat(Any[x for x in existing], Any[sc])
    new_user_p = _merge_user_params(user_p, (_pbdm_actions = new_actions,))
    new_p = merge(prob.p, (user_p = new_user_p, events = new_events))
    return remake(prob; populations = sys, p = new_p)
end

function EcologicalInterfaces.apply_action(prob::PBDMProblem, action)
    action === nothing && return prob
    if action isa Function
        return action(remake(prob; populations = deepcopy(prob.populations)))
    elseif action isa AbstractScheduledEvent
        if prob.structure isa MultiPopulationPBDM
            new_events = vcat(copy(prob.p.events), AbstractScheduledEvent[action])
            new_p = merge(prob.p, (events = new_events,))
            return remake(prob; populations = deepcopy(prob.populations), p = new_p)
        else
            return _attach_single_species_action(prob, action)
        end
    elseif action isa AbstractVector{<:AbstractScheduledEvent}
        cur = prob
        for ev in action
            cur = EcologicalInterfaces.apply_action(cur, ev)
        end
        return cur
    elseif action isa AbstractManagementAction
        sc = _ScheduledPBDMControl(action)
        if prob.structure isa MultiPopulationPBDM
            return _attach_coupled_control(prob, sc)
        else
            return _attach_single_species_action(prob, sc)
        end
    elseif action isa _ScheduledPBDMControl
        if prob.structure isa MultiPopulationPBDM
            return _attach_coupled_control(prob, action)
        else
            return _attach_single_species_action(prob, action)
        end
    elseif action isa AbstractVector{<:AbstractManagementAction}
        cur = prob
        for a in action
            cur = EcologicalInterfaces.apply_action(cur, a)
        end
        return cur
    elseif action isa NamedTuple
        cur = prob
        handled = Symbol[]
        if haskey(action, :events)
            evs = action.events isa AbstractVector ? action.events : [action.events]
            for ev in evs
                cur = EcologicalInterfaces.apply_action(cur, ev)
            end
            push!(handled, :events)
        end
        if haskey(action, :control)
            days = get(action, :days, nothing)
            rate = get(action, :rate, action.control.max_rate)
            cur = EcologicalInterfaces.apply_action(
                cur, _ScheduledPBDMControl(action.control; days = days, rate = rate)
            )
            append!(handled, (:control, :days, :rate))
        end
        if haskey(action, :controls)
            days = get(action, :days, nothing)
            for c in action.controls
                cur = EcologicalInterfaces.apply_action(
                    cur, _ScheduledPBDMControl(c; days = days)
                )
            end
            append!(handled, (:controls, :days))
        end
        if haskey(action, :spray_days)
            days = collect(Int, action.spray_days)
            eff = Float64(get(action, :efficacy, get(action, :kill_fraction, 0.8)))
            cw = Float64(get(action, :cost_weight, 0.0))
            tgt = Int(get(action, :target, 1))
            pc = PesticideControl(
                name = :spray, target = tgt, max_rate = 1.0,
                efficacy = eff, cost_weight = cw
            )
            cur = EcologicalInterfaces.apply_action(
                cur, _ScheduledPBDMControl(pc; days = days, rate = 1.0)
            )
            append!(handled, (:spray_days, :efficacy, :kill_fraction, :cost_weight, :target))
        end
        if haskey(action, :harvest_rate)
            hr = Float64(action.harvest_rate)
            days = get(action, :days, nothing)
            rev = Float64(get(action, :revenue_per_unit, 0.0))
            cw = Float64(get(action, :cost_weight, 0.0))
            tgt = Int(get(action, :target, 1))
            hc = HarvestControl(
                name = :harvest, target = tgt, max_rate = hr,
                revenue_per_unit = rev, cost_weight = cw
            )
            cur = EcologicalInterfaces.apply_action(
                cur, _ScheduledPBDMControl(hc; days = days, rate = hr)
            )
            append!(handled, (:harvest_rate, :days, :revenue_per_unit, :cost_weight, :target))
        end
        rest_keys = Tuple(k for k in keys(action) if !(k in handled))
        if !isempty(rest_keys)
            rest = NamedTuple{rest_keys}(Tuple(getproperty(action, k) for k in rest_keys))
            cur = EcologicalInterfaces.with_parameters(cur, rest)
        end
        return cur
    end
    throw(
        ArgumentError(
            "unsupported PBDM action of type $(typeof(action)); pass `no_intervention`, `nothing`, " *
                "an `AbstractManagementAction` (`PesticideControl`, `HarvestControl`, " *
                "`BiologicalReleaseControl`), an `AbstractScheduledEvent`, a `NamedTuple`, or a callable"
        )
    )
end

function _apply_single_species_day_actions!(pop::Population, actions, day::Int)
    for item in actions
        if item isa _ScheduledPBDMControl
            _is_active_day(item, day) || continue
            act = item.action
            if act isa PesticideControl
                kill = clamp(act.efficacy * item.rate, 0.0, 1.0)
                remove_fraction!(pop, kill)
            elseif act isa HarvestControl
                frac = clamp(item.rate, 0.0, 1.0)
                remove_fraction!(pop, frac)
            elseif act isa BiologicalReleaseControl
                inject!(pop, 1, item.rate)
            end
        elseif item isa SprayEvent
            if day in item.days
                kill = isempty(item.kill_fractions) ? 0.0 : clamp(item.kill_fractions[1], 0.0, 1.0)
                remove_fraction!(pop, kill)
            end
        elseif item isa SingleDayRelease
            if day == item.day
                inject!(pop, clamp(item.stage_idx, 1, n_stages(pop)), item.amount)
            end
        elseif item isa PulseRelease
            if item.start_day <= day <= item.end_day && ((day - item.start_day) % item.interval == 0)
                inject!(pop, clamp(item.stage_idx, 1, n_stages(pop)), item.amount)
            end
        end
    end
    return pop
end

function EcologicalInterfaces.simulate(
        prob::PBDMProblem;
        rng::AbstractRNG = Random.default_rng()
    )
    user_p = _extract_user_p(prob)
    repro_fn = _get_param(user_p, :reproduction_fn, nothing)
    actions = _get_param(user_p, :_pbdm_actions, nothing)

    if prob.structure isa SingleSpeciesPBDM && actions !== nothing && !isempty(actions)
        pop = deepcopy(prob.populations)
        weather = prob.weather
        t0, tf = prob.tspan
        n_days = tf - t0 + 1
        T = eltype(pop.stages[1].delay.W)
        ns = n_stages(pop)

        u = Vector{Vector{T}}(undef, n_days)
        lambdas = Vector{T}(undef, n_days)
        dd_accum = Vector{T}(undef, n_days)
        stage_dds = Matrix{T}(undef, ns, n_days)
        stage_tots = Matrix{T}(undef, ns, n_days)
        matur = Vector{T}(undef, n_days)

        prev_totals = T[delay_total(s.delay) for s in pop.stages]
        for d in 1:n_days
            day = t0 + d - 1
            w = get_weather(weather, day)
            result = _single_day!(prob.density, pop, w, prob.approach, prob.p, day, repro_fn)
            _apply_single_species_day_actions!(pop, actions, day)

            after_totals = T[delay_total(s.delay) for s in pop.stages]
            dd_accum[d] = result.degree_days
            stage_dds[:, d] = result.stage_degree_days
            matur[d] = result.maturation
            stage_tots[:, d] = after_totals

            total_now = sum(after_totals)
            total_prev = sum(prev_totals)
            lambdas[d] = total_prev > 0 ? total_now / total_prev : zero(T)
            u[d] = after_totals
            prev_totals = after_totals
        end
        return PBDMSolution(
            collect(t0:tf), u, nothing, nothing, :Success,
            lambdas, dd_accum, stage_dds, stage_tots, matur
        )
    end

    fresh = remake(prob; populations = deepcopy(prob.populations))
    if prob.structure isa SingleSpeciesPBDM && prob.density isa DensityDependent
        return solve(fresh, DirectIteration(); reproduction_fn = repro_fn)
    end
    return solve(fresh, DirectIteration())
end

# ----------------------------------------------------------------------------
# 2. EcologicalInterfaces.outcome for PBDM solutions
# ----------------------------------------------------------------------------

function EcologicalInterfaces.outcome(sol::PBDMSolution)
    n_days = length(sol.t)
    if n_days == 0
        return (
            final_population = 0.0,
            peak_population = 0.0,
            mean_population = 0.0,
            cumulative_biomass = 0.0,
            cumulative_maturation = 0.0,
            cumulative_degree_days = 0.0,
            succeeded = sol.retcode === :Success ? 1.0 : 0.0,
        )
    end
    daily_totals = vec(sum(sol.stage_totals; dims = 1))
    return (
        final_population = Float64(daily_totals[end]),
        peak_population = Float64(maximum(daily_totals)),
        mean_population = Float64(mean(daily_totals)),
        cumulative_biomass = Float64(sum(daily_totals)),
        cumulative_maturation = Float64(sum(sol.maturation)),
        cumulative_degree_days = Float64(sum(sol.degree_days)),
        succeeded = sol.retcode === :Success ? 1.0 : 0.0,
    )
end

function EcologicalInterfaces.outcome(sol::CoupledPBDMSolution)
    n_days = length(sol.t)
    daily_total = zeros(Float64, n_days)
    comp_pairs = Pair{Symbol, Float64}[]
    for name in sol.component_names
        traj = sol.component_totals[name]
        if !isempty(traj)
            daily_total .+= traj
            push!(comp_pairs, Symbol(:final_, name) => Float64(traj[end]))
        else
            push!(comp_pairs, Symbol(:final_, name) => 0.0)
        end
    end
    base = (
        final_population = n_days == 0 ? 0.0 : Float64(daily_total[end]),
        peak_population = n_days == 0 ? 0.0 : Float64(maximum(daily_total)),
        mean_population = n_days == 0 ? 0.0 : Float64(mean(daily_total)),
        cumulative_biomass = Float64(sum(daily_total)),
        n_events = Float64(length(sol.event_log)),
        succeeded = sol.retcode === :Success ? 1.0 : 0.0,
    )
    return merge(base, NamedTuple(comp_pairs))
end

function EcologicalInterfaces.outcome(sol::ContinuousPBDMSolution)
    n_t = length(sol.t)
    daily_total = zeros(Float64, n_t)
    sp_pairs = Pair{Symbol, Float64}[]
    for name in sol.species_names
        traj = species_trajectory(sol, name)
        if !isempty(traj)
            daily_total .+= traj
            push!(sp_pairs, Symbol(:final_, name) => Float64(traj[end]))
        else
            push!(sp_pairs, Symbol(:final_, name) => 0.0)
        end
    end
    ok = sol.retcode in (:Success, :Default) ? 1.0 : 0.0
    base = (
        final_biomass = n_t == 0 ? 0.0 : Float64(daily_total[end]),
        peak_biomass = n_t == 0 ? 0.0 : Float64(maximum(daily_total)),
        mean_biomass = n_t == 0 ? 0.0 : Float64(mean(daily_total)),
        cumulative_biomass = Float64(sum(daily_total)),
        succeeded = ok,
    )
    return merge(base, NamedTuple(sp_pairs))
end

function _daily_harvest_and_cost(prob::PBDMProblem, sol::PBDMSolution, actions)
    n_days = length(sol.t)
    daily_harvest = zeros(Float64, n_days)
    daily_rev = zeros(Float64, n_days)
    daily_cost = zeros(Float64, n_days)
    daily_totals = n_days == 0 ? Float64[] : vec(sum(sol.stage_totals; dims = 1))

    for item in actions
        item isa _ScheduledPBDMControl || continue
        act = item.action
        for (d, day) in enumerate(sol.t)
            _is_active_day(item, day) || continue
            if act isa HarvestControl
                h = clamp(item.rate, 0.0, 1.0)
                harvested = if h < 1.0
                    (h / (1.0 - h)) * daily_totals[d]
                else
                    d == 1 ? Float64(total_population(prob.populations)) : 0.0
                end
                daily_harvest[d] += harvested
                daily_rev[d] += act.revenue_per_unit * harvested
                daily_cost[d] += act.cost_weight * item.rate^2
            elseif act isa PesticideControl
                daily_cost[d] += act.cost_weight * item.rate^2
            elseif act isa BiologicalReleaseControl
                daily_cost[d] += act.cost_weight * item.rate^2
            end
        end
    end
    return daily_harvest, daily_rev, daily_cost
end

function _daily_harvest_and_cost(prob::PBDMProblem, sol::CoupledPBDMSolution, actions)
    n_days = length(sol.t)
    daily_harvest = zeros(Float64, n_days)
    daily_rev = zeros(Float64, n_days)
    daily_cost = zeros(Float64, n_days)
    sys = prob.populations

    for item in actions
        item isa _ScheduledPBDMControl || continue
        act = item.action
        target_sym = _target_component_symbol(sys, act.target, act.name)
        traj = get(sol.component_totals, target_sym, zeros(Float64, n_days))
        for (d, day) in enumerate(sol.t)
            _is_active_day(item, day) || continue
            if act isa HarvestControl
                h = clamp(item.rate, 0.0, 1.0)
                harvested = if h < 1.0
                    (h / (1.0 - h)) * traj[d]
                else
                    d == 1 ? Float64(total_population(sys[target_sym].population)) : 0.0
                end
                daily_harvest[d] += harvested
                daily_rev[d] += act.revenue_per_unit * harvested
                daily_cost[d] += act.cost_weight * item.rate^2
            elseif act isa PesticideControl
                daily_cost[d] += act.cost_weight * item.rate^2
            elseif act isa BiologicalReleaseControl
                daily_cost[d] += act.cost_weight * item.rate^2
            end
        end
    end
    return daily_harvest, daily_rev, daily_cost
end

function _augment_pbdm_economics(
        prob::PBDMProblem, sol::Union{PBDMSolution, CoupledPBDMSolution},
        base::NamedTuple
    )
    user_p = _extract_user_p(prob)
    actions = _get_param(user_p, :_pbdm_actions, Any[])

    damage_fn = _get_param(user_p, :damage_fn, nothing)
    potential_yield = _get_param(user_p, :potential_yield, nothing)
    revenue_fn = _get_param(user_p, :revenue_fn, nothing)
    price_per_unit = _get_param(user_p, :price_per_unit, nothing)
    costs = _get_param(user_p, :costs, nothing)
    fixed_cost = _get_param(user_p, :fixed_cost, nothing)
    discount_rate = _get_param(user_p, :discount_rate, nothing)
    pest_comp = _get_param(user_p, :pest_component, nothing)

    has_actions = !isempty(actions)
    has_econ = any(
        x -> x !== nothing,
        (
            damage_fn, potential_yield, revenue_fn, price_per_unit,
            costs, fixed_cost, discount_rate,
        )
    )
    (!has_actions && !has_econ) && return base

    daily_harvest, daily_harvest_rev, daily_ctrl_cost = _daily_harvest_and_cost(prob, sol, actions)
    cum_harvest = sum(daily_harvest)
    cum_ctrl_cost = sum(daily_ctrl_cost)
    cum_harvest_rev = sum(daily_harvest_rev)

    extra = Pair{Symbol, Float64}[]
    if has_actions
        push!(extra, :cumulative_harvest => Float64(cum_harvest))
        push!(extra, :cumulative_control_cost => Float64(cum_ctrl_cost))
    end

    # Damage & crop yield if damage_fn / potential_yield provided
    pest_pressure = if sol isa CoupledPBDMSolution && pest_comp !== nothing &&
            haskey(sol.component_totals, pest_comp)
        Float64(maximum(sol.component_totals[pest_comp]))
    else
        base.peak_population
    end

    cum_damage = 0.0
    crop_yield = 0.0
    if damage_fn !== nothing && potential_yield !== nothing
        cum_damage = Float64(yield_loss(damage_fn, pest_pressure, potential_yield))
        crop_yield = Float64(actual_yield(damage_fn, pest_pressure, potential_yield))
        push!(extra, :cumulative_damage => cum_damage)
        push!(extra, :cumulative_yield => crop_yield + cum_harvest)
    elseif potential_yield !== nothing
        crop_yield = Float64(potential_yield)
        push!(extra, :cumulative_yield => crop_yield + cum_harvest)
    elseif has_actions
        push!(extra, :cumulative_yield => Float64(cum_harvest))
    end

    if has_econ || cum_harvest_rev > 0.0
        crop_rev = if revenue_fn isa CropRevenue
            Float64(revenue(revenue_fn, crop_yield))
        elseif price_per_unit !== nothing
            Float64(price_per_unit) * crop_yield
        else
            0.0
        end
        gross_rev = crop_rev + cum_harvest_rev

        base_cost = if costs isa InputCostBundle
            Float64(total_cost(costs))
        elseif costs isa AbstractVector{<:AbstractCostFunction}
            Float64(total_cost(costs))
        elseif costs isa Real
            Float64(costs)
        else
            0.0
        end
        if fixed_cost !== nothing
            base_cost += Float64(fixed_cost)
        end
        tot_cost = base_cost + cum_ctrl_cost
        profit = Float64(net_profit(gross_rev, tot_cost))

        push!(extra, :gross_revenue => gross_rev)
        push!(extra, :total_cost => tot_cost)
        push!(extra, :net_profit => profit)

        if discount_rate !== nothing
            n_days = length(sol.t)
            cash_flows = zeros(Float64, max(1, n_days))
            if n_days > 0
                for d in 1:n_days
                    cash_flows[d] = daily_harvest_rev[d] - daily_ctrl_cost[d]
                end
                cash_flows[1] -= base_cost
                cash_flows[end] += crop_rev
            else
                cash_flows[1] = profit
            end
            push!(extra, :npv => Float64(npv(cash_flows, Float64(discount_rate))))
        end
    end

    return merge(base, NamedTuple(extra))
end

function EcologicalInterfaces.outcome(prob::PBDMProblem, sol::PBDMSolution)
    return _augment_pbdm_economics(prob, sol, EcologicalInterfaces.outcome(sol))
end

function EcologicalInterfaces.outcome(prob::PBDMProblem, sol::CoupledPBDMSolution)
    return _augment_pbdm_economics(prob, sol, EcologicalInterfaces.outcome(sol))
end

# ----------------------------------------------------------------------------
# 3. EcologicalInterfaces verbs for PBDMControlProblem & ManagementSolution
# ----------------------------------------------------------------------------

function _update_trophic_level(lev::TrophicLevel{T}, θ::NamedTuple) where {T}
    return TrophicLevel{T}(
        lev.name,
        T(get(θ, :demand_rate, lev.demand_rate)),
        get(θ, :fr, lev.fr),
        get(θ, :resp, lev.resp),
        T(get(θ, :conversion_efficiency, lev.conversion_efficiency)),
        T(get(θ, :intrinsic_rate, lev.intrinsic_rate)),
        T(get(θ, :carrying_capacity, lev.carrying_capacity)),
    )
end

function EcologicalInterfaces.with_parameters(prob::PBDMControlProblem{T}, θ) where {T}
    nt = _as_namedtuple(θ)
    new_levels = TrophicLevel{T}[]
    for lev in prob.levels
        if haskey(nt, lev.name) && nt[lev.name] isa NamedTuple
            push!(new_levels, _update_trophic_level(lev, nt[lev.name]))
        elseif lev.intrinsic_rate > 0 && (haskey(nt, :intrinsic_rate) || haskey(nt, :carrying_capacity))
            push!(new_levels, _update_trophic_level(lev, nt))
        elseif lev.intrinsic_rate == 0 && (haskey(nt, :demand_rate) || haskey(nt, :conversion_efficiency))
            push!(new_levels, _update_trophic_level(lev, nt))
        else
            push!(new_levels, lev)
        end
    end
    if haskey(nt, :levels)
        new_levels = collect(TrophicLevel{T}, nt.levels)
    end
    new_u0 = haskey(nt, :u0) ? T.(collect(nt.u0)) : copy(prob.u0)
    new_tspan = haskey(nt, :tspan) ? (T(nt.tspan[1]), T(nt.tspan[2])) : prob.tspan
    new_dt = haskey(nt, :dt) ? T(nt.dt) : prob.dt
    new_T = haskey(nt, :T_celsius) ? T(nt.T_celsius) :
        haskey(nt, :temperature_offset) ? T(prob.T_celsius + nt.temperature_offset) :
        prob.T_celsius
    new_obj = get(nt, :objective, prob.objective)
    return PBDMControlProblem{T}(
        new_levels, copy(prob.controls), new_obj, new_u0, new_tspan, new_dt, new_T
    )
end

function EcologicalInterfaces.apply_action(
        prob::PBDMControlProblem{T},
        ::EcologicalInterfaces.NoIntervention
    ) where {T}
    return PBDMControlProblem{T}(
        copy(prob.levels), AbstractManagementAction[], prob.objective,
        copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
    )
end

function _set_control_rate(c::PesticideControl, rate::Real)
    return PesticideControl(c.name, c.target, Float64(rate), c.efficacy, c.cost_weight)
end
function _set_control_rate(c::BiologicalReleaseControl, rate::Real)
    return BiologicalReleaseControl(c.name, c.target, Float64(rate), c.cost_weight)
end
function _set_control_rate(c::HarvestControl, rate::Real)
    return HarvestControl(c.name, c.target, Float64(rate), c.revenue_per_unit, c.cost_weight)
end

function EcologicalInterfaces.apply_action(prob::PBDMControlProblem{T}, action) where {T}
    action === nothing && return EcologicalInterfaces.apply_action(prob, EcologicalInterfaces.no_intervention)
    if action isa Function
        return action(
            PBDMControlProblem{T}(
                copy(prob.levels), copy(prob.controls), prob.objective,
                copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
            )
        )
    elseif action isa AbstractManagementAction
        return PBDMControlProblem{T}(
            copy(prob.levels), AbstractManagementAction[action], prob.objective,
            copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
        )
    elseif action isa AbstractVector{<:AbstractManagementAction}
        return PBDMControlProblem{T}(
            copy(prob.levels), AbstractManagementAction[c for c in action], prob.objective,
            copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
        )
    elseif action isa NamedTuple
        if haskey(action, :controls)
            ctrls = action.controls isa AbstractVector ?
                AbstractManagementAction[c for c in action.controls] :
                AbstractManagementAction[action.controls]
            return PBDMControlProblem{T}(
                copy(prob.levels), ctrls, prob.objective,
                copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
            )
        end
        # Match keys to existing control names to override their rates
        ctrl_names = Set(c.name for c in prob.controls)
        matched = [k for k in keys(action) if k in ctrl_names]
        new_controls = AbstractManagementAction[
            (c.name in matched ? _set_control_rate(c, getproperty(action, c.name)) : c)
                for c in prob.controls
        ]
        cur = PBDMControlProblem{T}(
            copy(prob.levels), new_controls, prob.objective,
            copy(prob.u0), prob.tspan, prob.dt, prob.T_celsius
        )
        rest_keys = Tuple(k for k in keys(action) if !(k in ctrl_names))
        if !isempty(rest_keys)
            rest = NamedTuple{rest_keys}(Tuple(getproperty(action, k) for k in rest_keys))
            cur = EcologicalInterfaces.with_parameters(cur, rest)
        end
        return cur
    end
    throw(
        ArgumentError(
            "unsupported action of type $(typeof(action)) for PBDMControlProblem"
        )
    )
end

function _control_acquire(fr::FraserGilbertResponse, supply::Real, demand::Real)
    (demand <= 0 || supply <= 0) && return 0.0
    return demand * (1.0 - exp(-fr.a * supply / (demand + 1.0e-10)))
end
_control_acquire(fr, supply::Real, demand::Real) = Float64(acquire(fr, supply, demand))

function EcologicalInterfaces.simulate(
        prob::PBDMControlProblem{T};
        rng::AbstractRNG = Random.default_rng()
    ) where {T}
    levels = prob.levels
    n_levels = length(levels)
    n_controls = length(prob.controls)
    dt = Float64(prob.dt)
    T_c = Float64(prob.T_celsius)
    n_steps = max(0, Int(ceil((prob.tspan[2] - prob.tspan[1]) / dt)))
    ts = Float64[prob.tspan[1] + i * dt for i in 0:n_steps]
    R = Float64[respiration_rate(lev.resp, T_c) for lev in levels]

    state = zeros(Float64, n_levels, n_steps + 1)
    state[:, 1] .= Float64.(prob.u0)

    ctrl_mat = zeros(Float64, n_controls, n_steps + 1)
    for (j, act) in enumerate(prob.controls)
        ctrl_mat[j, :] .= Float64(act.max_rate)
    end

    for t_idx in 1:n_steps
        for i in 1:n_levels
            lev = levels[i]
            Mi = state[i, t_idx]
            if i == 1
                growth = lev.intrinsic_rate * Mi * (1.0 - Mi / lev.carrying_capacity)
            else
                M_res = state[i - 1, t_idx]
                demand = lev.demand_rate * Mi
                growth = lev.conversion_efficiency * _control_acquire(lev.fr, M_res, demand)
            end
            resp = R[i] * Mi
            consumption = if i < n_levels
                lev_above = levels[i + 1]
                demand_above = lev_above.demand_rate * state[i + 1, t_idx]
                _control_acquire(lev_above.fr, Mi, demand_above)
            else
                0.0
            end
            ctrl_loss = 0.0
            for (j, act) in enumerate(prob.controls)
                u_j = ctrl_mat[j, t_idx]
                if act isa PesticideControl && act.target == i
                    ctrl_loss += act.efficacy * u_j * Mi
                elseif act isa BiologicalReleaseControl && act.target == i
                    ctrl_loss -= u_j
                elseif act isa HarvestControl && act.target == i
                    ctrl_loss += u_j * Mi
                end
            end
            state[i, t_idx + 1] = max(0.0, Mi + dt * (growth - resp - consumption - ctrl_loss))
        end
    end

    obj = prob.objective
    obj_val = 0.0
    if obj isa MinimizeDamage
        for t_idx in 1:(n_steps + 1)
            for i in 1:n_levels
                if i <= length(obj.damage_weights) && obj.damage_weights[i] > 0
                    obj_val += obj.damage_weights[i] * state[i, t_idx]
                end
            end
            for (j, act) in enumerate(prob.controls)
                obj_val += act.cost_weight * obj.control_cost_weight * ctrl_mat[j, t_idx]^2
            end
        end
    elseif obj isa MaximizeProfit
        for t_idx in 1:n_steps
            disc = 1.0 / (1.0 + obj.discount_rate)^((t_idx - 1) * dt)
            for (j, act) in enumerate(prob.controls)
                u_j = ctrl_mat[j, t_idx]
                if act isa HarvestControl
                    unit_rev = act.revenue_per_unit > 0 ? act.revenue_per_unit :
                        (act.target == obj.resource_level ? obj.price_per_unit : 0.0)
                    obj_val += disc * unit_rev * dt * u_j * state[act.target, t_idx]
                end
                obj_val -= disc * act.cost_weight * obj.control_cost_weight * u_j^2
            end
        end
    end

    return ManagementSolution{Float64}(
        ts, state, ctrl_mat, obj_val,
        Symbol[lev.name for lev in levels],
        Symbol[a.name for a in prob.controls],
        :Success,
    )
end

function EcologicalInterfaces.outcome(sol::ManagementSolution)
    n_t = length(sol.t)
    daily_tot = n_t == 0 ? Float64[] : vec(sum(sol.state; dims = 1))
    lev_pairs = Pair{Symbol, Float64}[
        Symbol(:final_, label) => (n_t == 0 ? 0.0 : Float64(sol.state[i, end]))
            for (i, label) in enumerate(sol.state_labels)
    ]
    ok = sol.termination_status in (:Success, :LOCALLY_SOLVED, :OPTIMAL) ? 1.0 : 0.0
    base = (
        final_biomass = n_t == 0 ? 0.0 : Float64(daily_tot[end]),
        peak_biomass = n_t == 0 ? 0.0 : Float64(maximum(daily_tot)),
        cumulative_biomass = Float64(sum(daily_tot)),
        cumulative_control = isempty(sol.controls) ? 0.0 : Float64(sum(sol.controls)),
        objective_value = Float64(sol.objective_value),
        succeeded = ok,
    )
    return merge(base, NamedTuple(lev_pairs))
end

function EcologicalInterfaces.outcome(prob::PBDMControlProblem, sol::ManagementSolution)
    base = EcologicalInterfaces.outcome(sol)
    n_steps = max(0, length(sol.t) - 1)
    dt = Float64(prob.dt)
    obj = prob.objective

    cum_harvest = 0.0
    cum_revenue = 0.0
    cum_ctrl_cost = 0.0
    cum_damage = 0.0
    ctrl_cost_scale = obj isa Union{MinimizeDamage, MaximizeProfit} ? obj.control_cost_weight : 1.0
    disc_rate = obj isa MaximizeProfit ? obj.discount_rate : 0.0
    discounted_net = 0.0

    if obj isa MinimizeDamage
        for t_idx in 1:(n_steps + 1), i in 1:min(size(sol.state, 1), length(obj.damage_weights))
            if obj.damage_weights[i] > 0
                cum_damage += obj.damage_weights[i] * sol.state[i, t_idx]
            end
        end
    end

    for t_idx in 1:n_steps
        disc = 1.0 / (1.0 + disc_rate)^((t_idx - 1) * dt)
        step_rev = 0.0
        step_cost = 0.0
        for (j, act) in enumerate(prob.controls)
            j <= size(sol.controls, 1) || continue
            u_j = sol.controls[j, t_idx]
            if act isa HarvestControl
                h_flow = dt * u_j * sol.state[act.target, t_idx]
                cum_harvest += h_flow
                unit_rev = act.revenue_per_unit > 0 ? act.revenue_per_unit :
                    (
                        obj isa MaximizeProfit && act.target == obj.resource_level ?
                        obj.price_per_unit : 0.0
                    )
                step_rev += unit_rev * h_flow
            end
            step_cost += act.cost_weight * ctrl_cost_scale * u_j^2
        end
        cum_revenue += step_rev
        cum_ctrl_cost += step_cost
        discounted_net += disc * (step_rev - step_cost)
    end

    # Include terminal step control cost for MinimizeDamage parity
    if obj isa MinimizeDamage && n_steps >= 0 && !isempty(prob.controls) && size(sol.controls, 2) >= n_steps + 1
        for (j, act) in enumerate(prob.controls)
            j <= size(sol.controls, 1) || continue
            u_end = sol.controls[j, n_steps + 1]
            c_end = act.cost_weight * ctrl_cost_scale * u_end^2
            cum_ctrl_cost += c_end
            discounted_net -= c_end
        end
    end

    return merge(
        base, (
            cumulative_harvest = Float64(cum_harvest),
            cumulative_damage = Float64(cum_damage),
            cumulative_control_cost = Float64(cum_ctrl_cost),
            cumulative_revenue = Float64(cum_revenue),
            net_profit = Float64(cum_revenue - cum_ctrl_cost),
            npv = Float64(discounted_net),
        )
    )
end
