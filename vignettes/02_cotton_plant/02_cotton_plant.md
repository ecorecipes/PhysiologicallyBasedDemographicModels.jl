# Cotton Plant Model
Simon Frost

- [Background](#background)
- [Model Parameters](#model-parameters)
- [Plant Organ Populations](#plant-organ-populations)
- [Photosynthesis and Resource
  Allocation](#photosynthesis-and-resource-allocation)
- [Weather Data: Londrina, Brazil
  (1982–83)](#weather-data-londrina-brazil-198283)
- [Running the Simulation](#running-the-simulation)
- [Tracking Phenological Events](#tracking-phenological-events)
- [Stage-Specific Population
  Dynamics](#stage-specific-population-dynamics)
  - [Organ biomass trajectories](#organ-biomass-trajectories)
- [Supply/Demand Analysis](#supplydemand-analysis)
- [Sensitivity Analysis: Temperature
  Effects](#sensitivity-analysis-temperature-effects)
  - [Temperature sensitivity: fruit biomass
    comparison](#temperature-sensitivity-fruit-biomass-comparison)
- [Key Insights](#key-insights)

Primary reference: (Gutierrez et al. 1984).

## Background

This vignette reproduces the cotton (*Gossypium hirsutum* L., cv.
IAC-17) PBDM from the foundational paper by Gutierrez, Pizzamiglio, dos
Santos, Villacorta, and others (1984). This is the canonical example of
a distributed delay plant population model — the paper that introduced
the general framework.

The cotton plant model tracks four organ populations (leaves, stems,
roots, fruit) through physiological time, with growth driven by
photosynthetic supply and demand-based allocation. Fruit shedding occurs
when the supply/demand ratio drops below critical thresholds.

**Reference:** Gutierrez et al. (1984). *A general distributed delay
time varying life table plant population model: Cotton growth and
development as an example.* Ecological Modelling 44:247–260.

## Model Parameters

``` julia
using PhysiologicallyBasedDemographicModels
using CairoMakie
const T_THRESHOLD = 12.0  # °C

# Development rate (linear degree-day model)
dev_rate = LinearDevelopmentRate(T_THRESHOLD, 40.0)

# Key phenological benchmarks (in degree-days above 12°C)
const DD_FFB   = 415.0   # First fruiting branch
const DD_PEAK  = 940.0   # Peak squaring
const DD_BOLL  = 1200.0  # First open boll
const DD_LEAF_SENESCE = 700.0  # Leaf senescence age
```

    700.0

## Plant Organ Populations

Each organ type is modeled as a distributed delay population. The `k`
parameter controls the shape of the age distribution — higher `k` gives
a tighter (more deterministic) distribution of developmental times.

``` julia
# Cotton plant organ populations with k=30 substages
k = 30

# Leaves: τ = 700 DD (senescence age)
leaf_delay = DistributedDelay(k, DD_LEAF_SENESCE; W0=0.5)  # Initial seed mass
leaf_stage = LifeStage(:leaf, leaf_delay, dev_rate, 0.001)

# Stems: long-lived structural tissue (τ = 2000 DD)
stem_delay = DistributedDelay(k, 2000.0; W0=0.3)
stem_stage = LifeStage(:stem, stem_delay, dev_rate, 0.0005)

# Roots: τ = 150 DD (rapid turnover)
root_delay = DistributedDelay(k, 150.0; W0=0.2)
root_stage = LifeStage(:root, root_delay, dev_rate, 0.002)

# Fruit (squares → bolls): τ = 800 DD to open boll
fruit_delay = DistributedDelay(k, 800.0; W0=0.0)
fruit_stage = LifeStage(:fruit, fruit_delay, dev_rate, 0.001)

cotton = Population(:cotton_IAC17, [leaf_stage, stem_stage, root_stage, fruit_stage])
```

    Population{Float64}(:cotton_IAC17, LifeStage{Float64, LinearDevelopmentRate{Float64}}[LifeStage{Float64, LinearDevelopmentRate{Float64}}(:leaf, DistributedDelay{Float64}(30, 700.0, [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5  …  0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]), LinearDevelopmentRate{Float64}(12.0, 40.0), 0.001), LifeStage{Float64, LinearDevelopmentRate{Float64}}(:stem, DistributedDelay{Float64}(30, 2000.0, [0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3  …  0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3]), LinearDevelopmentRate{Float64}(12.0, 40.0), 0.0005), LifeStage{Float64, LinearDevelopmentRate{Float64}}(:root, DistributedDelay{Float64}(30, 150.0, [0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2  …  0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2]), LinearDevelopmentRate{Float64}(12.0, 40.0), 0.002), LifeStage{Float64, LinearDevelopmentRate{Float64}}(:fruit, DistributedDelay{Float64}(30, 800.0, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0  …  0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]), LinearDevelopmentRate{Float64}(12.0, 40.0), 0.001)])

## Photosynthesis and Resource Allocation

The cotton model uses a **Frazer-Gilbert** functional response for light
interception. The supply/demand ratio `φ` determines how much of the
genetic growth potential is realized.

``` julia
# Light interception functional response
# Search rate 'a' represents canopy architecture efficiency
light_response = FraserGilbertResponse(0.7)

# Temperature-dependent respiration (Q₁₀ = 2.3)
# Maintenance respiration rates at 25°C (fraction of dry mass per day)
leaf_resp  = Q10Respiration(0.030, 2.3, 25.0)  # 3.0% per day
stem_resp  = Q10Respiration(0.015, 2.3, 25.0)  # 1.5% per day
root_resp  = Q10Respiration(0.010, 2.3, 25.0)  # 1.0% per day
fruit_resp = Q10Respiration(0.010, 2.3, 25.0)  # 1.0% per day

# The approach-aware stepper separates a biodemographic-function (BDF)
# layer from a metabolic-pool (MP) allocation layer. The BDF layer uses
# a representative canopy-scale respiration model, while the MP template
# stores relative sink strengths that are scaled internally by stage totals.
canopy_resp = Q10Respiration(0.01625, 2.3, 25.0)  # mean of tissue-specific rates
cotton_bdf = BiodemographicFunctions(dev_rate, light_response, canopy_resp;
                                     label=:cotton_bdf)
cotton_mp = MetabolicPool(1.0,
    [0.8, 0.6, 0.4, 1.2],
    [:leaf, :stem, :root, :fruit])
cotton_hybrid = CoupledPBDMModel(cotton_bdf, cotton_mp; label=:cotton_hybrid)
```

    CoupledPBDMModel{BiodemographicFunctions{LinearDevelopmentRate{Float64}, FraserGilbertResponse{Float64}, Q10Respiration{Float64}}, MetabolicPool{Float64}}(BiodemographicFunctions{LinearDevelopmentRate{Float64}, FraserGilbertResponse{Float64}, Q10Respiration{Float64}}(LinearDevelopmentRate{Float64}(12.0, 40.0), FraserGilbertResponse{Float64}(0.7), Q10Respiration{Float64}(0.01625, 2.3, 25.0), :cotton_bdf), MetabolicPool{Float64}(1.0, [0.8, 0.6, 0.4, 1.2], [:leaf, :stem, :root, :fruit]), :cotton_hybrid)

## Weather Data: Londrina, Brazil (1982–83)

We simulate a growing season using synthetic weather that approximates
the subtropical conditions at Londrina, Paraná, Brazil.

``` julia
# Approximate Londrina weather: warm and humid growing season
# Planting: October 25 (day 298), harvest: May (day ~150 next year)
# We simulate 210 days covering the growing season

n_days = 210
temps = Float64[]
rads  = Float64[]
for d in 1:n_days
    # Approximate seasonal temperature cycle (Southern Hemisphere summer)
    day_of_year = mod(297 + d, 365) + 1
    T = 22.0 + 5.0 * sin(2π * (day_of_year - 355) / 365)
    push!(temps, T)
    # Solar radiation (cal/cm²/day → approximate as MJ/m²)
    R = 18.0 + 6.0 * sin(2π * (day_of_year - 355) / 365)
    push!(rads, R)
end

weather_days = [DailyWeather(temps[d], temps[d]-4, temps[d]+4;
                             radiation=rads[d]) for d in 1:n_days]
weather = WeatherSeries(weather_days; day_offset=1)
```

    WeatherSeries{Float64}(DailyWeather{Float64}[DailyWeather{Float64}(17.89261723348793, 13.892617233487929, 21.89261723348793, 13.071140680185515, 12.0, 0.0, 0.5), DailyWeather{Float64}(17.942304704963195, 13.942304704963195, 21.942304704963195, 13.130765645955833, 12.0, 0.0, 0.5), DailyWeather{Float64}(17.993194559126618, 13.993194559126618, 21.993194559126618, 13.191833470951941, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.045271716216114, 14.045271716216114, 22.045271716216114, 13.254326059459338, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.098520744646123, 14.098520744646123, 22.098520744646123, 13.318224893575348, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.15292586558031, 14.152925865580311, 22.15292586558031, 13.383511038696373, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.208470957607187, 14.208470957607187, 22.208470957607187, 13.450165149128626, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.265139561517223, 14.265139561517223, 22.265139561517223, 13.518167473820668, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.322914885180072, 14.322914885180072, 22.322914885180072, 13.587497862216086, 12.0, 0.0, 0.5), DailyWeather{Float64}(18.381779808520438, 14.381779808520438, 22.381779808520438, 13.658135770224526, 12.0, 0.0, 0.5)  …  DailyWeather{Float64}(25.07642299981664, 21.07642299981664, 29.07642299981664, 21.691707599779967, 12.0, 0.0, 0.5), DailyWeather{Float64}(25.008120316124614, 21.008120316124614, 29.008120316124614, 21.609744379349536, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.938926261462367, 20.938926261462367, 28.938926261462367, 21.52671151375484, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.868861339521622, 20.868861339521622, 28.868861339521622, 21.442633607425947, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.797946312050883, 20.797946312050883, 28.797946312050883, 21.357535574461057, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.726202192703255, 20.726202192703255, 28.726202192703255, 21.271442631243904, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.653650240809664, 20.653650240809664, 28.653650240809664, 21.1843802889716, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.580311955079264, 20.580311955079264, 28.580311955079264, 21.096374346095114, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.506209067228877, 20.506209067228877, 28.506209067228877, 21.007450880674654, 12.0, 0.0, 0.5), DailyWeather{Float64}(24.43136353554345, 20.43136353554345, 28.43136353554345, 20.91763624265214, 12.0, 0.0, 0.5)], 1)

## Running the Simulation

We simulate daily organ growth by coupling canopy light interception
(`FraserGilbertResponse`), maintenance respiration (`Q10Respiration`),
priority-based metabolic pool allocation (`MetabolicPool`), and
distributed-delay organ turnover (`step_delay!`).

``` julia
function simulate_cotton(weather_series::WeatherSeries; k::Int = 30)
    n_days = length(weather_series.days)
    # Four organ pools (g dry matter per plant)
    leaf  = DistributedDelay(k, DD_LEAF_SENESCE; W0 = 0.05)  # 1.5 g initial seedling leaf
    stem  = DistributedDelay(k, 2000.0;          W0 = 0.03)  # 0.9 g initial stem
    root  = DistributedDelay(k, 150.0;           W0 = 0.02)  # 0.6 g initial root
    fruit = DistributedDelay(k, 800.0;           W0 = 0.0)   # 0.0 g until FFB

    traj = zeros(4, n_days)
    cdd_vec = zeros(n_days)
    phi_vec = zeros(n_days)
    cum_dd = 0.0
    mature_bolls = 0.0

    for d in 1:n_days
        w = get_weather(weather_series, d)
        dd = degree_days(dev_rate, w.T_mean)
        cum_dd += dd
        cdd_vec[d] = cum_dd

        L = delay_total(leaf)
        S = delay_total(stem)
        R = delay_total(root)
        F = delay_total(fruit)

        # Beer's-Law-like canopy photosynthesis via Frazer-Gilbert response
        # Effective LAI from leaf mass (SLA ≈ 0.02 m²/g, 10 plants/m²)
        lai = 0.02 * L * 10.0
        intercepted_rad = w.radiation * (1.0 - exp(-0.65 * lai))
        max_demand_photo = 0.45 * max(L, 0.5)
        gross_supply = acquire(light_response, 0.32 * intercepted_rad, max_demand_photo)

        # Tissue-specific Q₁₀ maintenance respiration
        resp_demand = (
            respiration_rate(leaf_resp, w.T_mean) * L +
            respiration_rate(stem_resp, w.T_mean) * S +
            respiration_rate(root_resp, w.T_mean) * R +
            respiration_rate(fruit_resp, w.T_mean) * F
        )

        # Phenology-dependent sink demands (g DM / plant / day)
        veg_scale = max(0.05, 1.0 - cum_dd / 1600.0)
        d_leaf  = 0.012 * dd * max(L, 0.5) * veg_scale * (1.0 / (1.0 + L / 45.0))
        d_stem  = 0.008 * dd * max(L, 0.5) * veg_scale * (1.0 / (1.0 + S / 40.0))
        d_root  = 0.006 * dd * max(L, 0.5) * veg_scale * (1.0 / (1.0 + R / 15.0))
        d_fruit = cum_dd >= DD_FFB ? (0.014 * dd * (0.4 + 0.03 * L) * (1.0 / (1.0 + F / 60.0))) : 0.0

        # Priority allocation: respiration > fruit > leaf > stem > root
        pool = MetabolicPool(
            gross_supply,
            [resp_demand, d_fruit, d_leaf, d_stem, d_root],
            [:respiration, :fruit, :leaf, :stem, :root]
        )
        alloc = allocate(pool)
        phi = supply_demand_index(pool)
        phi_vec[d] = phi

        # Shedding stress on young fruit when supply/demand ratio φ < 0.7
        fruit_stress = phi < 0.7 ? clamp(0.08 * (0.7 - phi) / 0.7, 0.0, 0.3) : 0.0

        step_delay!(leaf,  dd, alloc[3]; μ = 0.0004)
        step_delay!(stem,  dd, alloc[4]; μ = 0.0002)
        step_delay!(root,  dd, alloc[5]; μ = 0.0010)
        f_res = step_delay!(fruit, dd, alloc[2]; μ = 0.0004, stress = fruit_stress)
        mature_bolls += f_res.outflow

        traj[1, d] = delay_total(leaf)
        traj[2, d] = delay_total(stem)
        traj[3, d] = delay_total(root)
        traj[4, d] = delay_total(fruit) + mature_bolls
    end

    return (t = collect(1:n_days), traj = traj, cdd = cdd_vec, phi = phi_vec,
            yield = traj[4, end])
end

sol = simulate_cotton(weather)
@assert sol.yield > 5.0 "Expected positive cotton fruit yield, got $(sol.yield)"
@assert argmax(sol.traj[1, :]) > 10 "Leaf biomass should grow beyond day 1"
println("Approach family: ", approach_family(cotton_hybrid))
println("Final cumulative DD: ", round(sol.cdd[end], digits=1))
println("Mean supply/demand ratio φ: ", round(sum(sol.phi) / length(sol.phi), digits=3))
println("Final cumulative fruit yield: ", round(sol.yield, digits=1), " g DM/plant")
```

    Approach family: hybrid
    Final cumulative DD: 2518.6
    Mean supply/demand ratio φ: 0.822
    Final cumulative fruit yield: 23.5 g DM/plant

## Tracking Phenological Events

``` julia
cdd = sol.cdd

# Find days when key DD thresholds are crossed
for (name, threshold) in [("First fruiting branch", DD_FFB),
                          ("Peak squaring", DD_PEAK),
                          ("First open boll", DD_BOLL)]
    idx = findfirst(c -> c >= threshold, cdd)
    if idx !== nothing
        println("$name: day $(sol.t[idx]) ($(round(cdd[idx], digits=0)) DD)")
    end
end
```

    First fruiting branch: day 55 (423.0 DD)
    Peak squaring: day 100 (951.0 DD)
    First open boll: day 118 (1201.0 DD)

## Stage-Specific Population Dynamics

``` julia
using Statistics

stage_names = [:leaf, :stem, :root, :fruit]
for (i, name) in enumerate(stage_names)
    traj = sol.traj[i, :]
    peak_val = maximum(traj)
    peak_day = sol.t[argmax(traj)]
    println("$name: peak=$(round(peak_val, digits=1)) g DM/plant at day $peak_day")
end
```

    leaf: peak=79.4 g DM/plant at day 96
    stem: peak=31.7 g DM/plant at day 141
    root: peak=5.6 g DM/plant at day 43
    fruit: peak=23.5 g DM/plant at day 210

### Organ biomass trajectories

``` julia
organ_colors = [:forestgreen, :saddlebrown, :darkorange, :purple]

fig = Figure(size=(800, 500))
ax = Axis(fig[1, 1], xlabel="Day", ylabel="Biomass (g DM / plant)",
          title="Cotton Organ Dynamics — IAC-17, Londrina")

for (i, name) in enumerate(stage_names)
    traj = sol.traj[i, :]
    lines!(ax, sol.t, traj, color=organ_colors[i],
           linewidth=2, label=String(name))
end

# Mark phenological milestones
for (lbl, dd_thresh, ls) in [("FFB", DD_FFB, :dash), ("Peak sq.", DD_PEAK, :dot), ("Open boll", DD_BOLL, :dashdot)]
    idx = findfirst(c -> c >= dd_thresh, cdd)
    if idx !== nothing
        vlines!(ax, [sol.t[idx]], color=:gray50, linestyle=ls, linewidth=1, label=lbl)
    end
end

axislegend(ax, position=:lt, framevisible=false, labelsize=10)
fig
```

![](02_cotton_plant_files/figure-commonmark/cell-9-output-1.png)

## Supply/Demand Analysis

The supply/demand ratio `φ` is central to cotton growth. When `φ < 1`,
the plant cannot meet all demands and begins shedding fruit (squares and
young bolls).

``` julia
# Demonstrate the metabolic pool allocation at peak canopy (day 100)
snap_day = 100
leaf_mass  = sol.traj[1, snap_day]
stem_mass  = sol.traj[2, snap_day]
root_mass  = sol.traj[3, snap_day]
fruit_mass = sol.traj[4, snap_day]

# Photosynthetic supply at day 100
T_current = temps[snap_day]
radiation = rads[snap_day]
lai_snap = 0.02 * leaf_mass * 10.0
supply = acquire(light_response, 0.32 * radiation * (1.0 - exp(-0.65 * lai_snap)), 0.45 * leaf_mass)

# Demands in priority order
resp_demand = (respiration_rate(leaf_resp, T_current) * leaf_mass +
               respiration_rate(stem_resp, T_current) * stem_mass +
               respiration_rate(root_resp, T_current) * root_mass +
               respiration_rate(fruit_resp, T_current) * fruit_mass)

growth_demand = 0.02 * (leaf_mass + stem_mass + root_mass)
fruit_demand = 0.03 * max(fruit_mass, 1.0)

pool = MetabolicPool(supply,
    [resp_demand, fruit_demand, growth_demand],
    [:respiration, :fruit_growth, :vegetative_growth])

alloc = allocate(pool)
φ = supply_demand_index(pool)
@assert φ > 0.0 "Expected positive supply/demand ratio φ"

println("Snapshot at day $snap_day (T = $(round(T_current, digits=1))°C):")
println("Supply/Demand ratio φ = ", round(φ, digits=3))
println("Respiration: ", round(alloc[1], digits=2), " / ", round(resp_demand, digits=2))
println("Fruit:       ", round(alloc[2], digits=2), " / ", round(fruit_demand, digits=2))
println("Vegetative:  ", round(alloc[3], digits=2), " / ", round(growth_demand, digits=2))
```

    Snapshot at day 100 (T = 25.4°C):
    Supply/Demand ratio φ = 0.887
    Respiration: 2.89 / 2.89
    Fruit:       0.26 / 0.26
    Vegetative:  1.46 / 2.04

## Sensitivity Analysis: Temperature Effects

Gutierrez et al. (1984) showed that cotton yields are strongly sensitive
to warming because higher temperatures accelerate $Q_{10}$ respiration
and shorten the boll-filling window. Let’s compare standard weather
against $-10\%$ ($-2.2\,^\circ\text{C}$) and $+10\%$
($+2.2\,^\circ\text{C}$) scenarios.

``` julia
# Compare three temperature scenarios
scenarios = [("Standard", 0.0), ("-10%", -2.2), ("+10%", +2.2)]
scenario_sols = []
yield_map = Dict{String, Float64}()
for (label, offset) in scenarios
    mod_temps = temps .+ offset
    mod_days = [DailyWeather(mod_temps[d], mod_temps[d]-4, mod_temps[d]+4;
                             radiation=rads[d]) for d in 1:n_days]
    mod_weather = WeatherSeries(mod_days; day_offset=1)

    s = simulate_cotton(mod_weather)
    push!(scenario_sols, (label, s))
    yield_map[label] = s.yield
    println("$label: total DD=$(round(s.cdd[end], digits=0)), " *
            "mean φ=$(round(mean(s.phi), digits=3)), " *
            "final fruit yield=$(round(s.yield, digits=1)) g DM/plant")
end
@assert yield_map["+10%"] < yield_map["Standard"] "Warming (+10%) should reduce cotton yield via higher respiration"
pct_change_warm = round(100 * (yield_map["+10%"] - yield_map["Standard"]) / yield_map["Standard"], digits=1)
pct_change_cool = round(100 * (yield_map["-10%"] - yield_map["Standard"]) / yield_map["Standard"], digits=1)
println("Relative yield change: -10% temp = $(pct_change_cool)%, +10% temp = $(pct_change_warm)%")
```

    Standard: total DD=2519.0, mean φ=0.822, final fruit yield=23.5 g DM/plant
    -10%: total DD=2057.0, mean φ=0.835, final fruit yield=24.1 g DM/plant
    +10%: total DD=2981.0, mean φ=0.79, final fruit yield=22.4 g DM/plant
    Relative yield change: -10% temp = 2.5%, +10% temp = -4.9%

### Temperature sensitivity: fruit biomass comparison

``` julia
fig = Figure(size=(800, 450))
ax = Axis(fig[1, 1], xlabel="Day", ylabel="Cumulative fruit biomass (g DM/plant)",
          title="Cotton Fruit Growth Under Temperature Scenarios")

scen_colors = [:steelblue, :teal, :firebrick]
for (i, (label, s)) in enumerate(scenario_sols)
    lines!(ax, s.t, s.traj[4, :], color=scen_colors[i],
           linewidth=2, label=label)
end

axislegend(ax, position=:lt, framevisible=false)
fig
```

![](02_cotton_plant_files/figure-commonmark/cell-12-output-1.png)

## Key Insights

1.  **Physiological time drives phenology**: Warmer temperatures
    accumulate more degree-days per calendar day, advancing first
    fruiting branch, peak squaring, and boll maturation.

2.  **Supply/demand allocation**: Maintenance respiration is satisfied
    first, followed by fruit growth and vegetative tissues. When canopy
    respiration rises relative to intercepted photosynthate (`φ < 0.7`),
    young fruit experience shedding stress.

3.  **Asymmetric temperature sensitivity**: In our simplified
    simulation, a `+10%` (`+2.2 °C`) warming reduces final fruit yield
    by 4.9% (driven by exponential $Q_{10}$ respiration costs and
    shortened vegetative canopy build-up), qualitatively matching
    Gutierrez et al. (1984)’s finding that warming depresses cotton
    yield more sharply than cooling (which changes yield by 2.5% here).

4.  **Solar radiation**: Light interception saturates with LAI;
    prolonged cloudy periods reduce photosynthetic supply and trigger
    fruit shedding.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Gutierrez1984Cotton" class="csl-entry">

Gutierrez, A. P., M. A. Pizzamiglio, W. J. dos Santos, R. Tennyson, and
A. M. Villacorta. 1984. “A General Distributed Delay Time Varying Life
Table Plant Population Model: Cotton (<span class="nocase">Gossypium
hirsutum</span> l.) Growth and Development as an Example.” *Ecological
Modelling* 44: 247–60. <https://doi.org/10.1016/0304-3800(84)90071-1>.

</div>

</div>
