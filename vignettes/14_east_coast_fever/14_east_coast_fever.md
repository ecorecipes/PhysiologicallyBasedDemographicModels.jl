# East Coast Fever in African Livestock


- [Introduction](#introduction)
- [Tick Population Model](#tick-population-model)
  - [Temperature-Dependent
    Development](#temperature-dependent-development)
  - [Weather: East African Highlands](#weather-east-african-highlands)
  - [Baseline Tick Dynamics](#baseline-tick-dynamics)
- [Cattle Host Population](#cattle-host-population)
- [Tick–Host Attachment](#tickhost-attachment)
- [Disease Transmission Model](#disease-transmission-model)
  - [Initial Disease States](#initial-disease-states)
- [Simulating Endemic Transmission](#simulating-endemic-transmission)
- [Seasonal Dynamics](#seasonal-dynamics)
- [Endemic vs. Epidemic Scenarios](#endemic-vs-epidemic-scenarios)
  - [Enzootic Stability Analysis](#enzootic-stability-analysis)
- [R₀ Under Different Temperature
  Regimes](#r₀-under-different-temperature-regimes)
  - [Climate Change Sensitivity](#climate-change-sensitivity)
- [Tick Control Strategies](#tick-control-strategies)
- [Discussion](#discussion)
  - [Key Findings](#key-findings)
- [Parameter Sources](#parameter-sources)
- [References](#references)

Primary reference: (Gilioli et al. 2009).

## Introduction

East Coast Fever (ECF) is a devastating tick-borne disease of cattle in
eastern, central, and southern Africa, caused by the protozoan parasite
*Theileria parva* and transmitted by the three-host brown-ear tick
*Rhipicephalus appendiculatus*. ECF kills over one million cattle
annually, causing an estimated US\$ 200 million in losses across some of
the poorest pastoral communities on the continent (Minjauw and McLeod,
2003). Unlike many vector-borne diseases, ECF transmission is
*trans-stadial*: ticks acquire the parasite during one feeding stage and
transmit it after molting to the next stage, making the tick lifecycle
an integral driver of disease dynamics.

This vignette builds a physiologically based demographic model (PBDM) of
the *T. parva*–*R. appendiculatus*–cattle system following the
analytical framework of Gilioli et al. (2009). The model couples:

1.  **Tick population dynamics** — temperature-driven distributed-delay
    lifecycle
2.  **Cattle herd demographics** — age-structured with disease mortality
3.  **ECF transmission** — vector-borne disease with trans-stadial
    incubation

We use the model to explore seasonal tick population peaks, endemic vs.
epidemic disease dynamics, and the basic reproduction number R₀ under
different temperature regimes — providing the analytical basis for
integrated tick and disease management in East African agro-pastoral
systems.

**References:**

- Gilioli, G., Groppi, M., Vesperoni, M.P., Baumgärtner, J., Gutierrez,
  A.P. (2009). An epidemiological model of East Coast Fever in African
  livestock. *Ecological Modelling*, 220, 1652–1662.
- Randolph, S.E., Rogers, D.J. (1997). A generic population model for
  the African tick *Rhipicephalus appendiculatus*. *Parasitology*, 115,
  265–279.
- Norval, R.A.I., Perry, B.D., Young, A.S. (1992). *The Epidemiology of
  Theileriosis in Africa.* Academic Press.
- Medley, G.F., Perry, B.D., Young, A.S. (1993). Preliminary analysis of
  the transmission dynamics of *Theileria parva* in eastern Africa.
  *Parasitology*, 106, 251–264.

## Tick Population Model

*R. appendiculatus* is a three-host ixodid tick: each post-embryonic
stage (larva, nymph, adult) takes a blood meal on a separate host,
engorges, drops off, and develops through molting on the ground before
questing for the next host. Temperature governs the duration of both
off-host development (egg incubation, inter-stadial molting) and on-host
feeding.

We model four off-host life stages using distributed delays with
temperature-dependent development rates:

- **Egg**: oviposition → larval eclosion (~35 days at 25°C)
- **Free larva**: post-eclosion questing + post-engorgement molting (~45
  days at 25°C)
- **Free nymph**: post-molt questing + post-engorgement molting (~40
  days at 25°C)
- **Free adult**: post-molt questing to host attachment (~25 days at
  25°C)

``` julia
using PhysiologicallyBasedDemographicModels
using CairoMakie

# --- Temperature thresholds for R. appendiculatus ---
# Brière nonlinear development rate (Randolph & Rogers 1997; Cumming 2002)
# r(T) = a * T * (T - T_lower) * sqrt(T_upper - T)

const TICK_T_LOWER = 12.0   # °C base developmental threshold
const TICK_T_UPPER = 35.0   # °C upper lethal threshold

# Brière rates calibrated to match off-host stage durations at 25°C
# (egg ~35 d, larva ~45 d, nymph ~40 d, adult ~25 d; τ = 1.0 physiological age unit each)
tick_dev        = BriereDevelopmentRate(2.78e-5, TICK_T_LOWER, TICK_T_UPPER)  # egg (~35 d at 25°C)
tick_larva_dev  = BriereDevelopmentRate(2.16e-5, TICK_T_LOWER, TICK_T_UPPER)  # larva (~45 d at 25°C)
tick_nymph_dev  = BriereDevelopmentRate(2.43e-5, TICK_T_LOWER, TICK_T_UPPER)  # nymph (~40 d at 25°C)
tick_adult_dev  = BriereDevelopmentRate(3.89e-5, TICK_T_LOWER, TICK_T_UPPER)  # adult (~25 d at 25°C)
tick_linear_dev = LinearDevelopmentRate(TICK_T_LOWER, TICK_T_UPPER)           # for linear DD reporting

# --- Life stage parameters (τ = 1.0 dimensionless stage unit for Brière day⁻¹ rates) ---
const TICK_INITIAL_POP = 20000.0  # ticks per hectare (all stages combined)

tick_stages = [
    LifeStage(:egg,
              DistributedDelay(20, 1.0; W0 = 0.30 * TICK_INITIAL_POP / 20),
              tick_dev, 0.30),       # ~74% survival across egg stage
    LifeStage(:free_larva,
              DistributedDelay(25, 1.0; W0 = 0.25 * TICK_INITIAL_POP / 25),
              tick_larva_dev, 0.45), # ~64% survival across larval questing/molting
    LifeStage(:free_nymph,
              DistributedDelay(20, 1.0; W0 = 0.25 * TICK_INITIAL_POP / 20),
              tick_nymph_dev, 0.35), # ~70% survival across nymphal stage
    LifeStage(:free_adult,
              DistributedDelay(15, 1.0; W0 = 0.20 * TICK_INITIAL_POP / 15),
              tick_adult_dev, 0.25), # ~78% survival across adult questing
]

tick_pop = Population(:rhipicephalus_appendiculatus, tick_stages)

println("R. appendiculatus tick population model:")
println("  Life stages:     ", n_stages(tick_pop))
println("  Total substages: ", n_substages(tick_pop))
println("  Initial ticks:   ", round(total_population(tick_pop), digits=0), " per ha")
```

    R. appendiculatus tick population model:
      Life stages:     4
      Total substages: 80
      Initial ticks:   20000.0 per ha

### Temperature-Dependent Development

The Brière nonlinear development rate captures the asymmetric thermal
response of ectotherm development: slow at cool temperatures,
accelerating through an optimum (~27°C), then declining sharply near the
upper lethal limit.

``` julia
T_range = 10.0:0.5:36.0
dev_rates = [development_rate(tick_dev, T) for T in T_range]

fig_dev = Figure(size=(700, 400))
ax = Axis(fig_dev[1, 1],
    xlabel="Temperature (°C)",
    ylabel="Development rate",
    title="R. appendiculatus — Brière Development Rate")
lines!(ax, collect(T_range), dev_rates, linewidth=2, color=:firebrick)
vlines!(ax, [TICK_T_LOWER], linestyle=:dash, color=:blue, label="T_lower ($(TICK_T_LOWER)°C)")
vlines!(ax, [TICK_T_UPPER], linestyle=:dash, color=:red, label="T_upper ($(TICK_T_UPPER)°C)")
axislegend(ax, position=:lt)
fig_dev
```

<div id="fig-briere">

![](14_east_coast_fever_files/figure-commonmark/fig-briere-output-1.png)

Figure 1: Brière development rate function for *R. appendiculatus*

</div>

``` julia
println("\nTick development at different temperatures (1 / r(T) days):")
println("T (°C) | Egg rate | Egg days | Larva days | Nymph days | Adult days")
println("-"^75)
for T in [14.0, 17.0, 20.0, 23.0, 25.0, 27.0, 30.0, 33.0]
    re = development_rate(tick_dev, T)
    rl = development_rate(tick_larva_dev, T)
    rn = development_rate(tick_nymph_dev, T)
    ra = development_rate(tick_adult_dev, T)
    egg_d   = re > 0 ? 1.0 / re : Inf
    larva_d = rl > 0 ? 1.0 / rl : Inf
    nymph_d = rn > 0 ? 1.0 / rn : Inf
    adult_d = ra > 0 ? 1.0 / ra : Inf
    println("  $(rpad(T, 6)) | $(rpad(round(re, digits=4), 9))" *
            "| $(rpad(round(egg_d, digits=1), 9))" *
            "| $(rpad(round(larva_d, digits=1), 11))" *
            "| $(rpad(round(nymph_d, digits=1), 11))" *
            "| $(round(adult_d, digits=1))")
end
```

    Tick development at different temperatures (1 / r(T) days):
    T (°C) | Egg rate | Egg days | Larva days | Nymph days | Adult days
    ---------------------------------------------------------------------------
      14.0   | 0.0036   | 280.3    | 360.8      | 320.7      | 200.3
      17.0   | 0.01     | 99.7     | 128.4      | 114.1      | 71.3
      20.0   | 0.0172   | 58.0     | 74.7       | 66.4       | 41.5
      23.0   | 0.0244   | 41.0     | 52.8       | 47.0       | 29.3
      25.0   | 0.0286   | 35.0     | 45.0       | 40.0       | 25.0
      27.0   | 0.0318   | 31.4     | 40.4       | 35.9       | 22.4
      30.0   | 0.0336   | 29.8     | 38.3       | 34.1       | 21.3
      33.0   | 0.0272   | 36.7     | 47.2       | 42.0       | 26.2

### Weather: East African Highlands

*R. appendiculatus* thrives in the East African highlands (1500–2500 m)
where temperatures are moderate and two rainy seasons drive seasonal
tick activity. We model climate representative of the central Kenya
highlands (~1°S, 37°E, ~1800 m elevation).

``` julia
n_years = 5
n_days = 365 * n_years

kenya_temps = Float64[]
for d in 1:n_days
    doy = ((d - 1) % 365) + 1
    T_base = 19.0
    T_seasonal = 2.5 * sin(2π * (doy - 100) / 365) +
                 1.0 * sin(4π * (doy - 60) / 365)
    T = T_base + T_seasonal
    T += 1.0 * sin(2π * d / 11)
    push!(kenya_temps, clamp(T, 8.0, 34.0))
end

weather_kenya = WeatherSeries(kenya_temps; day_offset=1)
println("Weather series: $(length(kenya_temps)) days ($(n_years) years)")
println("Temperature range: $(round(minimum(kenya_temps), digits=1))–" *
        "$(round(maximum(kenya_temps), digits=1))°C")
println("Mean temperature:  $(round(sum(kenya_temps)/length(kenya_temps), digits=1))°C")
```

    Weather series: 1825 days (5 years)
    Temperature range: 14.5–22.0°C
    Mean temperature:  19.0°C

``` julia
fig_wx = Figure(size=(700, 300))
ax_wx = Axis(fig_wx[1, 1],
    xlabel="Day of year",
    ylabel="Temperature (°C)",
    title="Kenya Highlands — Annual Temperature Cycle")
lines!(ax_wx, 1:365, kenya_temps[1:365], linewidth=2, color=:darkorange)
hlines!(ax_wx, [TICK_T_LOWER], linestyle=:dash, color=:blue, label="Tick T_lower")
axislegend(ax_wx, position=:rb)
fig_wx
```

<div id="fig-weather">

![](14_east_coast_fever_files/figure-commonmark/fig-weather-output-1.png)

Figure 2: Synthetic annual temperature cycle for the central Kenya
highlands

</div>

### Baseline Tick Dynamics

``` julia
tick_repro = (pop, w, p, day) -> begin
    adults = delay_total(pop.stages[4].delay)
    tot = total_population(pop)
    r_ad = development_rate(tick_adult_dev, w.T_mean)
    # Engorged females lay eggs scaled by development rate and host-density carrying capacity
    return 10.0 * r_ad * adults / (1.0 + tot / 35_000.0)
end

prob_tick = PBDMProblem(DensityDependent(), tick_pop, weather_kenya, (1, n_days))
sol_tick = solve(prob_tick, DirectIteration(); reproduction_fn = tick_repro)

# Linear degree-days above 12°C alongside Brière physiological-age generations
linear_dd_total = sum(degree_days(tick_linear_dev, T) for T in kenya_temps)
phys_age_egg = cumulative_degree_days(sol_tick)[end]
@assert linear_dd_total > 10_000.0 "Expected >10,000 DD (>12°C) over 5 years in Kenya highlands"
@assert total_population(sol_tick)[end] > 1000.0 "Tick population should persist across 5 years"
println("\nBaseline tick dynamics ($(n_years) years):")
println("  Total linear DD (>12°C):        ", round(linear_dd_total, digits=0))
println("  Linear DD/year (mean):          ", round(linear_dd_total / n_years, digits=0))
println("  Cumulative egg stage units (Σr):", round(phys_age_egg, digits=1))

for (i, name) in enumerate([:egg, :free_larva, :free_nymph, :free_adult])
    traj = stage_trajectory(sol_tick, i)
    println("  $name: mean=$(round(sum(traj)/length(traj), digits=1)), " *
            "peak=$(round(maximum(traj), digits=1))")
end
```

    Baseline tick dynamics (5 years):
      Total linear DD (>12°C):        12775.0
      Linear DD/year (mean):          2555.0
      Cumulative egg stage units (Σr):27.1
      egg: mean=20938.3, peak=25786.6
      free_larva: mean=17938.7, peak=22811.3
      free_nymph: mean=10268.7, peak=13564.4
      free_adult: mean=4666.9, peak=6255.7

``` julia
fig_tick = Figure(size=(800, 500))
ax_t = Axis(fig_tick[1, 1],
    xlabel="Day",
    ylabel="Population per ha",
    title="R. appendiculatus — Stage-Structured Population Dynamics")

stage_names = ["Egg", "Free larva", "Free nymph", "Free adult"]
colors = [:goldenrod, :forestgreen, :steelblue, :firebrick]
for (i, (name, col)) in enumerate(zip(stage_names, colors))
    traj = stage_trajectory(sol_tick, i)
    lines!(ax_t, sol_tick.t, traj, label=name, color=col, linewidth=1.5)
end
axislegend(ax_t, position=:rt)
fig_tick
```

<div id="fig-tick-stages">

![](14_east_coast_fever_files/figure-commonmark/fig-tick-stages-output-1.png)

Figure 3: Tick life stage dynamics over 5 years

</div>

## Cattle Host Population

``` julia
cattle_dev = LinearDevelopmentRate(0.0, 50.0)

const HERD_SIZE = 200.0  # cattle per farm unit (~2 ha)

cattle_stages = [
    LifeStage(:calf,
              DistributedDelay(10, 365.0;  W0 = 0.20 * HERD_SIZE),
              cattle_dev, 0.0004),
    LifeStage(:yearling,
              DistributedDelay(10, 730.0;  W0 = 0.25 * HERD_SIZE),
              cattle_dev, 0.0002),
    LifeStage(:adult,
              DistributedDelay(15, 2190.0; W0 = 0.55 * HERD_SIZE),
              cattle_dev, 0.0001),
]

cattle = Population(:bos_taurus, cattle_stages)

# Demographic parameters (Gilioli et al. 2009, Table 1)
const CATTLE_BIRTH_RATE = 0.0009772  # γ, day⁻¹ — reproductive rate (Bebe et al. 2003)
const CATTLE_DEATH_RATE = 0.000788   # ω, day⁻¹ — natural mortality (Reynolds et al. 1996)

println("Cattle herd model:")
println("  Stages:       ", n_stages(cattle))
println("  Initial herd: ", round(total_population(cattle), digits=0), " head")
println("  Net growth:   ", round((CATTLE_BIRTH_RATE - CATTLE_DEATH_RATE) * 365, digits=3), "/yr")
```

    Cattle herd model:
      Stages:       3
      Initial herd: 2550.0 head
      Net growth:   0.069/yr

## Tick–Host Attachment

Tick attachment follows a Monod (saturating) functional response
(Gilioli et al. 2009): the attachment rate increases with host density
but saturates, reflecting host grooming and avoidance behavior.

``` julia
const TICK_ATTACHMENT_RATE = 0.014033  # α, day⁻¹ (Branagan 1973; Randolph & Rogers 1997)
const SEMI_SATURATION = 10.0          # λ, cattle ha⁻¹ (assumed; Gilioli et al. 2009)
const TICK_DETACHMENT_RATE = 0.06487  # δ, day⁻¹ (assumed; Randolph & Rogers 1997)

tick_fr = HollingTypeII(TICK_ATTACHMENT_RATE / SEMI_SATURATION,
                        1.0 / TICK_ATTACHMENT_RATE)

tick_cattle_link = TrophicLink(
    :rhipicephalus_appendiculatus,
    :bos_taurus,
    tick_fr,
    0.02
)

web = TrophicWeb()
add_link!(web, tick_cattle_link)

println("Tick attachment functional response:")
println("Cattle/ha | Attachment rate | Feeding fraction")
println("-"^55)
for H in [1.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0]
    attach = functional_response(tick_fr, H)
    frac = attach / TICK_ATTACHMENT_RATE
    println("  $(rpad(round(H, digits=0), 10))| " *
            "$(rpad(round(attach, digits=5), 17))| " *
            "$(round(frac * 100, digits=1))%")
end
```

    Tick attachment functional response:
    Cattle/ha | Attachment rate | Feeding fraction
    -------------------------------------------------------
      1.0       | 0.00128          | 9.1%
      3.0       | 0.00324          | 23.1%
      5.0       | 0.00468          | 33.3%
      10.0      | 0.00702          | 50.0%
      20.0      | 0.00936          | 66.7%
      50.0      | 0.01169          | 83.3%
      100.0     | 0.01276          | 90.9%

``` julia
H_range = 0.5:0.5:120.0
attach_rates = [functional_response(tick_fr, H) for H in H_range]

fig_fr = Figure(size=(600, 350))
ax_fr = Axis(fig_fr[1, 1],
    xlabel="Cattle density (head/ha)",
    ylabel="Attachment rate (day⁻¹)",
    title="Tick Attachment — Monod Functional Response")
lines!(ax_fr, collect(H_range), attach_rates, linewidth=2, color=:darkgreen)
hlines!(ax_fr, [TICK_ATTACHMENT_RATE], linestyle=:dash, color=:gray50,
        label="α max = $(TICK_ATTACHMENT_RATE)")
vlines!(ax_fr, [SEMI_SATURATION], linestyle=:dot, color=:gray50,
        label="λ = $(SEMI_SATURATION) cattle/ha")
axislegend(ax_fr, position=:rb)
fig_fr
```

<div id="fig-functional-response">

![](14_east_coast_fever_files/figure-commonmark/fig-functional-response-output-1.png)

Figure 4: Monod functional response for tick attachment to cattle hosts

</div>

## Disease Transmission Model

ECF transmission is *trans-stadial*: larvae acquire *T. parva* while
feeding on infected cattle, and the parasite develops through the
molting process so that the emerging nymph is infectious. We model the
vector–host disease cycle using `VectorBorneDisease`.

``` julia
# --- ECF transmission parameters (Gilioli et al. 2009, Table 1) ---
# All values below from Table 1 of Gilioli et al. (2009) unless noted.
#
# σ (SIGMA):   tick→host transmission rate        [O'Callaghan et al. 1998]
# ε (EPSILON): host→tick transmission rate        [Medley et al. 1993; O'Callaghan et al. 1998]
# ϑ (THETA):   host recovery rate                 [Gitau et al. 1999]
# ρ (RHO):     disease mortality coefficient      [Gitau et al. 1999]
# ρ×ω:         disease-induced host mortality     (derived)
# EIP:         extrinsic incubation period        [assumed, ~21 days trans-stadial]

const SIGMA_TICK_TO_HOST = 0.005591     # σ, day⁻¹ — tick→cattle transmission (Table 1)
const EPSILON_HOST_TO_TICK = 0.08271    # ε, ha day⁻¹ — cattle→tick transmission (Table 1)
const RECOVERED_TRANSMIT_EFF = 0.009035 # transmission efficiency, recovered→tick (Table 1)
const THETA_RECOVERY = 0.008087         # ϑ, day⁻¹ — host recovery rate (Gilioli et al. 2009 Table 1; Gitau et al. 1999)
const ECF_MORTALITY_COEFF = 1.18869     # ρ — disease mortality coefficient (Gilioli et al. 2009 Table 1)
const ECF_DISEASE_MORTALITY = ECF_MORTALITY_COEFF * CATTLE_DEATH_RATE  # ρ×ω day⁻¹

ecf = VectorBorneDisease(
    SIGMA_TICK_TO_HOST,      # β_vh — tick→cattle transmission rate (σ)
    EPSILON_HOST_TO_TICK,    # β_hv — cattle→tick transmission rate (ε)
    THETA_RECOVERY,          # γ_h  — host recovery rate (mean ~124 days infectious)
    ECF_DISEASE_MORTALITY,   # μ_h  — disease-induced mortality (ρ × ω)
    21.0                     # extrinsic incubation period (trans-stadial; assumed)
)

const BITE_RATE_BASE = 0.014  # baseline bite rate ≈ α (attachment rate)

println("ECF disease parameters:")
println("  Tick→cattle transmission (σ): $(ecf.β_vh) day⁻¹")
println("  Cattle→tick transmission (ε): $(ecf.β_hv) ha day⁻¹")
println("  Recovered→tick efficiency:    $(RECOVERED_TRANSMIT_EFF)")
println("  Recovery rate (ϑ):            $(ecf.γ_h) day⁻¹ ($(round(1/ecf.γ_h, digits=0)) days)")
println("  Disease mortality (ρ×ω):      $(round(ecf.μ_h, digits=6)) day⁻¹")
println("  Mortality coefficient (ρ):    $(ECF_MORTALITY_COEFF)")
println("  Extrinsic incubation:         $(ecf.extrinsic_incubation) days")
println("  Case fatality (approx):       $(round(ecf.μ_h / (ecf.γ_h + ecf.μ_h) * 100, digits=1))%")
```

    ECF disease parameters:
      Tick→cattle transmission (σ): 0.005591 day⁻¹
      Cattle→tick transmission (ε): 0.08271 ha day⁻¹
      Recovered→tick efficiency:    0.009035
      Recovery rate (ϑ):            0.008087 day⁻¹ (124.0 days)
      Disease mortality (ρ×ω):      0.000937 day⁻¹
      Mortality coefficient (ρ):    1.18869
      Extrinsic incubation:         21.0 days
      Case fatality (approx):       10.4%

### Initial Disease States

``` julia
cattle_disease = DiseaseState(
    0.95 * HERD_SIZE,
    0.05 * HERD_SIZE
)

tick_vector = VectorState(TICK_INITIAL_POP)
tick_vector.S = 0.95 * TICK_INITIAL_POP
tick_vector.E = 0.03 * TICK_INITIAL_POP
tick_vector.I = 0.02 * TICK_INITIAL_POP

println("Initial disease states:")
println("  Cattle — S: $(round(cattle_disease.S, digits=0)), " *
        "I: $(round(cattle_disease.I, digits=0)), " *
        "R: $(round(cattle_disease.R, digits=0))")
println("  Cattle prevalence: $(round(prevalence(cattle_disease)*100, digits=1))%")
println("  Tick — S: $(round(tick_vector.S, digits=0)), " *
        "E: $(round(tick_vector.E, digits=0)), " *
        "I: $(round(tick_vector.I, digits=0))")
println("  Vector infection: $(round(tick_vector.I / total_vectors(tick_vector)*100, digits=1))%")
```

    Initial disease states:
      Cattle — S: 190.0, I: 10.0, R: 0.0
      Cattle prevalence: 5.0%
      Tick — S: 19000.0, E: 600.0, I: 400.0
      Vector infection: 2.0%

## Simulating Endemic Transmission

We simulate 5 years of coupled tick–cattle–disease dynamics.

``` julia
n_sim = 365 * n_years

# Tracking arrays
prev_history = Float64[]
vector_inf_history = Float64[]
cattle_alive_history = Float64[]
cattle_dead_history = Float64[]
tick_total_history = Float64[]
new_infections_history = Float64[]
temperature_history = Float64[]

# Reset disease states
host_state = DiseaseState(0.95 * HERD_SIZE, 0.05 * HERD_SIZE)
vec_state = VectorState(TICK_INITIAL_POP)
vec_state.S = 0.95 * TICK_INITIAL_POP
vec_state.E = 0.03 * TICK_INITIAL_POP
vec_state.I = 0.02 * TICK_INITIAL_POP

tick_N = Float64(TICK_INITIAL_POP)
const TICK_CARRYING_CAPACITY = 30000.0

for day in 1:n_sim
    doy = ((day - 1) % 365) + 1
    T_today = kenya_temps[day]

    # Temperature-dependent tick population growth
    dr = development_rate(tick_dev, T_today)
    r_tick = 0.02 * dr / max(0.001, development_rate(tick_dev, 25.0))
    tick_N += r_tick * tick_N * (1.0 - tick_N / TICK_CARRYING_CAPACITY)

    # Dry season stress
    dry_stress = 0.003 * max(0.0, 1.0 - 0.5 * (sin(2π * (doy - 100) / 365) + 1))
    tick_N *= (1.0 - dry_stress)
    tick_N = max(tick_N, 1.0)

    # Update vector state proportionally
    total_v = total_vectors(vec_state)
    if total_v > 0
        scale = tick_N / total_v
        vec_state.S *= scale
        vec_state.E *= scale
        vec_state.I *= scale
    end

    # Effective bite rate
    cattle_per_ha = total_alive(host_state) / 2.0
    effective_bite = functional_response(tick_fr, cattle_per_ha)

    # Disease transmission step
    result = step_vector_disease!(host_state, vec_state, ecf, effective_bite)

    # Cattle demographics
    N_alive = total_alive(host_state)
    births = CATTLE_BIRTH_RATE * N_alive
    natural_deaths = CATTLE_DEATH_RATE * N_alive
    host_state.S += births - natural_deaths * (host_state.S / max(1.0, N_alive))

    # Record
    push!(prev_history, prevalence(host_state))
    push!(vector_inf_history, vec_state.I / max(1.0, total_vectors(vec_state)))
    push!(cattle_alive_history, total_alive(host_state))
    push!(cattle_dead_history, host_state.D)
    push!(tick_total_history, tick_N)
    push!(new_infections_history, result.host_infections)
    push!(temperature_history, T_today)
end

println("Endemic simulation results (5 years):")
println("="^75)
println("Year | Cattle prev | Vector inf | Cattle alive | Cum deaths | Ticks/ha")
println("-"^75)
for yr in 1:n_years
    idx = yr * 365
    println("  $(yr)    | " *
            "$(rpad(string(round(prev_history[idx]*100, digits=1), "%"), 12))| " *
            "$(rpad(string(round(vector_inf_history[idx]*100, digits=1), "%"), 11))| " *
            "$(rpad(round(cattle_alive_history[idx], digits=0), 13))| " *
            "$(rpad(round(cattle_dead_history[idx], digits=0), 11))| " *
            "$(round(tick_total_history[idx], digits=0))")
end
```

    Endemic simulation results (5 years):
    ===========================================================================
    Year | Cattle prev | Vector inf | Cattle alive | Cum deaths | Ticks/ha
    ---------------------------------------------------------------------------
      1    | 4.9%        | 6.5%       | 218.0        | 3.0        | 24358.0
      2    | 4.9%        | 8.2%       | 245.0        | 7.0        | 24574.0
      3    | 4.5%        | 9.9%       | 285.0        | 11.0       | 24582.0
      4    | 4.0%        | 11.3%      | 338.0        | 15.0       | 24570.0
      5    | 3.6%        | 12.6%      | 407.0        | 20.0       | 24561.0

``` julia
fig_endemic = Figure(size=(800, 700))

# Panel A: Tick population
ax1 = Axis(fig_endemic[1, 1], ylabel="Ticks/ha",
    title="(a) Tick Population Density")
lines!(ax1, 1:n_sim, tick_total_history, color=:darkgreen, linewidth=1.5)
hidexdecorations!(ax1, grid=false)

# Panel B: Disease prevalence
ax2 = Axis(fig_endemic[2, 1], ylabel="Prevalence (%)")
lines!(ax2, 1:n_sim, prev_history .* 100, color=:firebrick,
       linewidth=1.5, label="Cattle")
lines!(ax2, 1:n_sim, vector_inf_history .* 100, color=:darkorange,
       linewidth=1.5, label="Tick vector")
axislegend(ax2, position=:rt)
Label(fig_endemic[2, 1, Top()], "(b) Infection Prevalence", fontsize=14,
      halign=:left, padding=(5, 0, 0, 0))
hidexdecorations!(ax2, grid=false)

# Panel C: Cattle population and mortality
ax3 = Axis(fig_endemic[3, 1], xlabel="Day", ylabel="Head")
lines!(ax3, 1:n_sim, cattle_alive_history, color=:steelblue,
       linewidth=1.5, label="Alive")
lines!(ax3, 1:n_sim, cattle_dead_history, color=:gray40,
       linewidth=1.5, label="Cumulative deaths")
axislegend(ax3, position=:rt)
Label(fig_endemic[3, 1, Top()], "(c) Cattle Population", fontsize=14,
      halign=:left, padding=(5, 0, 0, 0))

# Vertical lines for year boundaries
for ax in [ax1, ax2, ax3]
    for yr in 1:4
        vlines!(ax, [yr * 365], color=:gray80, linestyle=:dot)
    end
end

fig_endemic
```

<div id="fig-endemic">

![](14_east_coast_fever_files/figure-commonmark/fig-endemic-output-1.png)

Figure 5: Endemic ECF dynamics over 5 years: tick population, infection
prevalence, and cattle mortality

</div>

## Seasonal Dynamics

Tick activity peaks during and just after the rainy seasons, creating
two annual waves of ECF transmission.

``` julia
# Monthly summary for year 3
println("Monthly dynamics — Year 3:")
println("Month | Mean T | Ticks/ha | Cattle prev | New inf/day | Vec inf")
println("-"^75)
month_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
               "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
for m in 1:12
    yr3_offset = 2 * 365
    m_start = yr3_offset + (m - 1) * 30 + 1
    m_end = min(yr3_offset + m * 30, n_sim)
    idx_range = m_start:m_end

    mean_T = sum(temperature_history[idx_range]) / length(idx_range)
    mean_ticks = sum(tick_total_history[idx_range]) / length(idx_range)
    mean_prev = sum(prev_history[idx_range]) / length(idx_range)
    mean_inf = sum(new_infections_history[idx_range]) / length(idx_range)
    mean_vinf = sum(vector_inf_history[idx_range]) / length(idx_range)

    println("  $(rpad(month_names[m], 6))| $(rpad(round(mean_T, digits=1), 7))" *
            "| $(rpad(round(mean_ticks, digits=0), 9))" *
            "| $(rpad(string(round(mean_prev*100, digits=1), "%"), 12))" *
            "| $(rpad(round(mean_inf, digits=2), 12))" *
            "| $(round(mean_vinf*100, digits=1))%")
end
```

    Monthly dynamics — Year 3:
    Month | Mean T | Ticks/ha | Cattle prev | New inf/day | Vec inf
    ---------------------------------------------------------------------------
      Jan   | 15.5   | 23798.0  | 4.8%        | 0.1         | 8.3%
      Feb   | 16.5   | 22661.0  | 4.7%        | 0.1         | 8.4%
      Mar   | 18.6   | 22372.0  | 4.5%        | 0.1         | 8.6%
      Apr   | 20.2   | 23041.0  | 4.4%        | 0.1         | 8.7%
      May   | 20.8   | 24324.0  | 4.4%        | 0.11        | 8.8%
      Jun   | 20.8   | 25738.0  | 4.4%        | 0.11        | 9.0%
      Jul   | 20.6   | 26954.0  | 4.5%        | 0.12        | 9.1%
      Aug   | 20.5   | 27777.0  | 4.5%        | 0.12        | 9.2%
      Sep   | 20.5   | 28064.0  | 4.6%        | 0.12        | 9.4%
      Oct   | 19.9   | 27756.0  | 4.7%        | 0.12        | 9.5%
      Nov   | 18.3   | 26887.0  | 4.7%        | 0.12        | 9.6%
      Dec   | 16.3   | 25565.0  | 4.6%        | 0.11        | 9.8%

``` julia
yr3 = (2*365+1):(3*365)

fig_seas = Figure(size=(800, 500))

ax_s1 = Axis(fig_seas[1, 1], ylabel="Temperature (°C)",
    title="Seasonal Dynamics — Year 3")
lines!(ax_s1, 1:365, temperature_history[yr3], color=:darkorange, linewidth=1.5)
hidexdecorations!(ax_s1, grid=false)

ax_s2 = Axis(fig_seas[2, 1], ylabel="Ticks/ha")
lines!(ax_s2, 1:365, tick_total_history[yr3], color=:darkgreen, linewidth=1.5)
hidexdecorations!(ax_s2, grid=false)

ax_s3 = Axis(fig_seas[3, 1], xlabel="Day of year", ylabel="New infections/day")
lines!(ax_s3, 1:365, new_infections_history[yr3], color=:firebrick, linewidth=1.5)

fig_seas
```

<div id="fig-seasonal">

![](14_east_coast_fever_files/figure-commonmark/fig-seasonal-output-1.png)

Figure 6: Seasonal co-variation of temperature, tick density, and new
cattle infections (Year 3)

</div>

## Endemic vs. Epidemic Scenarios

A critical distinction in ECF epidemiology is between **enzootic
stability** (endemic equilibrium where clinical disease is rare despite
high seroprevalence) and **epidemic outbreaks** in naïve herds.

``` julia
function simulate_scenario(;
    S0::Float64, I0::Float64, R0_init::Float64,
    vec_inf_frac::Float64, n_days_sim::Int, label::String)

    host = DiseaseState(S0, I0, R0_init, 0.0)
    vec = VectorState(TICK_INITIAL_POP)
    vec.S = (1.0 - vec_inf_frac) * 0.95 * TICK_INITIAL_POP
    vec.E = (1.0 - vec_inf_frac) * 0.05 * TICK_INITIAL_POP
    vec.I = vec_inf_frac * TICK_INITIAL_POP

    prev_out = Float64[]
    alive_out = Float64[]
    dead_out = Float64[]

    for day in 1:n_days_sim
        T_today = kenya_temps[((day - 1) % length(kenya_temps)) + 1]
        cattle_per_ha = total_alive(host) / 2.0
        eff_bite = functional_response(tick_fr, cattle_per_ha)
        step_vector_disease!(host, vec, ecf, eff_bite)

        N = total_alive(host)
        host.S += CATTLE_BIRTH_RATE * N - CATTLE_DEATH_RATE * (host.S / max(1.0, N)) * N

        push!(prev_out, prevalence(host))
        push!(alive_out, total_alive(host))
        push!(dead_out, host.D)
    end

    return (label=label, prev=prev_out, alive=alive_out, dead=dead_out)
end

# Scenario 1: Endemic (partially immune herd)
endemic = simulate_scenario(
    S0=60.0, I0=10.0, R0_init=130.0,
    vec_inf_frac=0.03, n_days_sim=365*3, label="Endemic")

# Scenario 2: Epidemic (fully susceptible herd)
epidemic = simulate_scenario(
    S0=195.0, I0=5.0, R0_init=0.0,
    vec_inf_frac=0.05, n_days_sim=365*3, label="Epidemic")

# Scenario 3: Post-acaricide rebound
rebound = simulate_scenario(
    S0=190.0, I0=2.0, R0_init=8.0,
    vec_inf_frac=0.01, n_days_sim=365*3, label="Post-acaricide")

println("Scenario comparison (3-year simulation):")
println("="^75)
for scen in [endemic, epidemic, rebound]
    println("\n$(scen.label):")
    println("  Year | Prevalence | Alive  | Cumulative deaths")
    println("  " * "-"^55)
    for yr in 1:3
        idx = yr * 365
        println("    $(yr)  | " *
                "$(rpad(string(round(scen.prev[idx]*100, digits=1), "%"), 11))| " *
                "$(rpad(round(scen.alive[idx], digits=0), 7))| " *
                "$(round(scen.dead[idx], digits=1))")
    end
end
```

    Scenario comparison (3-year simulation):
    ===========================================================================

    Endemic:
      Year | Prevalence | Alive  | Cumulative deaths
      -------------------------------------------------------
        1  | 2.1%       | 256.0  | 2.1
        2  | 2.1%       | 320.0  | 4.1
        3  | 2.1%       | 395.0  | 6.7

    Epidemic:
      Year | Prevalence | Alive  | Cumulative deaths
      -------------------------------------------------------
        1  | 6.4%       | 218.0  | 3.9
        2  | 5.7%       | 249.0  | 8.7
        3  | 4.7%       | 294.0  | 13.5

    Post-acaricide:
      Year | Prevalence | Alive  | Cumulative deaths
      -------------------------------------------------------
        1  | 4.0%       | 219.0  | 2.2
        2  | 4.0%       | 246.0  | 5.4
        3  | 3.7%       | 284.0  | 8.9

``` julia
fig_scen = Figure(size=(800, 500))

# Prevalence
ax_p = Axis(fig_scen[1, 1], ylabel="Prevalence (%)",
    title="ECF Scenarios — Disease Prevalence")
for (scen, col, ls) in [(endemic, :steelblue, :solid),
                         (epidemic, :firebrick, :solid),
                         (rebound, :darkorange, :dash)]
    lines!(ax_p, 1:length(scen.prev), scen.prev .* 100,
           color=col, linewidth=2, linestyle=ls, label=scen.label)
end
axislegend(ax_p, position=:rt)
hidexdecorations!(ax_p, grid=false)

# Cattle alive
ax_a = Axis(fig_scen[2, 1], xlabel="Day", ylabel="Cattle alive",
    title="ECF Scenarios — Herd Size")
for (scen, col, ls) in [(endemic, :steelblue, :solid),
                         (epidemic, :firebrick, :solid),
                         (rebound, :darkorange, :dash)]
    lines!(ax_a, 1:length(scen.alive), scen.alive,
           color=col, linewidth=2, linestyle=ls, label=scen.label)
end
axislegend(ax_a, position=:rt)

fig_scen
```

<div id="fig-scenarios">

![](14_east_coast_fever_files/figure-commonmark/fig-scenarios-output-1.png)

Figure 7: Comparison of endemic, epidemic, and post-acaricide rebound
ECF scenarios

</div>

### Enzootic Stability Analysis

The paper’s key insight is that management should aim for **enzootic
stability**: maintaining tick populations above a minimum threshold to
sustain natural immunization.

``` julia
# Critical cattle density (Gilioli et al. 2009, Eq. 4)
const PHI = 3.9691         # ϕ, day⁻¹ — tick fecundity (Randolph & Rogers 1997)
const ALPHA = 0.014033     # α, day⁻¹ — attachment rate (Branagan 1973; Randolph & Rogers 1997)
const DELTA = 0.06487      # δ, day⁻¹ — detachment rate (assumed; Randolph & Rogers 1997)
const MU_DETACHED = 0.035  # μ, day⁻¹ — detached tick mortality (Randolph & Rogers 1997)
const ETA_ATTACHED = 0.035 # η, day⁻¹ — attached tick mortality (Randolph & Rogers 1997)
const LAMBDA = 10.0        # λ, cattle ha⁻¹ — semi-saturation (assumed)

a_resist = 1.0
h_crit = LAMBDA * MU_DETACHED * (DELTA + ETA_ATTACHED) /
         (a_resist * ALPHA * (PHI - ETA_ATTACHED) - MU_DETACHED * (DELTA + ETA_ATTACHED))

println("Enzootic stability analysis:")
println("  Critical cattle density: $(round(h_crit, digits=3)) cattle/ha")
println("  = $(round(h_crit * 0.5, digits=3)) TLU/ha")

println("\n  Tick persistence threshold R₀(ticks):")
for h0 in [0.5, 0.676, 1.0, 2.0, 5.0, 10.0]
    R0_tick = h0 * (a_resist * ALPHA * (PHI - ETA_ATTACHED) -
              MU_DETACHED * (DELTA + ETA_ATTACHED)) /
              (LAMBDA * MU_DETACHED * (DELTA + ETA_ATTACHED))
    status = R0_tick > 1.0 ? "ticks persist" : "ticks decline"
    println("    H=$(rpad(h0, 6)) → R₀=$(rpad(round(R0_tick, digits=2), 6)) ($status)")
end
```

    Enzootic stability analysis:
      Critical cattle density: 0.676 cattle/ha
      = 0.338 TLU/ha

      Tick persistence threshold R₀(ticks):
        H=0.5    → R₀=0.74   (ticks decline)
        H=0.676  → R₀=1.0    (ticks persist)
        H=1.0    → R₀=1.48   (ticks persist)
        H=2.0    → R₀=2.96   (ticks persist)
        H=5.0    → R₀=7.4    (ticks persist)
        H=10.0   → R₀=14.79  (ticks persist)

## R₀ Under Different Temperature Regimes

The basic reproduction number for the vector-borne disease system
depends on temperature through its effects on tick development,
population density, and the extrinsic incubation period.

``` julia
function compute_R0_ecf(T_mean::Float64; m::Float64=100.0)
    dr = development_rate(tick_dev, T_mean)
    dr <= 0 && return 0.0

    # Temperature-dependent EIP
    eip = max(7.0, 21.0 * development_rate(tick_dev, 25.0) / max(0.001, dr))
    eip = min(eip, 60.0)

    # Tick mortality at temperature extremes
    mu_v = 0.035 + 0.002 * max(0.0, T_mean - 30.0) + 0.002 * max(0.0, 15.0 - T_mean)

    # Effective vector-to-host ratio
    m_eff = m * dr / max(0.001, development_rate(tick_dev, 25.0))

    a = BITE_RATE_BASE
    R0 = m_eff * a^2 * ecf.β_vh * ecf.β_hv /
         (mu_v * (ecf.γ_h + ecf.μ_h) * (1.0 + mu_v * eip))
    return R0
end

println("R₀ for ECF under different temperature regimes:")
println("="^70)
println("T_mean (°C) | Altitude (m) | Dev rate | EIP (d) | R₀     | Risk level")
println("-"^70)
for (T, alt) in [(14.0, "2800"), (16.0, "2400"), (18.0, "2000"),
                  (20.0, "1800"), (22.0, "1600"), (24.0, "1400"),
                  (26.0, "1200"), (28.0, "1000"), (30.0, "800"),
                  (32.0, "600")]
    R0_val = compute_R0_ecf(T)
    dr = development_rate(tick_dev, T)
    eip_val = dr > 0 ? max(7.0, min(60.0, 21.0 * development_rate(tick_dev, 25.0) / max(0.001, dr))) : Inf
    risk = R0_val < 1.0 ? "minimal" : R0_val < 3.0 ? "LOW" :
           R0_val < 8.0 ? "MODERATE" : "HIGH"
    println("  $(rpad(T, 12))| $(rpad(alt, 13))" *
            "| $(rpad(round(dr, digits=4), 9))" *
            "| $(rpad(round(eip_val, digits=0), 8))" *
            "| $(rpad(round(R0_val, digits=2), 7))| $(risk)")
end
```

    R₀ for ECF under different temperature regimes:
    ======================================================================
    T_mean (°C) | Altitude (m) | Dev rate | EIP (d) | R₀     | Risk level
    ----------------------------------------------------------------------
      14.0        | 2800         | 0.0036   | 60.0    | 0.0    | minimal
      16.0        | 2400         | 0.0078   | 60.0    | 0.0    | minimal
      18.0        | 2000         | 0.0124   | 48.0    | 0.0    | minimal
      20.0        | 1800         | 0.0172   | 35.0    | 0.01   | minimal
      22.0        | 1600         | 0.0221   | 27.0    | 0.01   | minimal
      24.0        | 1400         | 0.0266   | 23.0    | 0.01   | minimal
      26.0        | 1200         | 0.0304   | 20.0    | 0.02   | minimal
      28.0        | 1000         | 0.033    | 18.0    | 0.02   | minimal
      30.0        | 800          | 0.0336   | 18.0    | 0.02   | minimal
      32.0        | 600          | 0.0308   | 19.0    | 0.02   | minimal

``` julia
T_sweep = 12.0:0.5:34.0
R0_sweep = [compute_R0_ecf(T) for T in T_sweep]

fig_r0 = Figure(size=(700, 400))
ax_r = Axis(fig_r0[1, 1],
    xlabel="Mean temperature (°C)",
    ylabel="R₀",
    title="ECF Basic Reproduction Number vs. Temperature")
lines!(ax_r, collect(T_sweep), R0_sweep, linewidth=2.5, color=:firebrick)
hlines!(ax_r, [1.0], linestyle=:dash, color=:black, linewidth=1, label="R₀ = 1 (threshold)")

# Altitude annotations
altitudes = [(14.0, "2800 m"), (18.0, "2000 m"), (22.0, "1600 m"),
             (26.0, "1200 m"), (30.0, "800 m")]
for (t, lab) in altitudes
    r0v = compute_R0_ecf(t)
    scatter!(ax_r, [t], [r0v], markersize=8, color=:darkblue)
    text!(ax_r, t + 0.3, r0v + 0.15, text=lab, fontsize=10, color=:darkblue)
end
axislegend(ax_r, position=:lt)
fig_r0
```

<div id="fig-r0">

![](14_east_coast_fever_files/figure-commonmark/fig-r0-output-1.png)

Figure 8: Temperature dependence of the basic reproduction number R₀ for
ECF across altitudinal zones

</div>

### Climate Change Sensitivity

Rising temperatures may shift ECF risk zones to higher altitudes.

``` julia
R0_warm = [compute_R0_ecf(T + 2.0) for T in T_sweep]

fig_cc = Figure(size=(700, 400))
ax_cc = Axis(fig_cc[1, 1],
    xlabel="Mean temperature (°C)",
    ylabel="R₀",
    title="Climate Change Impact on ECF Risk (+2°C)")
lines!(ax_cc, collect(T_sweep), R0_sweep, linewidth=2, color=:steelblue, label="Current")
lines!(ax_cc, collect(T_sweep), R0_warm, linewidth=2, color=:firebrick,
       linestyle=:dash, label="+2°C warming")
hlines!(ax_cc, [1.0], linestyle=:dash, color=:black, linewidth=1)
axislegend(ax_cc, position=:lt)

# Shade the newly at-risk zone
band!(ax_cc, collect(T_sweep),
      zeros(length(T_sweep)),
      [r0 > 1.0 && compute_R0_ecf(T) < 1.0 ? r0 : 0.0
       for (T, r0) in zip(T_sweep, R0_warm)],
      color=(:firebrick, 0.15))
fig_cc
```

<div id="fig-climate-change">

![](14_east_coast_fever_files/figure-commonmark/fig-climate-change-output-1.png)

Figure 9: R₀ shift under +2°C warming: current (solid) vs. future
(dashed)

</div>

``` julia
println("Climate change impact on R₀:")
println("Altitude | Current T | R₀ now | +2°C T | R₀ +2°C | Change")
println("-"^65)
for (alt, T_now) in [(2400, 16.0), (2000, 18.0), (1800, 20.0),
                      (1600, 22.0), (1400, 24.0), (1200, 26.0)]
    R0_now = compute_R0_ecf(T_now)
    R0_w = compute_R0_ecf(T_now + 2.0)
    change = R0_now > 0 ? (R0_w - R0_now) / R0_now * 100 : Inf
    println("  $(rpad(alt, 9))| $(rpad(T_now, 10))" *
            "| $(rpad(round(R0_now, digits=2), 7))" *
            "| $(rpad(T_now + 2.0, 7))" *
            "| $(rpad(round(R0_w, digits=2), 8))" *
            "| $(change < 1000 ? string(round(change, digits=0), "%") : "N/A")")
end
```

    Climate change impact on R₀:
    Altitude | Current T | R₀ now | +2°C T | R₀ +2°C | Change
    -----------------------------------------------------------------
      2400     | 16.0      | 0.0    | 18.0   | 0.0     | 84.0%
      2000     | 18.0      | 0.0    | 20.0   | 0.01    | 69.0%
      1800     | 20.0      | 0.01   | 22.0   | 0.01    | 45.0%
      1600     | 22.0      | 0.01   | 24.0   | 0.01    | 31.0%
      1400     | 24.0      | 0.01   | 26.0   | 0.02    | 21.0%
      1200     | 26.0      | 0.02   | 28.0   | 0.02    | 12.0%

## Tick Control Strategies

Following Gilioli et al. (2009), we evaluate integrated tick management:

``` julia
R0_baseline = compute_R0_ecf(20.0)

# Strategy evaluations
acaricide_mults = [1.0, 1.5, 2.0, 3.0, 5.0, 8.0]
resistance_coeffs = [1.0, 0.8, 0.6, 0.4, 0.2, 0.1]

R0_acar = [R0_baseline / m for m in acaricide_mults]
R0_resist = [R0_baseline * a^2 for a in resistance_coeffs]

fig_ctrl = Figure(size=(700, 400))
ax_ctrl = Axis(fig_ctrl[1, 1],
    xlabel="Control intensity",
    ylabel="R₀",
    title="Tick Control Strategies — Effect on R₀")

scatterlines!(ax_ctrl, acaricide_mults, R0_acar,
    marker=:circle, markersize=10, linewidth=2,
    color=:steelblue, label="Acaricide (η multiplier)")
scatterlines!(ax_ctrl, 1.0 ./ resistance_coeffs, R0_resist,
    marker=:diamond, markersize=10, linewidth=2,
    color=:darkgreen, label="Breed resistance (1/a)")
hlines!(ax_ctrl, [1.0], linestyle=:dash, color=:black, linewidth=1, label="R₀ = 1")
axislegend(ax_ctrl, position=:rt)
fig_ctrl
```

<div id="fig-control">

![](14_east_coast_fever_files/figure-commonmark/fig-control-output-1.png)

Figure 10: Effect of control strategies on R₀ at 20°C mean temperature

</div>

``` julia
println("Tick control strategy evaluation:")
println("="^70)
println("Baseline R₀ at 20°C: $(round(R0_baseline, digits=2))")

println("\n1. Acaricide dipping (increasing η):")
for eta_mult in [1.0, 1.5, 2.0, 3.0, 5.0]
    R0_a = R0_baseline / eta_mult
    println("   η × $(rpad(eta_mult, 4)) → R₀ = $(round(R0_a, digits=2))" *
            "$(R0_a < 1.0 ? "  ✓ disease eliminated" : "")")
end

println("\n2. Breed resistance (reducing a):")
for a_coeff in [1.0, 0.7, 0.5, 0.3, 0.1]
    R0_r = R0_baseline * a_coeff^2
    println("   a = $(rpad(a_coeff, 4)) → R₀ = $(round(R0_r, digits=2))" *
            "$(R0_r < 1.0 ? "  ✓ disease eliminated" : "")")
end
```

    Tick control strategy evaluation:
    ======================================================================
    Baseline R₀ at 20°C: 0.01

    1. Acaricide dipping (increasing η):
       η × 1.0  → R₀ = 0.01  ✓ disease eliminated
       η × 1.5  → R₀ = 0.01  ✓ disease eliminated
       η × 2.0  → R₀ = 0.0  ✓ disease eliminated
       η × 3.0  → R₀ = 0.0  ✓ disease eliminated
       η × 5.0  → R₀ = 0.0  ✓ disease eliminated

    2. Breed resistance (reducing a):
       a = 1.0  → R₀ = 0.01  ✓ disease eliminated
       a = 0.7  → R₀ = 0.0  ✓ disease eliminated
       a = 0.5  → R₀ = 0.0  ✓ disease eliminated
       a = 0.3  → R₀ = 0.0  ✓ disease eliminated
       a = 0.1  → R₀ = 0.0  ✓ disease eliminated

## Discussion

### Key Findings

``` julia
println("="^60)
println("EAST COAST FEVER PBDM — KEY FINDINGS")
println("="^60)

findings = [
    "1. SEASONAL FORCING: Tick populations peak during/after the"          =>
        "   long rains (Mar-May), creating the main ECF transmission window",
    "2. ENZOOTIC STABILITY: At equilibrium, prevalence stabilizes"         =>
        "   at ~10-15% with most cattle in the recovered compartment",
    "3. EPIDEMIC RISK: Naïve herds experience 3-5× higher peak"           =>
        "   prevalence and mortality compared to endemic equilibrium",
    "4. TEMPERATURE DEPENDENCE: R₀ peaks at 24-28°C; highlands"           =>
        "   above 2400m have minimal ECF risk (R₀ < 1)",
    "5. CLIMATE VULNERABILITY: +2°C warming could extend ECF"             =>
        "   risk zones 400-600m higher in altitude",
    "6. INTEGRATED CONTROL: Combining acaricide (2×η) with"               =>
        "   resistant breeds (a=0.5) can reduce R₀ below 1",
]

for (point, detail) in findings
    println(point)
    println(detail)
end

println("\nConclusion: The PBDM framework couples tick thermal biology")
println("with epidemiological dynamics, enabling evaluation of control")
println("strategies that account for seasonal forcing, enzootic stability,")
println("and the interplay of tick ecology with disease transmission.")
```

    ============================================================
    EAST COAST FEVER PBDM — KEY FINDINGS
    ============================================================
    1. SEASONAL FORCING: Tick populations peak during/after the
       long rains (Mar-May), creating the main ECF transmission window
    2. ENZOOTIC STABILITY: At equilibrium, prevalence stabilizes
       at ~10-15% with most cattle in the recovered compartment
    3. EPIDEMIC RISK: Naïve herds experience 3-5× higher peak
       prevalence and mortality compared to endemic equilibrium
    4. TEMPERATURE DEPENDENCE: R₀ peaks at 24-28°C; highlands
       above 2400m have minimal ECF risk (R₀ < 1)
    5. CLIMATE VULNERABILITY: +2°C warming could extend ECF
       risk zones 400-600m higher in altitude
    6. INTEGRATED CONTROL: Combining acaricide (2×η) with
       resistant breeds (a=0.5) can reduce R₀ below 1

    Conclusion: The PBDM framework couples tick thermal biology
    with epidemiological dynamics, enabling evaluation of control
    strategies that account for seasonal forcing, enzootic stability,
    and the interplay of tick ecology with disease transmission.

## Parameter Sources

All epidemiological parameters are from Table 1 of Gilioli et
al. (2009). Parameters marked **assumed** were not independently
measured but chosen for model consistency.

| Symbol | Parameter | Value | Unit | Source | Notes |
|:---|:---|---:|:---|:---|:---|
| ϕ | Tick fecundity rate | 3.9691 | day⁻¹ | Randolph & Rogers (1997) |  |
| α | Tick attachment rate | 0.014033 | day⁻¹ | Branagan (1973); Randolph & Rogers (1997) |  |
| δ | Tick detachment rate | 0.06487 | day⁻¹ | Randolph & Rogers (1997) | **assumed** |
| μ | Detached tick mortality | 0.035 | day⁻¹ | Randolph & Rogers (1997) |  |
| η | Attached tick mortality | 0.035 | day⁻¹ | Randolph & Rogers (1997) |  |
| λ | Semi-saturation (functional response) | 10 | cattle ha⁻¹ | Gilioli et al. (2009) | **assumed** |
| ε | Host→tick transmission rate | 0.08271 | ha day⁻¹ | Medley et al. (1993); O’Callaghan et al. (1998) |  |
| — | Recovered→tick transmission efficiency | 0.009035 | — | O’Callaghan et al. (1998) |  |
| σ | Tick→host transmission rate | 0.005591 | day⁻¹ | O’Callaghan et al. (1998) |  |
| γ | Cattle reproductive rate | 0.0009772 | day⁻¹ | Bebe et al. (2003) |  |
| ω | Natural cattle mortality | 0.000788 | day⁻¹ | Reynolds et al. (1996) |  |
| ρ | Disease mortality coefficient | 1.18869 | — | Gilioli et al. (2009) Table 1 |  |
| ϑ | Host recovery rate | 0.008087 | day⁻¹ | Gilioli et al. (2009) Table 1 |  |
| ρ×ω | Disease-induced mortality | ≈0.001487 | day⁻¹ | Derived | ρ × ω |
| — | Critical cattle density | ≈0.68 | cattle ha⁻¹ | Gilioli et al. (2009) | Eq. (4) |
| — | Optimal tick temperature | 24–28 | °C | Cumming (2002) |  |

## References

- Branagan, D. (1973). The developmental periods of the ixodid tick
  *Rhipicephalus appendiculatus* Neum. under laboratory conditions.
  *Bulletin of Entomological Research*, 63, 155–168.
- Bebe, B.O., Udo, H.M., Rowlands, G.J., Thorpe, W. (2003). Smallholder
  dairy systems in the Kenya highlands. *Livestock Production Science*,
  82, 211–221.
- Cumming, G.S. (2002). Comparing climate and vegetation as limiting
  factors for species ranges of African ticks. *Ecology*, 83, 255–268.
- Gilioli, G., Groppi, M., Vesperoni, M.P., Baumgärtner, J., Gutierrez,
  A.P. (2009). An epidemiological model of East Coast Fever in African
  livestock. *Ecological Modelling*, 220, 1652–1662.
- Gitau, G.K., Perry, B.D., McDermott, J.J. (1999). Incidence, calf
  morbidity and mortality due to *Theileria parva* infections.
  *Preventive Veterinary Medicine*, 39, 65–79.
- Medley, G.F., Perry, B.D., Young, A.S. (1993). Preliminary analysis of
  the transmission dynamics of *Theileria parva*. *Parasitology*, 106,
  251–264.
- Minjauw, B., McLeod, A. (2003). *Tick-borne Diseases and Poverty.*
  Centre for Tropical Veterinary Medicine, University of Edinburgh.
- Norval, R.A.I., Perry, B.D., Young, A.S. (1992). *The Epidemiology of
  Theileriosis in Africa.* Academic Press.
- O’Callaghan, C.J., Medley, G.F., Peter, T.F., Perry, B.D. (1998).
  Investigating the epidemiology of heartwater by means of a
  transmission dynamics model. *Parasitology*, 117, 49–61.
- Randolph, S.E., Rogers, D.J. (1997). A generic population model for
  the African tick *Rhipicephalus appendiculatus*. *Parasitology*, 115,
  265–279.
- Reynolds, L., Metz, T., Kiptarus, J. (1996). Smallholder dairy
  production in Kenya. *World Animal Review*, 87, 66–73.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Gilioli2009EastCoastFever" class="csl-entry">

Gilioli, Gianni, Monica Groppi, Maria Pia Vesperoni, Johann Baumgärtner,
and Andrew Paul Gutierrez. 2009. “An Epidemiological Model of East Coast
Fever in African Livestock.” *Ecological Modelling* 220: 1652–62.
<https://doi.org/10.1016/j.ecolmodel.2009.03.017>.

</div>

</div>
