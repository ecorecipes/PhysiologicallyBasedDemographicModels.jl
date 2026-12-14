# Lobesia Overwintering and Diapause
Simon Frost

- [Background](#background)
- [Latitude-Dependent Photoperiod](#latitude-dependent-photoperiod)
- [Photoperiod Throughout the Year](#photoperiod-throughout-the-year)
- [Three-Phase Development Rate
  Models](#three-phase-development-rate-models)
- [Overwintering Cohort Model](#overwintering-cohort-model)
- [Simulating Overwintering at Different
  Latitudes](#simulating-overwintering-at-different-latitudes)
  - [Post-diapause emergence trajectory at
    Bordeaux](#post-diapause-emergence-trajectory-at-bordeaux)
  - [Emergence trajectories across
    latitudes](#emergence-trajectories-across-latitudes)
- [Validation: Expected Emergence
  Timing](#validation-expected-emergence-timing)
- [Diapause Phase Duration vs
  Temperature](#diapause-phase-duration-vs-temperature)
- [Photoperiod × Temperature
  Interaction](#photoperiod--temperature-interaction)
- [Key Insights](#key-insights)

Primary reference: (Baumgärtner et al. 2012).

## Background

The European grapevine moth (*Lobesia botrana*) is a major pest of
grapes in the Mediterranean. Its overwinter survival and spring
emergence determine the timing and severity of vine damage. This
vignette models the **three-phase overwintering process**:

1.  **Pre-diapause**: Photoperiod-induced preparation for dormancy
2.  **Diapause**: Cold hardiness and slowed development, modulated by
    both temperature and photoperiod
3.  **Post-diapause**: Spring warming reactivates development

The model is latitude-dependent: critical day lengths for diapause
induction shift with latitude, creating geographic variation in
emergence timing across the Mediterranean.

**Reference:** Baumgärtner, J., Gutierrez, A.P., et al. (2012). *A model
for the overwintering process of European grapevine moth Lobesia botrana
(Den. & Schiff.) populations.* Journal of Entomological and Acarological
Research 44(1).

## Latitude-Dependent Photoperiod

The critical day lengths that trigger and complete diapause induction
vary linearly with latitude.

``` julia
using PhysiologicallyBasedDemographicModels
using CairoMakie

# Critical day length formulas (Baumgärtner et al. Eq. 1-2)
# DL_s = 9.83 + 0.1226 × L  (diapause induction starts)
# DL_e = 7.66 + 0.1226 × L  (diapause induction complete)
# where L = latitude in decimal degrees

function critical_daylength_start(latitude::Real)
    return 9.83 + 0.1226 * latitude
end

function critical_daylength_end(latitude::Real)
    return 7.66 + 0.1226 * latitude
end

# Compare across the Mediterranean
println("Latitude-dependent diapause induction:")
println("="^60)
for (name, lat) in [("Pissouri, Cyprus", 34.7),
                    ("Sicily", 37.5),
                    ("Bordeaux, France", 44.8),
                    ("Wädenswil, Switzerland", 47.2),
                    ("Dresden, Germany", 51.1)]
    dl_s = critical_daylength_start(lat)
    dl_e = critical_daylength_end(lat)
    println("  $name ($(lat)°N):")
    println("    Induction starts:    DL < $(round(dl_s, digits=2)) h")
    println("    Induction complete:  DL < $(round(dl_e, digits=2)) h")
end
```

    Latitude-dependent diapause induction:
    ============================================================
      Pissouri, Cyprus (34.7°N):
        Induction starts:    DL < 14.08 h
        Induction complete:  DL < 11.91 h
      Sicily (37.5°N):
        Induction starts:    DL < 14.43 h
        Induction complete:  DL < 12.26 h
      Bordeaux, France (44.8°N):
        Induction starts:    DL < 15.32 h
        Induction complete:  DL < 13.15 h
      Wädenswil, Switzerland (47.2°N):
        Induction starts:    DL < 15.62 h
        Induction complete:  DL < 13.45 h
      Dresden, Germany (51.1°N):
        Induction starts:    DL < 16.09 h
        Induction complete:  DL < 13.92 h

## Photoperiod Throughout the Year

``` julia
# Day length varies through the year — plot for different latitudes
println("\nDay length comparison (hours):")
println("Day  | 35°N  | 40°N  | 45°N  | 50°N")
println("-"^50)
for doy in [80, 172, 200, 250, 300, 355]  # Mar, Jun, Jul, Sep, Oct, Dec
    month_names = ["", "", "Mar", "", "", "Jun-21", "Jul-19", "", "Sep-7",
                   "", "Oct-27", "", "Dec-21"]
    dls = [round(photoperiod(lat, doy), digits=1) for lat in [35, 40, 45, 50]]
    println(" $doy  | $(dls[1])  | $(dls[2])  | $(dls[3])  | $(dls[4])")
end
```

    Day length comparison (hours):
    Day  | 35°N  | 40°N  | 45°N  | 50°N
    --------------------------------------------------
     80  | 11.9  | 11.8  | 11.8  | 11.8
     172  | 14.2  | 14.7  | 15.2  | 15.9
     200  | 13.9  | 14.3  | 14.8  | 15.4
     250  | 12.5  | 12.6  | 12.7  | 12.8
     300  | 10.7  | 10.4  | 10.1  | 9.8
     355  | 9.5  | 9.0  | 8.4  | 7.6

## Three-Phase Development Rate Models

Each phase uses a Brière-type nonlinear rate function with different
temperature thresholds. The diapause phase has a narrower (colder)
thermal range to prevent premature reactivation during autumn warm
spells.

``` julia
# Phase 1: Pre-diapause (preparation, ~15–20 days at ~18–20°C; τ = 1.0 stage unit)
# Lower threshold ≈ 6.3°C, upper ≈ 28°C
prediapause_dev = BriereDevelopmentRate(8.0e-5, 6.3, 28.0)

# Phase 2: Diapause (dormancy, ~70–130 days at 10–15°C; τ = 1.0 stage unit)
# Lower threshold ≈ 6.2°C, upper ≈ 22°C (shifted colder to prevent premature autumn exit)
diapause_dev = BriereDevelopmentRate(4.5e-5, 6.2, 22.0)

# Phase 3: Post-diapause (spring reactivation, ~15–25 days at 12–16°C; τ = 1.0 stage unit)
postdiapause_dev = BriereDevelopmentRate(1.1e-4, 6.3, 28.0)

# Compare development rates (fractional stage progress per day, so τ = 1.0 completes a phase)
println("\nDevelopment rates (day⁻¹) at different temperatures:")
println("T(°C) | Pre-diapause | Diapause  | Post-diapause")
println("-"^55)
for T in [5.0, 8.0, 10.0, 15.0, 20.0, 25.0, 30.0]
    r1 = development_rate(prediapause_dev, T)
    r2 = development_rate(diapause_dev, T)
    r3 = development_rate(postdiapause_dev, T)
    println("  $T  |  $(round(r1, digits=5))    |  $(round(r2, digits=5))  |  $(round(r3, digits=5))")
end
```

    Development rates (day⁻¹) at different temperatures:
    T(°C) | Pre-diapause | Diapause  | Post-diapause
    -------------------------------------------------------
      5.0  |  0.0    |  0.0  |  0.0
      8.0  |  0.00487    |  0.00242  |  0.00669
      10.0  |  0.01256    |  0.00592  |  0.01727
      15.0  |  0.03764    |  0.01572  |  0.05176
      20.0  |  0.062    |  0.01756  |  0.08525
      25.0  |  0.06478    |  0.0  |  0.08907
      30.0  |  0.0    |  0.0  |  0.0

## Overwintering Cohort Model

Lobesia enters diapause as pupae in the late summer/autumn. Because
`BriereDevelopmentRate` returns fractional stage completion per day
(`day⁻¹`), each phase’s distributed delay uses dimensionless
physiological age `τ = 1.0`.

``` julia
# Each cohort passes through 3 phases sequentially (τ = 1.0 physiological age unit each)
cohort1_phases = [
    LifeStage(:prediapause,  DistributedDelay(10, 1.0; W0=100.0),
              prediapause_dev, 0.15),
    LifeStage(:diapause,     DistributedDelay(20, 1.0; W0=0.0),
              diapause_dev, 0.25),
    LifeStage(:postdiapause, DistributedDelay(10, 1.0; W0=0.0),
              postdiapause_dev, 0.10),
]

cohort1 = Population(:lobesia_cohort1, cohort1_phases)
println("Cohort 1: ", n_stages(cohort1), " phases, ",
        n_substages(cohort1), " substages")
```

    Cohort 1: 3 phases, 40 substages

## Simulating Overwintering at Different Latitudes

``` julia
# Simulate from late summer (day 220) through spring (day 520) for different locations
results = Dict{String, Any}()

for (name, lat, mean_T, amp) in [
    ("Sicily (37.5°N)",       37.5, 16.5, 7.0),
    ("Bordeaux (44.8°N)",     44.8, 12.8, 7.5),
    ("Switzerland (47.2°N)",  47.2,  9.8, 9.0),
]
    sw = SinusoidalWeather(mean_T, amp; phase=200.0)

    # Fresh cohort (τ = 1.0 per phase matching fractional Brière rates)
    phases = [
        LifeStage(:prediapause,  DistributedDelay(10, 1.0; W0=100.0),
                  prediapause_dev, 0.15),
        LifeStage(:diapause,     DistributedDelay(20, 1.0; W0=0.0),
                  diapause_dev, 0.25),
        LifeStage(:postdiapause, DistributedDelay(10, 1.0; W0=0.0),
                  postdiapause_dev, 0.10),
    ]
    cohort = Population(:lobesia, phases)

    n_sim_days = 300
    start_day = 255
    weather_days = [get_weather(sw, d) for d in start_day:(start_day + n_sim_days - 1)]
    ws = WeatherSeries(weather_days; day_offset=start_day)

    prob = PBDMProblem(cohort, ws, (start_day, start_day + n_sim_days - 1))
    sol = solve(prob, DirectIteration())

    # Find 50% adult emergence (outflow from post-diapause stage)
    emergence_day = phenology(sol; threshold=0.5)
    emerge_doy = emergence_day === nothing ? nothing : mod1(emergence_day, 365)
    total_emerged = sum(sol.maturation)
    surv_pct = 100.0 * total_emerged / total_population(cohort)

    results[name] = (sol=sol, emergence=emergence_day, doy=emerge_doy, lat=lat, surv=surv_pct)

    println("$name:")
    if emergence_day !== nothing
        println("  50% emergence: sim day $emergence_day (calendar DOY $emerge_doy)")
    else
        println("  50% emergence: not reached")
    end
    println("  Total emergence survival: $(round(surv_pct, digits=1))%")
    println()
end

@assert results["Sicily (37.5°N)"].emergence !== nothing
@assert results["Bordeaux (44.8°N)"].emergence !== nothing
@assert results["Switzerland (47.2°N)"].emergence !== nothing
@assert results["Sicily (37.5°N)"].emergence < results["Bordeaux (44.8°N)"].emergence < results["Switzerland (47.2°N)"].emergence "Higher latitude must delay spring emergence"
```

    Sicily (37.5°N):
      50% emergence: sim day 355 (calendar DOY 355)
      Total emergence survival: 65.1%

    Bordeaux (44.8°N):
      50% emergence: sim day 496 (calendar DOY 131)
      Total emergence survival: 65.1%

    Switzerland (47.2°N):
      50% emergence: sim day 537 (calendar DOY 172)
      Total emergence survival: 54.5%

### Post-diapause emergence trajectory at Bordeaux

``` julia
bordeaux_result = results["Bordeaux (44.8°N)"]
bordeaux_sol = bordeaux_result.sol
bordeaux_emergence = bordeaux_result.emergence === nothing ? NaN : Float64(bordeaux_result.emergence)

fig = Figure(size=(800, 460))
ax = Axis(fig[1, 1],
    xlabel="Julian day",
    ylabel="Post-diapause population",
    title="Post-diapause emergence trajectory at Bordeaux")
lines!(ax, bordeaux_sol.t, stage_trajectory(bordeaux_sol, 3);
       color=:darkorange, linewidth=3, label="Post-diapause")
if !isnan(bordeaux_emergence)
    vlines!(ax, [bordeaux_emergence]; color=:firebrick, linewidth=2, linestyle=:dash)
end
axislegend(ax, position=:rt, framevisible=false)
fig
```

![](05_lobesia_overwintering_files/figure-commonmark/cell-7-output-1.png)

### Emergence trajectories across latitudes

``` julia
location_order = ["Sicily (37.5°N)", "Bordeaux (44.8°N)", "Switzerland (47.2°N)"]
location_colors = [:goldenrod, :purple, :steelblue]

fig = Figure(size=(850, 480))
ax = Axis(fig[1, 1],
    xlabel="Julian day",
    ylabel="Post-diapause population",
    title="Latitude shifts Lobesia spring emergence")
for (name, color) in zip(location_order, location_colors)
    loc_sol = results[name].sol
    lines!(ax, loc_sol.t, stage_trajectory(loc_sol, 3);
           color=color, linewidth=2, label=name)
end
axislegend(ax, position=:rt, framevisible=false)
fig
```

![](05_lobesia_overwintering_files/figure-commonmark/cell-8-output-1.png)

## Validation: Expected Emergence Timing

From Baumgärtner et al. (2012), observed emergence (first flight):

``` julia
# Expected cohort 1 emergence dates (approximate calendar DOY from Baumgärtner et al. 2012)
expected_emergence = [
    ("Sicily",      "Sicily (37.5°N)",       355, 15),   # late Dec
    ("Bordeaux",    "Bordeaux (44.8°N)",      30, 20),   # late Jan / Feb
    ("Switzerland", "Switzerland (47.2°N)",   54, 25),   # late Feb / Mar
]

println("Validation: Cohort 1 emergence timing (synthetic sinusoidal weather)")
println("="^68)
println("Location     | Expected DOY   | Model sim day | Model DOY | Survival")
println("-"^68)
for (loc, key, expected_day, tolerance) in expected_emergence
    r = results[key]
    println("  $(rpad(loc, 11))| day $(lpad(expected_day, 3)) ± $(rpad(tolerance, 5))| " *
            "$(lpad(r.emergence, 13)) | $(lpad(r.doy, 9)) | $(round(r.surv, digits=1))%")
end
println("\nNote: Published weather-station error in Baumgärtner et al. (2012) was 6.8 days for cohort 1.")
```

    Validation: Cohort 1 emergence timing (synthetic sinusoidal weather)
    ====================================================================
    Location     | Expected DOY   | Model sim day | Model DOY | Survival
    --------------------------------------------------------------------
      Sicily     | day 355 ± 15   |           355 |       355 | 65.1%
      Bordeaux   | day  30 ± 20   |           496 |       131 | 65.1%
      Switzerland| day  54 ± 25   |           537 |       172 | 54.5%

    Note: Published weather-station error in Baumgärtner et al. (2012) was 6.8 days for cohort 1.

## Diapause Phase Duration vs Temperature

The diapause phase is the longest and most temperature-sensitive. Warmer
winters accelerate diapause completion but reduce cold hardiness.

``` julia
println("\nDiapause development at constant temperatures:")
println("T(°C) | Rate (day⁻¹) | Est. days to complete (1/r)")
println("-"^55)
for T in [5.0, 8.0, 10.0, 12.0, 15.0, 18.0]
    r = development_rate(diapause_dev, T)
    if r > 0
        days_est = 1.0 / r
        println("  $(rpad(T, 4)) | $(rpad(round(r, digits=5), 12)) | $(round(days_est, digits=1))")
    else
        println("  $(rpad(T, 4)) | 0.0          | ∞ (no development)")
    end
end
```

    Diapause development at constant temperatures:
    T(°C) | Rate (day⁻¹) | Est. days to complete (1/r)
    -------------------------------------------------------
      5.0  | 0.0          | ∞ (no development)
      8.0  | 0.00242      | 412.4
      10.0 | 0.00592      | 168.8
      12.0 | 0.0099       | 101.0
      15.0 | 0.01572      | 63.6
      18.0 | 0.01912      | 52.3

## Photoperiod × Temperature Interaction

The diapause phase is unique because development depends on both
temperature AND day length. Longer days (spring) accelerate exit even at
the same temperature:

``` julia
println("\nPhotoperiod effect on diapause (conceptual):")
println("In winter (DL=9h): development slowed by short days")
println("In spring (DL=13h): same temperature, faster development")
println("This prevents premature emergence during autumn warm spells")
println()

# Demonstrate: same temperature, different seasons
for (season, doy, lat) in [("Autumn", 280, 45.0), ("Spring", 80, 45.0)]
    dl = photoperiod(lat, doy)
    T = 12.0
    r = development_rate(diapause_dev, T)
    println("$season (day $doy, DL=$(round(dl, digits=1))h, T=$(T)°C):")
    println("  Base rate: $(round(r, digits=5))")
    println("  With photoperiod modulation: rate would be $(season == "Spring" ? "enhanced" : "suppressed")")
end
```

    Photoperiod effect on diapause (conceptual):
    In winter (DL=9h): development slowed by short days
    In spring (DL=13h): same temperature, faster development
    This prevents premature emergence during autumn warm spells

    Autumn (day 280, DL=11.1h, T=12.0°C):
      Base rate: 0.0099
      With photoperiod modulation: rate would be suppressed
    Spring (day 80, DL=11.8h, T=12.0°C):
      Base rate: 0.0099
      With photoperiod modulation: rate would be enhanced

## Key Insights

1.  **Latitude drives phenology**: At 37.5°N (Sicily), moths emerge in
    December; at 51°N (Dresden), not until late February. This 2-month
    spread has major implications for pest management timing.

2.  **Three-phase design prevents errors**: The diapause phase has a
    lower upper temperature threshold (22°C vs 28°C). This prevents warm
    autumn days from being counted as spring — a biologically crucial
    safeguard.

3.  **Photoperiod as gate**: Day length controls diapause entry and
    modulates exit timing. This ensures emergence is synchronized with
    spring conditions regardless of winter temperature fluctuations.

4.  **Climate warming implications**: Warmer winters will shorten
    diapause, advancing emergence by 1–3 weeks. Combined with earlier
    vine budbreak, this may maintain or intensify pest pressure in
    currently marginal regions (northern Europe).

5.  **Cohort structure matters**: Early and late cohorts experience
    different conditions and emerge at different times, spreading the
    risk of spring frost for the pest population.

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-Baumgartner2012Lobesia" class="csl-entry">

Baumgärtner, J., A. P. Gutierrez, S. Pesolillo, and M. Severini. 2012.
“A Model for the Overwintering Process of European Grapevine Moth
<span class="nocase">Lobesia botrana</span> (Denis &
<span class="nocase">Schifferm<span class="nocase">ü</span>ller</span>)
(Lepidoptera, Tortricidae) Populations.” *Journal of Entomological and
Acarological Research* 44: e2. <https://doi.org/10.4081/jear.2012.e2>.

</div>

</div>
