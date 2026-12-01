using EcologicalInterfaces
using Random: Xoshiro

@testset "EcologicalInterfaces adapter" begin
    @testset "Single-species PBDMProblem verbs" begin
        dev = LinearDevelopmentRate(10.0, 35.0)
        s1 = LifeStage(:larva, DistributedDelay(5, 100.0, [20.0, 20.0, 20.0, 20.0, 20.0]),
                       dev, 0.001)
        s2 = LifeStage(:adult, DistributedDelay(3, 150.0, [10.0, 10.0, 10.0]), dev, 0.002)
        pop = Population(:pest, [s1, s2])
        weather = WeatherSeries([DailyWeather(25.0) for _ in 1:60])
        prob = PBDMProblem(pop, weather, (1, 40))

        # simulate must not mutate prob.populations
        init_tot = total_population(prob.populations)
        sol_base = EcologicalInterfaces.simulate(prob; rng=Xoshiro(1))
        @test sol_base isa PBDMSolution
        @test total_population(prob.populations) ≈ init_tot

        o_base = EcologicalInterfaces.outcome(prob, sol_base)
        @test o_base == EcologicalInterfaces.outcome(sol_base)
        @test o_base.succeeded == 1.0
        @test isfinite(o_base.final_population)
        @test o_base.peak_population >= o_base.final_population
        @test o_base.cumulative_biomass > 0.0
        @test o_base.cumulative_degree_days > 0.0

        # with_parameters: mortality_scale and temperature_offset (non-mutating)
        prob_hi_mort = EcologicalInterfaces.with_parameters(prob, (mortality_scale=5.0,))
        @test prob.populations.stages[1].μ == 0.001
        @test prob_hi_mort.populations.stages[1].μ ≈ 0.005
        o_mort = EcologicalInterfaces.outcome(prob_hi_mort,
                                              EcologicalInterfaces.simulate(prob_hi_mort;
                                                                            rng=Xoshiro(1)))
        @test o_mort.final_population < o_base.final_population

        prob_warm = EcologicalInterfaces.with_parameters(prob, (temperature_offset=5.0,))
        o_warm = EcologicalInterfaces.outcome(prob_warm,
                                              EcologicalInterfaces.simulate(prob_warm;
                                                                            rng=Xoshiro(1)))
        @test o_warm.cumulative_degree_days > o_base.cumulative_degree_days

        # apply_action: no_intervention, nothing, callable, PesticideControl, HarvestControl, NamedTuple
        @test EcologicalInterfaces.apply_action(prob, no_intervention) === prob
        @test EcologicalInterfaces.apply_action(prob, nothing) === prob

        spray = PesticideControl(name=:spray, target=1, max_rate=0.2, efficacy=0.5,
                                 cost_weight=10.0)
        prob_spray = EcologicalInterfaces.apply_action(prob, spray)
        o_spray = EcologicalInterfaces.outcome(prob_spray,
                                               EcologicalInterfaces.simulate(prob_spray;
                                                                             rng=Xoshiro(1)))
        @test o_spray.final_population < o_base.final_population
        @test o_spray.cumulative_control_cost > 0.0

        harvest = HarvestControl(name=:harvest, target=1, max_rate=0.05,
                                 revenue_per_unit=2.0, cost_weight=1.0)
        prob_harv = EcologicalInterfaces.apply_action(prob, harvest)
        o_harv = EcologicalInterfaces.outcome(prob_harv,
                                              EcologicalInterfaces.simulate(prob_harv;
                                                                            rng=Xoshiro(1)))
        @test o_harv.cumulative_harvest > 0.0
        @test o_harv.cumulative_yield ≈ o_harv.cumulative_harvest
        @test o_harv.gross_revenue ≈ 2.0 * o_harv.cumulative_harvest
        @test o_harv.final_population < o_base.final_population

        # NamedTuple action (scheduled sprays + economic params for damage & NPV)
        prob_econ = EcologicalInterfaces.with_parameters(prob,
                                                         (damage_fn=ExponentialDamageFunction(0.01),
                                                          potential_yield=100.0,
                                                          revenue_fn=CropRevenue(5.0, :kg),
                                                          costs=InputCostBundle(seed=50.0,
                                                                                labor=25.0),
                                                          discount_rate=0.001))
        prob_sched = EcologicalInterfaces.apply_action(prob_econ,
                                                       (spray_days=[5, 15, 25],
                                                        efficacy=0.6, cost_weight=15.0))
        o_econ_base = EcologicalInterfaces.outcome(prob_econ,
                                                   EcologicalInterfaces.simulate(prob_econ;
                                                                                 rng=Xoshiro(1)))
        o_econ_sched = EcologicalInterfaces.outcome(prob_sched,
                                                    EcologicalInterfaces.simulate(prob_sched;
                                                                                  rng=Xoshiro(1)))
        @test haskey(o_econ_base, :cumulative_damage)
        @test haskey(o_econ_base, :cumulative_yield)
        @test haskey(o_econ_base, :net_profit)
        @test haskey(o_econ_base, :npv)
        @test o_econ_sched.final_population < o_econ_base.final_population
        @test o_econ_sched.cumulative_damage <= o_econ_base.cumulative_damage + 1e-9
        @test isfinite(o_econ_sched.npv)

        # Callable action
        prob_cb = EcologicalInterfaces.apply_action(prob,
                                                    p -> begin
                                                        remove_fraction!(p.populations, 0.5)
                                                        p
                                                    end)
        @test total_population(prob.populations) ≈ init_tot
        @test total_population(prob_cb.populations) ≈ 0.5 * init_tot
    end

    @testset "Coupled PopulationSystem PBDMProblem verbs" begin
        dev = LinearDevelopmentRate(10.0, 35.0)
        pest = Population(:pest,
                          [LifeStage(:adult, DistributedDelay(3, 120.0, [40.0, 30.0, 30.0]),
                                     dev, 0.001)])
        pred = Population(:predator,
                          [LifeStage(:adult, DistributedDelay(3, 120.0, [5.0, 5.0, 5.0]),
                                     dev, 0.001)])
        sys = PopulationSystem(:pest => PopulationComponent(pest),
                               :predator => PopulationComponent(pred))
        weather = WeatherSeries([DailyWeather(24.0) for _ in 1:40])
        cprob = PBDMProblem(sys, weather, (1, 30);
                            p=(pest_component=:pest,
                               damage_fn=LinearDamageFunction(0.5),
                               potential_yield=200.0,
                               price_per_unit=3.0,
                               fixed_cost=100.0,
                               discount_rate=0.002))

        sol0 = EcologicalInterfaces.simulate(cprob; rng=Xoshiro(2))
        @test sol0 isa CoupledPBDMSolution
        o0 = EcologicalInterfaces.outcome(cprob, sol0)
        @test haskey(o0, :final_pest) && haskey(o0, :final_predator)
        @test haskey(o0, :cumulative_damage) && haskey(o0, :npv)
        @test o0.n_events == 0.0

        # SprayEvent action
        ev = SprayEvent([:pest], [0.8], [5, 15])
        cprob_ev = EcologicalInterfaces.apply_action(cprob, ev)
        sol_ev = EcologicalInterfaces.simulate(cprob_ev; rng=Xoshiro(2))
        o_ev = EcologicalInterfaces.outcome(cprob_ev, sol_ev)
        @test o_ev.n_events == 2.0
        @test o_ev.final_pest < o0.final_pest

        # BiologicalReleaseControl action
        rel = BiologicalReleaseControl(name=:release, target=2, max_rate=2.0,
                                       cost_weight=1.0)
        cprob_rel = EcologicalInterfaces.apply_action(cprob, rel)
        o_rel = EcologicalInterfaces.outcome(cprob_rel,
                                             EcologicalInterfaces.simulate(cprob_rel;
                                                                           rng=Xoshiro(2)))
        @test o_rel.final_predator > o0.final_predator
        @test o_rel.cumulative_control_cost > 0.0

        # with_parameters on coupled problem (mortality_scale)
        cprob_m = EcologicalInterfaces.with_parameters(cprob, (mortality_scale=4.0,))
        o_m = EcologicalInterfaces.outcome(cprob_m,
                                           EcologicalInterfaces.simulate(cprob_m;
                                                                         rng=Xoshiro(2)))
        @test o_m.final_pest < o0.final_pest
        @test cprob.populations[:pest].population.stages[1].μ == 0.001
    end

    @testset "PBDMControlProblem verbs" begin
        plant = TrophicLevel(:plant;
                             demand_rate=0.5, intrinsic_rate=0.1, carrying_capacity=1000.0,
                             fr=FraserGilbertResponse(1.0),
                             resp=Q10Respiration(0.01, 2.0, 25.0))
        pest = TrophicLevel(:pest;
                            demand_rate=0.3,
                            fr=FraserGilbertResponse(0.8),
                            resp=Q10Respiration(0.02, 2.0, 25.0),
                            conversion_efficiency=0.4)
        spray = PesticideControl(name=:spray, target=2, max_rate=0.3,
                                 efficacy=0.8, cost_weight=10.0)
        harvest = HarvestControl(name=:harvest, target=1, max_rate=0.05,
                                 revenue_per_unit=2.0, cost_weight=5.0)
        obj_dmg = MinimizeDamage(damage_weights=[0.0, 1.0], control_cost_weight=1.0)
        cp = PBDMControlProblem(levels=[plant, pest], controls=[spray], objective=obj_dmg,
                                u0=[500.0, 50.0], tspan=(0.0, 30.0), dt=1.0, T_celsius=25.0)

        # no_intervention strips controls for baseline
        cp_none = EcologicalInterfaces.apply_action(cp, no_intervention)
        @test isempty(cp_none.controls)
        @test length(cp.controls) == 1

        sol_none = EcologicalInterfaces.simulate(cp_none; rng=Xoshiro(3))
        sol_spray = EcologicalInterfaces.simulate(cp; rng=Xoshiro(3))
        o_none = EcologicalInterfaces.outcome(cp_none, sol_none)
        o_spray = EcologicalInterfaces.outcome(cp, sol_spray)
        @test o_none.succeeded == 1.0 && o_spray.succeeded == 1.0
        @test o_spray.final_pest < o_none.final_pest
        @test o_spray.cumulative_damage < o_none.cumulative_damage
        @test o_spray.cumulative_control_cost > 0.0

        # with_parameters updates T_celsius and level parameters cleanly
        cp_warm = EcologicalInterfaces.with_parameters(cp,
                                                       (T_celsius=30.0,
                                                        intrinsic_rate=0.15))
        @test cp.T_celsius == 25.0 && cp_warm.T_celsius == 30.0
        @test cp_warm.levels[1].intrinsic_rate == 0.15

        # NamedTuple action overrides control rate by name
        cp_low = EcologicalInterfaces.apply_action(cp, (spray=0.05,))
        o_low = EcologicalInterfaces.outcome(cp_low,
                                             EcologicalInterfaces.simulate(cp_low;
                                                                           rng=Xoshiro(3)))
        @test o_spray.final_pest < o_low.final_pest < o_none.final_pest

        # MaximizeProfit + HarvestControl NPV
        obj_prof = MaximizeProfit(resource_level=1, price_per_unit=2.0,
                                  control_cost_weight=1.0, discount_rate=0.01)
        cp_prof = PBDMControlProblem(levels=[plant, pest],
                                     controls=AbstractManagementAction[],
                                     objective=obj_prof,
                                     u0=[500.0, 20.0], tspan=(0.0, 30.0), dt=1.0,
                                     T_celsius=25.0)
        cp_h = EcologicalInterfaces.apply_action(cp_prof, harvest)
        o_h = EcologicalInterfaces.outcome(cp_h,
                                           EcologicalInterfaces.simulate(cp_h;
                                                                         rng=Xoshiro(3)))
        @test o_h.cumulative_harvest > 0.0
        @test o_h.cumulative_revenue > 0.0
        @test o_h.npv ≈ o_h.objective_value
    end

    @testset "Shared EcologicalInterfaces verbs without export clashes" begin
        @test species_trajectory === EcologicalInterfaces.species_trajectory
        @test species_trajectory ===
              PhysiologicallyBasedDemographicModels.species_trajectory
        @test final_abundance === EcologicalInterfaces.final_abundance
        @test final_abundance === PhysiologicallyBasedDemographicModels.final_abundance

        t = [0.0, 1.0, 2.0]
        u = [10.0 12.0 15.0; 2.0 3.0 4.0; 1.0 1.5 2.0]
        sol = ContinuousPBDMSolution{Float64,Nothing}(t, u, [:plant, :pest],
                                                      Dict(:plant => 1:2, :pest => 3:3),
                                                      :Success, nothing)
        @test species_trajectory(sol, :plant) == [12.0, 15.0, 19.0]
        @test species_trajectory(sol, 2) == [1.0, 1.5, 2.0]
        @test final_abundance(sol, :plant) == 19.0
        @test final_abundance(sol, 2) == 2.0
        @test final_abundance(sol) == Dict(:plant => 19.0, :pest => 2.0)
    end
end
