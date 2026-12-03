# PerfectInformationFormulation (2026-12-03): a DARP formulation (here DARPVCCFormulation) with a station set per scenario. Checked against brute
# force: each scenario's best set over every k-subset of the candidates. Uses test_darp_formulation.jl's instance and
# helpers (darp_test_data, DARP_TEST_FORM, darp_test_problem, darp_cg, darp_subsets, darp_enumerated_lp): include it
# first.

@testset "PerfectInformationFormulation" begin
    data = darp_test_data()
    k = 4
    problem = darp_test_problem(data, k)
    form = PerfectInformationFormulation(DARP_TEST_FORM)
    cand = sort([data.array_idx_to_station_id[j] for j in StationSelection.candidate_station_indices(data)])
    S = length(data.scenarios)
    @test length(cand) == 8 && S == 3

    @testset "constructors and argument checks" begin
        f = PerfectInformationFormulation(DARPVCCFormulation(drive_time_weight=1.0, walk_cost_weight=0.01,
                                          rejection_penalty=1.0e4, n_vehicles=2, start_station_id=100,
                                          pickup_deadline_s=600.0))
        for name in fieldnames(DARPVCCFormulation)
            @test getfield(f.darp, name) == getfield(DARP_TEST_FORM, name)
        end
        @test_throws MethodError PerfectInformationFormulation(drive_time_weight=1.0, walk_cost_weight=0.01,
                                                               rejection_penalty=1.0e4, n_vehicles=2,
                                                               start_station_id=100, pickup_deadline_s=600.0)
        @test PerfectInformationFormulation(DARPFormulation(drive_time_weight=1.0, walk_cost_weight=0.01,
            rejection_penalty=1.0e4, n_vehicles=2, start_station_id=100, pickup_deadline_s=600.0)).darp isa DARPFormulation
        @test_throws ArgumentError StationSelection.build_model(problem, form, DirectMIPSolver())
        @test_throws ArgumentError restrict_scenarios(data, [S + 1])
        one = restrict_scenarios(data, [2])
        @test length(one.scenarios) == 1 && one.scenarios[1].label == data.scenarios[2].label
    end

    direct = run_opt(problem, form, DirectMIPSolver())

    @testset "Direct MIP: each scenario's value = its best set by brute force" begin
        @test direct isa PerfectInformationResult
        @test direct.termination_status == SOLVE_OPTIMAL
        best = zeros(S)
        for s in 1:S
            ps = direct.scenario_problems[s]
            @test length(ps.data.scenarios) == 1 && ps.data.scenarios[1].label == data.scenarios[s].label
            @test ps.k == k
            best[s] = minimum(darp_station_set_recourse(ps, DARP_TEST_FORM, DirectMIPSolver(), T).objective_value
                              for T in darp_subsets(cand, k))
            r = direct.scenario_results[s]
            @test isapprox(r.objective_value, best[s]; rtol=1e-9)
            ids = direct.station_ids[s]
            @test length(ids) == k && issubset(ids, cand)
            @test isapprox(darp_station_set_recourse(ps, DARP_TEST_FORM, DirectMIPSolver(), ids).objective_value, best[s];
                           rtol=1e-9)
            plan = darp_plan(r)
            @test verify_darp_plan(plan, ps, DARP_TEST_FORM, ids)
            @test darp_plan_objective(plan, ps, DARP_TEST_FORM) <= r.objective_value + 1e-6
        end
        @test isapprox(direct.objective_value, sum(best); rtol=1e-9)
        @test direct.lower_bound <= direct.objective_value + 1e-6
    end

    @testset "no single station set scores below it" begin
        joint = run_opt(problem, DARP_TEST_FORM, DirectMIPSolver())
        @test direct.objective_value <= joint.objective_value + 1e-6
        for T in darp_subsets(cand, k)
            @test direct.objective_value <= darp_station_set_recourse(problem, DARP_TEST_FORM, DirectMIPSolver(),
                                                                      T).objective_value + 1e-6
        end
        # one scenario: the same model as DARPVCCFormulation
        p1 = darp_test_problem(restrict_scenarios(data, [2]), k)
        @test isapprox(run_opt(p1, form, DirectMIPSolver()).objective_value,
                       run_opt(p1, DARP_TEST_FORM, DirectMIPSolver()).objective_value; rtol=1e-9)
    end

    @testset "more stations never cost more; k = every candidate = all stations open" begin
        z = Dict(kk => run_opt(darp_test_problem(data, kk), form, DirectMIPSolver()) for kk in (2, 8))
        @test z[8].objective_value <= direct.objective_value + 1e-6
        @test direct.objective_value <= z[2].objective_value + 1e-6
        @test all(ids -> ids == cand, z[8].station_ids)
        open_all = sum(darp_station_set_recourse(z[8].scenario_problems[s], DARP_TEST_FORM, DirectMIPSolver(),
                                                 cand).objective_value for s in 1:S)
        @test isapprox(z[8].objective_value, open_all; rtol=1e-9)
    end

    @testset "column generation: LP per scenario = enumerated LP; bound <= optimum <= plan" begin
        lp = run_opt(problem, form, darp_cg())                  # LP only: no sets, objective = bound = Σ LP
        @test lp.termination_status == SOLVE_OPTIMAL
        @test all(isnothing, lp.station_ids)
        @test isapprox(lp.objective_value, lp.lower_bound; rtol=1e-9)
        for s in 1:S
            @test isapprox(lp.scenario_results[s].objective_value, darp_enumerated_lp(lp.scenario_problems[s]); rtol=1e-7)
        end
        cg = run_opt(problem, form, darp_cg(recover=true))
        @test all(r -> r.metadata["cg_converged"], cg.scenario_results)
        @test isapprox(cg.lower_bound, lp.objective_value; rtol=1e-7)
        @test cg.lower_bound <= direct.objective_value + 1e-6
        @test cg.objective_value >= direct.objective_value - 1e-6
        for s in 1:S
            ids = cg.station_ids[s]
            @test length(ids) == k
            @test verify_darp_plan(darp_plan(cg.scenario_results[s]), cg.scenario_problems[s], DARP_TEST_FORM, ids)
        end
        plan = perfect_information_plan(cg)
        @test sort(unique(plan.riders.scenario)) == collect(1:S)
        @test nrow(plan.riders) == sum(nrow(sc.requests) for sc in data.scenarios)
        tab = perfect_information_scenario_table(cg)
        @test nrow(tab) == S && all(tab.lp_certified)
        @test isapprox(sum(tab.objective), cg.objective_value; rtol=1e-12)
        @test isapprox(sum(tab.lower_bound), cg.lower_bound; rtol=1e-12)
        @test all(ismissing, perfect_information_scenario_table(direct).lp_certified)
    end
end
