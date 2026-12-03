# DARPFormulation with `start_station_id = :any` (owner 2026-12-03): each vehicle begins every scenario at any station at
# no cost (its first leg drives nothing), as DARPVCC.jl's `start_station_id = :any`. Against brute force, as
# test_darp_formulation.jl, whose helpers (darp_test_data, darp_subsets, darp_test_problem, darp_cg, DARP_TEST_FORM) it
# uses: include that file first.
using Random

darp_free_form() = DARPFormulation(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4,
                                   n_vehicles=2, start_station_id=:any, pickup_deadline_s=600.0,
                                   pickup_stations=:any, dropoff_stations=:any)

"""The DirectMIP model of `problem` under `form`, relaxed to its LP, solved."""
function darp_form_lp(problem, form)
    b = StationSelection.build_model(problem, form, DirectMIPSolver())
    relax_integrality(b.model)
    set_silent(b.model)
    optimize!(b.model)
    @assert termination_status(b.model) == MOI.OPTIMAL
    return objective_value(b.model)
end

@testset "DARPFormulation, vehicles start anywhere" begin
    data = darp_test_data()
    k = 4
    problem = darp_test_problem(data, k)
    free = darp_free_form()
    @test darp_starts_anywhere(free) && !darp_starts_anywhere(DARP_TEST_FORM)
    mapping = create_darp_route_map(problem, free, data)
    @test mapping.start_station_idx == 0
    columns, stats = enumerate_darp_route_columns(problem, free, mapping; max_routes=10^7, time_limit_sec=600.0)
    @test !stats["enumeration_truncated"]

    @testset "columns: no first leg; the timing oracle accepts each" begin
        for c in columns
            ctx = StationSelection.DARPRouteContext(problem, free, mapping; scenario=c.scenario)
            st = [e.station_idx for e in c.events]
            times = Float64[]
            @test StationSelection._darp_schedule_earliest!(times, st, [e.rider for e in c.events],
                                                             [e.kind === :pickup for e in c.events],
                                                             mapping.riders[c.scenario], ctx;
                                                             is_travel=[e.kind === :travel for e in c.events])
            drive = sum((st[i] == st[i - 1] ? 0.0 : data.routing_costs[st[i - 1], st[i]] for i in 2:length(st)); init=0.0)
            @test c.drive_s ≈ drive atol = 1e-9
        end
    end

    @testset "pricer = enumeration under random duals (with linking duals)" begin
        rng = MersenneTwister(1203)
        for s in eachindex(mapping.riders), trial in 1:20
            nr = length(mapping.riders[s])
            cov = [rand(rng) < 0.15 ? 0.0 : 400.0 * rand(rng) for _ in 1:nr]
            μ = Dict{Tuple{Int, Int}, Float64}()
            for r in 1:nr, j in mapping.link_stations[s][r]
                rand(rng) < 0.4 && (μ[(r, j)] = -80.0 * rand(rng))
            end
            duals = DARPDuals(cov, μ, -60.0 * rand(rng))
            truth = minimum((darp_column_reduced_cost(c, duals) for c in columns if c.scenario == s); init=Inf)
            truth = min(truth, -duals.fleet)
            res = price_darp_routes(problem, free, mapping, s, duals)
            @test res.status === :optimal
            @test res.statistics["certificate_ok"]
            @test isapprox(res.reduced_cost_bound, truth; atol=1e-6)
            @test isapprox(res.reduced_cost, truth < -1e-9 ? truth : -duals.fleet; atol=1e-6)
            for c in res.columns
                @test any(e -> e.assignments == c.assignments && e.cost <= c.cost + 1e-6, columns)
            end
        end
    end

    @testset "column generation LP = enumerated LP; never above the start station's" begin
        lp = darp_form_lp(problem, free)
        res = run_opt(problem, free, darp_cg())
        @test res.metadata["cg_converged"]
        @test isapprox(res.objective_value, lp; rtol=1e-7)
        @test lp <= darp_form_lp(problem, DARP_TEST_FORM) + 1e-6
    end

    @testset "integer optimum = best fixed set; plans verify; never above the start station's" begin
        direct = run_opt(problem, free, DirectMIPSolver())
        @test direct.termination_status == SOLVE_OPTIMAL
        built = darp_selected_station_ids(direct)
        plan = darp_plan(direct)
        @test verify_darp_plan(plan, problem, free, built; objective_value=direct.objective_value)
        @test darp_plan_objective(plan, problem, free) ≈ direct.objective_value
        cand = [mapping.array_idx_to_station_id[j] for j in mapping.candidate_indices]
        best = Inf
        n_lower = 0
        for S in darp_subsets(cand, k)
            r = darp_station_set_recourse(problem, free, DirectMIPSolver(), S)
            r0 = darp_station_set_recourse(problem, DARP_TEST_FORM, DirectMIPSolver(), S)
            @test r.objective_value <= r0.objective_value + 1e-6
            r.objective_value < r0.objective_value - 1e-6 && (n_lower += 1)
            best = min(best, r.objective_value)
        end
        @test n_lower > 0
        @test isapprox(best, direct.objective_value; rtol=1e-9)
        cg = run_opt(problem, free, darp_cg(recover=true))
        @test cg.objective_value >= direct.objective_value - 1e-6
        cg_built = darp_selected_station_ids(cg)
        @test verify_darp_plan(darp_plan(cg), problem, free, cg_built)
        # the same plan with every vehicle from station 100 adds the first legs
        @test darp_plan_objective(plan, problem, DARP_TEST_FORM) >= darp_plan_objective(plan, problem, free) - 1e-9
    end

    @testset "argument checks" begin
        @test_throws ArgumentError DARPFormulation(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0,
                                                   n_vehicles=1, start_station_id=:nearest, pickup_deadline_s=600.0,
                                                   pickup_stations=:any, dropoff_stations=:any)
        @test PerfectInformationFormulation(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0,
                                            n_vehicles=1, start_station_id=:any, pickup_deadline_s=600.0,
                                            pickup_stations=:any, dropoff_stations=:any).darp.start_station_id === :any
    end
end
