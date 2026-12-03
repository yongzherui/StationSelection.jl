# DARPVCCFormulation (2026-12-01; named DARPFormulation until 2026-12-03): station location with the offline DARP as
# second stage, priced by the door-to-door-only label ported from DARPVCC.jl. Every check is against brute force: the
# exhaustive route enumeration and, for the integer optimum, every station set of size k.
using Random

"""All `k`-subsets of `xs` (the lab's selection env has no Combinatorics)."""
darp_subsets(xs, k) = k == 0 ? [eltype(xs)[]] : length(xs) < k ? Vector{eltype(xs)}[] :
    vcat([vcat([xs[1]], s) for s in darp_subsets(xs[2:end], k - 1)], darp_subsets(xs[2:end], k))

"""
A tiny instance: a 2 x 4 grid of candidate stations 300 m apart (walking 214 s to a neighbour, within the 300 s
limit; 303 s diagonally, not), a depot station 100 off the grid that is NOT a candidate, drive at 5 m/s on the
Manhattan metric (60 s per edge, shortest paths), `n_scen` 10-minute scenarios of `n_riders` requests each.
"""
function darp_test_data(; n_scen::Int=3, n_riders::Int=3, seed::Int=7)
    rng = MersenneTwister(seed)
    xy = Dict{Int, Tuple{Float64, Float64}}()
    for i in 1:2, j in 1:4
        xy[10 * i + j] = (300.0 * (j - 1), 300.0 * (i - 1))
    end
    xy[100] = (-450.0, 150.0)
    ids = sort(collect(keys(xy)))
    stations = DataFrame(id=ids, lon=[113.0 + xy[s][1] / 1e5 for s in ids], lat=[27.8 + xy[s][2] / 1e5 for s in ids],
                         candidate=[s != 100 for s in ids])
    walk = Dict{Tuple{Int, Int}, Float64}()
    drive = Dict{Tuple{Int, Int}, Float64}()
    for a in ids, b in ids
        dx, dy = xy[a][1] - xy[b][1], xy[a][2] - xy[b][2]
        walk[(a, b)] = sqrt(dx^2 + dy^2) / 1.4
        drive[(a, b)] = (abs(dx) + abs(dy)) / 5.0
    end
    grid = [s for s in ids if s != 100]
    t0 = DateTime(2025, 1, 6, 8, 0, 0)
    reqs = DataFrame(id=Int[], origin_station_id=Int[], destination_station_id=Int[], request_time=DateTime[], pax=Int[])
    scenarios = Tuple{String, String}[]
    rid = 0
    for s in 1:n_scen
        start = t0 + Minute(10 * (s - 1))
        push!(scenarios, (Dates.format(start, "yyyy-mm-dd HH:MM:SS"),
                          Dates.format(start + Second(599), "yyyy-mm-dd HH:MM:SS")))
        for _ in 1:n_riders
            o = rand(rng, grid)
            d = rand(rng, setdiff(grid, [o]))
            rid += 1
            push!(reqs, (rid, o, d, start + Second(rand(rng, 0:240)), rand(rng, 1:2)))
        end
    end
    return create_station_selection_data(stations, reqs, walk; routing_costs=drive, scenarios=scenarios)
end

const DARP_TEST_FORM = DARPVCCFormulation(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4,
                                       n_vehicles=2, start_station_id=100, pickup_deadline_s=600.0)
darp_test_problem(data, k) = StationSelectionProblem(data, k; walking_limit_s=300.0, door_to_door_limit_ratio=2.0)
darp_cg(; recover=false, kw...) = CGSolver(; recover_integer_solution=recover, pricing_time_limit_sec=60.0,
                                           certifying_pricing_time_limit_sec=600.0, kw...)

"""The DirectMIP model of `problem`, relaxed to its LP, solved: the LP optimum over the full enumerated universe."""
function darp_enumerated_lp(problem)
    b = StationSelection.build_model(problem, DARP_TEST_FORM, DirectMIPSolver())
    relax_integrality(b.model)
    set_silent(b.model)
    optimize!(b.model)
    @assert termination_status(b.model) == MOI.OPTIMAL
    return objective_value(b.model)
end

@testset "DARPVCCFormulation" begin
    data = darp_test_data()
    k = 4
    problem = darp_test_problem(data, k)
    mapping = create_darp_route_map(problem, DARP_TEST_FORM, data)
    columns, stats = enumerate_darp_route_columns(problem, DARP_TEST_FORM, mapping; max_routes=10^7, time_limit_sec=600.0)

    @testset "map: candidates, depot, release times, linking keys" begin
        @test length(mapping.candidate_indices) == 8
        @test !(mapping.start_station_idx in mapping.candidate_indices)
        @test all(r.release_s >= 0 && r.release_s <= 240 for rs in mapping.riders for r in rs)
        @test all(all(j in mapping.candidate_indices for j in vcat(r.access, r.egress)) for rs in mapping.riders for r in rs)
        @test !stats["enumeration_truncated"]
        @test length(columns) > 0
        # every enumerated column passes the timing oracle on its own events and costs what its parts say
        for c in columns
            ctx = StationSelection.DARPRouteContext(problem, DARP_TEST_FORM, mapping; scenario=c.scenario)
            t = Float64[]
            @test StationSelection._darp_schedule_earliest!(t, [e.station_idx for e in c.events], [e.rider for e in c.events],
                [e.kind === :pickup for e in c.events], mapping.riders[c.scenario], ctx)
            @test c.cost ≈ c.drive_s + 0.01 * c.walk_s
        end
    end

    @testset "(A3): no station is both a pickup and a drop-off station of one rider" begin
        # the map: a station within the walking limit of both ends is a pickup station iff walk(o, j) <= walk(j, d)
        W = data.walking_costs
        n_both = 0
        for rs in mapping.riders, r in rs
            @test isempty(intersect(r.access, r.egress))
            for j in mapping.candidate_indices
                from_o = W[r.origin_idx, j] <= 300.0
                to_d = W[j, r.dest_idx] <= 300.0
                pick = from_o && (!to_d || W[r.origin_idx, j] <= W[j, r.dest_idx])
                n_both += from_o && to_d
                @test (j in r.access) == pick
                @test (j in r.egress) == (to_d && !pick)
            end
        end
        @test n_both > 0
        # the door-to-door label refuses a rider with a station on both lists: a rider whose destination is a grid
        # neighbour of its origin (so a drop-off station with another drop-off station next to it) gets its destination
        # on its pickup list too; door-to-door ratio 40, so that its pairs meet their deadlines
        d40 = darp_test_data(; n_scen=1, n_riders=20)
        p40 = StationSelectionProblem(d40, k; walking_limit_s=300.0, door_to_door_limit_ratio=40.0)
        m40 = create_darp_route_map(p40, DARP_TEST_FORM, d40)
        rs = m40.riders[1]
        r = findfirst(q -> d40.walking_costs[q.origin_idx, q.dest_idx] <= 300.0, rs)
        @test r !== nothing
        x = rs[r]
        @test x.dest_idx in x.egress && length(x.egress) >= 2
        rs[r] = DARPRider(x.row, x.request_id, x.origin_idx, x.dest_idx, x.pax, x.release_s, x.direct_drive_time_s,
                          sort(vcat(x.access, [x.dest_idx])), x.egress, x.latest_board_s, x.latest_arrival_s)
        err = try
            price_darp_routes(p40, DARP_TEST_FORM, m40, 1, DARPDuals(fill(1.0e4, length(rs))))
            nothing
        catch e
            e
        end
        @test err isa ArgumentError && occursin("(A3)", err.msg)
    end

    @testset "pricer = enumeration under random duals (with linking duals)" begin
        rng = MersenneTwister(11)
        for s in eachindex(mapping.riders), trial in 1:25
            nr = length(mapping.riders[s])
            cov = [rand(rng) < 0.15 ? 0.0 : 400.0 * rand(rng) for _ in 1:nr]
            μ = Dict{Tuple{Int, Int}, Float64}()
            for r in 1:nr, j in mapping.link_stations[s][r]
                rand(rng) < 0.4 && (μ[(r, j)] = -80.0 * rand(rng))
            end
            duals = DARPDuals(cov, μ, -60.0 * rand(rng))
            truth = minimum((darp_column_reduced_cost(c, duals) for c in columns if c.scenario == s); init=Inf)
            truth = min(truth, -duals.fleet)
            res = price_darp_routes(problem, DARP_TEST_FORM, mapping, s, duals)
            @test res.status === :optimal
            @test res.statistics["certificate_ok"]
            # only improving columns are harvested: with a non-negative minimum the best route reported is the empty one
            # (-fleet dual); the bound is the exact minimum either way
            @test isapprox(res.reduced_cost, truth < -1e-9 ? truth : -duals.fleet; atol=1e-6)
            @test (truth < -1e-9) == !isempty(res.columns)
            @test isapprox(res.reduced_cost_bound, truth; atol=1e-6)
            for c in res.columns              # every returned column is a real one, with its reduced cost
                @test darp_column_reduced_cost(c, duals) >= truth - 1e-6
                @test any(e -> e.assignments == c.assignments && e.cost <= c.cost + 1e-6, columns)
            end
            beam = price_darp_routes(problem, DARP_TEST_FORM, mapping, s, duals;
                                     settings=StationSelection.DARPPricingSettings(beam_width=4))
            @test beam.reduced_cost >= truth - 1e-6
            # conventional dominance (the A/B option): the same exact minimum
            conv = price_darp_routes(problem, DARP_TEST_FORM, mapping, s, duals;
                                     settings=StationSelection.DARPPricingSettings(compensated_dominance=false))
            @test conv.status === :optimal
            @test conv.statistics["dominance"] == "conventional"
            @test res.statistics["dominance"] == "capped"
            @test isapprox(conv.reduced_cost_bound, truth; atol=1e-6)
            @test isapprox(conv.reduced_cost, res.reduced_cost; atol=1e-6)
        end
    end

    @testset "conventional dominance: item by item; every pair it accepts the capped test accepts" begin
        nr1 = length(mapping.riders[1])
        duals1 = DARPDuals(fill(100.0, nr1))
        dd1 = StationSelection._door_to_door_data(
            StationSelection._darp_pricing_data(problem, DARP_TEST_FORM, mapping, 1, duals1), duals1)
        # dominance reads a label's riders through two tables of the instance, the walking cost of each option and the
        # prize of each pair: an instance whose tables hold the values the labels below need
        walks = [10.0, 20.0, 40.0]
        prizes = Float64[]
        dd = StationSelection.DoorToDoorData(dd1.base, dd1.reach, dd1.dual, walks, dd1.options_of, dd1.drop_vertex,
            dd1.drop_deadline, dd1.drop_cost, dd1.drops_here, dd1.pick_late, Int[], Int[], prizes, dd1.horizon)
        prize_id(ρ) = ρ == 0.0 ? 0 : (push!(prizes, ρ); length(prizes))
        # a label at arrival T with cost g and per rider: prize of the best completed pair a, walking cost of the best
        # pickup α1 (Inf: none), ρ̂ G and ρ̂^B R
        walk_id(σ) = isfinite(σ) ? findfirst(==(σ), walks) : 0
        lab(T, g, a, α1, G, R) = StationSelection.DoorLabel(1, 0.0, T, g, 0.0,
            [StationSelection.DoorRider(walk_id(α1[p]), prize_id(a[p])) for p in eachindex(a)],
            [StationSelection.DoorRiderBound(G[p], R[p]) for p in eachindex(a)], 0.0, 0)
        capped(A, B) = StationSelection._door_dominates(dd, A, B)
        conv(A, B) = StationSelection._door_dominates_conventional(dd, A, B)
        # A has collected more from rider 1, which B can no longer gain: capped yes, conventional no
        A = lab(100.0, -50.0, [30.0, 0.0], [10.0, Inf], [30.0, 0.0], [30.0, 0.0])
        B = lab(100.0, -20.0, [0.0, 0.0], [40.0, Inf], [0.0, 0.0], [0.0, 0.0])
        @test capped(A, B) && !conv(A, B)
        # the item test holds: both
        A = lab(90.0, -10.0, [0.0, 0.0], [10.0, Inf], [50.0, 0.0], [50.0, 0.0])
        B = lab(100.0, -5.0, [0.0, 0.0], [40.0, Inf], [45.0, 0.0], [45.0, 0.0])
        @test capped(A, B) && conv(A, B)
        # B holds the cheaper best pickup, charged 20 within a lead of 100: capped yes, conventional no
        A = lab(100.0, -100.0, [0.0, 0.0], [40.0, Inf], [20.0, 0.0], [20.0, 0.0])
        B = lab(100.0, 0.0, [0.0, 0.0], [10.0, Inf], [20.0, 0.0], [20.0, 0.0])
        @test capped(A, B) && !conv(A, B)
        # A arrives later, or has the larger reduced cost: neither
        A = lab(110.0, -100.0, [0.0, 0.0], [10.0, Inf], [0.0, 0.0], [0.0, 0.0])
        B = lab(100.0, 0.0, [0.0, 0.0], [10.0, Inf], [0.0, 0.0], [0.0, 0.0])
        @test !capped(A, B) && !conv(A, B)
        A = lab(100.0, 1.0, [0.0, 0.0], [10.0, Inf], [0.0, 0.0], [0.0, 0.0])
        @test !capped(A, B) && !conv(A, B)
        # random pairs: conventional => capped
        rng = MersenneTwister(5)
        rlab() = begin
            a = [rand(rng, (0.0, 0.0, 50.0 * rand(rng))) for _ in 1:3]
            α1 = [rand(rng) < 0.3 ? Inf : rand(rng, (10.0, 20.0, 40.0)) for _ in 1:3]
            R = [isfinite(α1[p]) ? a[p] + 30.0 * rand(rng) : a[p] for p in 1:3]
            G = [R[p] + 30.0 * rand(rng) for p in 1:3]
            lab(rand(rng, (90.0, 100.0)), -60.0 * rand(rng), a, α1, G, R)
        end
        n_conv = 0
        for _ in 1:20_000
            A, B = rlab(), rlab()
            if conv(A, B)
                n_conv += 1
                @test capped(A, B)
            end
        end
        @test n_conv > 0
    end

    @testset "master reduced costs = darp_column_reduced_cost from extract_duals" begin
        b = StationSelection.build_model(problem, DARP_TEST_FORM, darp_cg())
        m = b.model
        set_silent(m)
        optimize!(m)
        @test termination_status(m) == MOI.OPTIMAL
        duals = StationSelection.extract_duals(b, b.mapping, m)
        for (i, v) in enumerate(m[:darp_theta])
            c = b.mapping.columns[m[:darp_theta_column][i]]
            @test isapprox(reduced_cost(v), darp_column_reduced_cost(c, duals[c.scenario]); atol=1e-6)
        end
        @test b.mapping.cg.seed_columns > 0
    end

    @testset "column generation LP = enumerated LP (selection and fixed sets)" begin
        lp = darp_enumerated_lp(problem)
        res = run_opt(problem, DARP_TEST_FORM, darp_cg())
        @test res.metadata["cg_converged"]
        @test res.termination_status == SOLVE_OPTIMAL
        @test isapprox(res.objective_value, lp; rtol=1e-7)
        @test isapprox(res.metadata["cg_lp_lower_bound"], lp; rtol=1e-7)
        # the same with beams off (exact pricing only)
        res2 = run_opt(problem, DARP_TEST_FORM, darp_cg(pricing=CGPricingConfig(mode=:door_to_door_only, beam_widths=Int[])))
        @test isapprox(res2.objective_value, lp; rtol=1e-7)
        # the same with conventional dominance (the A/B option)
        res3 = run_opt(problem, DARP_TEST_FORM,
                       darp_cg(pricing=CGPricingConfig(mode=:door_to_door_only, compensated_dominance=false)))
        @test res3.metadata["cg_converged"]
        @test res3.metadata["darp_dominance"] == "conventional"
        @test res.metadata["darp_dominance"] == "capped"
        @test isapprox(res3.objective_value, lp; rtol=1e-7)
        # fixed sets
        cand = [mapping.array_idx_to_station_id[j] for j in mapping.candidate_indices]
        for S in ([11, 12, 23, 24], [11, 14, 21, 24])
            fixed = StationSelectionProblem(restrict_candidate_stations(data, S), length(S);
                                            walking_limit_s=300.0, door_to_door_limit_ratio=2.0)
            r = run_opt(fixed, DARP_TEST_FORM, darp_cg())
            @test r.metadata["cg_converged"]
            @test isapprox(r.objective_value, darp_enumerated_lp(fixed); rtol=1e-7)
        end
        @test length(cand) == 8
    end

    @testset "scenarios priced on all threads (as Joint LAR): LP = enumerated LP" begin
        d6 = darp_test_data(; n_scen=6, seed=11)
        p6 = darp_test_problem(d6, k)
        lp6 = darp_enumerated_lp(p6)
        for solver in (darp_cg(), darp_cg(parallel_scenario_pricing=true))    # the flag no longer refused, no effect
            r = run_opt(p6, DARP_TEST_FORM, solver)
            @test r.metadata["cg_converged"]
            @test isapprox(r.objective_value, lp6; rtol=1e-7)
            @test isapprox(r.metadata["cg_lp_lower_bound"], lp6; rtol=1e-7)
            priced = count(s -> length(r.mapping.unservable[s]) < length(r.mapping.riders[s]), eachindex(r.mapping.riders))
            rounds = r.metadata["darp_pricing_rounds"]
            @test priced >= 2
            @test all(row.workers == max(1, min(Threads.nthreads(), priced)) for row in rounds)
            @test all(length(row.calls) == priced && issorted([c.scenario for c in row.calls]) for row in rounds)
        end
        @info "DARP pricing: $(Threads.nthreads()) Julia threads"
        # the re-timing MIP's Gurobi environments: one per concurrent holder, each back in the pool afterwards
        envs = Channel{Any}(Inf)
        @sync for _ in 1:3
            Threads.@spawn StationSelection._with_retime_env() do env
                put!(envs, env)
                sleep(0.5)
            end
        end
        close(envs)
        held = collect(envs)
        @test length(unique(objectid, held)) == 3
        @test all(e -> any(x -> x === e, StationSelection._RETIME_ENVS), held)
    end

    @testset "integer optimum = best fixed set; plans verify" begin
        direct = run_opt(problem, DARP_TEST_FORM, DirectMIPSolver())
        @test direct.termination_status == SOLVE_OPTIMAL
        built = darp_selected_station_ids(direct)
        @test length(built) == k
        plan = darp_plan(direct)
        @test verify_darp_plan(plan, problem, DARP_TEST_FORM, built; objective_value=direct.objective_value)
        cand = [mapping.array_idx_to_station_id[j] for j in mapping.candidate_indices]
        best = Inf
        for S in darp_subsets(cand, k)
            r = darp_station_set_recourse(problem, DARP_TEST_FORM, DirectMIPSolver(), S)
            @test r.termination_status == SOLVE_OPTIMAL
            best = min(best, r.objective_value)
        end
        @test isapprox(best, direct.objective_value; rtol=1e-9)
        # column generation + integer recovery: a feasible plan between the LP bound and ... at least the optimum
        cg = run_opt(problem, DARP_TEST_FORM, darp_cg(recover=true))
        @test cg.objective_value >= direct.objective_value - 1e-6
        @test cg.metadata["cg_lp_objective_value"] <= direct.objective_value + 1e-6
        cg_built = darp_selected_station_ids(cg)
        @test length(cg_built) == k
        cg_plan = darp_plan(cg)
        @test verify_darp_plan(cg_plan, problem, DARP_TEST_FORM, cg_built)
        @test darp_plan_objective(cg_plan, problem, DARP_TEST_FORM) <= cg.objective_value + 1e-6
        # the recourse of the optimal set by column generation equals its enumerated optimum
        rec = darp_station_set_recourse(problem, DARP_TEST_FORM, darp_cg(recover=true), built)
        rec_direct = darp_station_set_recourse(problem, DARP_TEST_FORM, DirectMIPSolver(), built)
        @test rec.metadata["cg_converged"]
        @test rec.objective_value >= rec_direct.objective_value - 1e-6
        @test rec.metadata["cg_lp_objective_value"] <= rec_direct.objective_value + 1e-6
        @test verify_darp_plan(darp_plan(rec), StationSelectionProblem(restrict_candidate_stations(data, built), k;
            walking_limit_s=300.0, door_to_door_limit_ratio=2.0), DARP_TEST_FORM, built)
    end

    @testset "argument checks" begin
        @test_throws ArgumentError CGPricingConfig(beam_widths=[4])                       # DARP-only setting
        @test_throws ArgumentError CGPricingConfig(warm_start_mode=:door_to_door_only)
        @test_throws ArgumentError StationSelection.build_model(problem, DARP_TEST_FORM, CGSolver(pricing=CGPricingConfig(mode=:exact)))
        @test_throws ArgumentError StationSelection.build_model(
            StationSelectionProblem(data, k; walking_limit_s=300.0), DARP_TEST_FORM, darp_cg())   # no door-to-door limit
        joint = AggregateODRouteJointRoutingAssignmentFormulation(pickup_deadline_s=600.0)
        @test_throws ArgumentError StationSelection.build_model(problem, joint,
            CGSolver(pricing=CGPricingConfig(mode=:door_to_door_only)))
        @test_throws ArgumentError DARPVCCFormulation(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0,
                                                   n_vehicles=0, start_station_id=100, pickup_deadline_s=600.0)
    end
end
