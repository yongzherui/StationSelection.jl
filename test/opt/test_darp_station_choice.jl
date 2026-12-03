# Station choice (owner 2026-12-03): DARPVCCFormulation (any/any), DARPVCCPickupFormulation (any pickup, nearest drop-off),
# DARPVCCDropoffFormulation (nearest pickup, any drop-off), DARPFormulation (nearest/nearest, no VCC); a `:nearest` side
# is closest-assignment rows in the master. Uses test_darp_formulation.jl's helpers (darp_test_data, darp_cg,
# darp_subsets). Checks: the rows' duals folded into the per-(rider, station) costs give Gurobi's reduced costs on the
# full enumerated LP; column generation reaches that LP; every fixed set's recourse equals DARPVCCFormulation's master
# over only the enumerated columns that follow the rule (recomputed here from walking and drive times, not from the
# rows); the selection optimum is the best fixed set's; plans verify.
using Random

choice_form(T) = T(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4, n_vehicles=2,
                   start_station_id=100, pickup_deadline_s=600.0)

"""
Rider `rd`'s pairs within the limits on the built stations `built` (compact indices; (A3) split), and its nearest
pickup and nearest drop-off station among them (0, 0 without a pair), recomputed here from walking and drive times.
"""
function choice_pairs(data, problem, rd, built)
    W, T = data.walking_costs, data.routing_costs
    sid = data.array_idx_to_station_id
    h = problem.walking_limit_s + 1e-9
    o, d = rd.origin_idx, rd.dest_idx
    acc = [i for i in built if W[o, i] <= h && !(W[i, d] <= h && W[i, d] < W[o, i])]
    egr = [i for i in built if W[i, d] <= h && !(W[o, i] <= h && W[o, i] <= W[i, d])]
    ok = (i, l) -> i != l && rd.release_s + W[o, i] <= rd.latest_board_s + 1e-9 &&
                   rd.release_s + W[o, i] + T[i, l] <= rd.latest_arrival_s - W[l, d] + 1e-9
    prs = [(i, l) for i in acc for l in egr if ok(i, l)]
    isempty(prs) && return prs, 0, 0
    return prs, argmin(i -> (W[o, i], sid[i]), unique(first.(prs))), argmin(l -> (W[l, d], sid[l]), unique(last.(prs)))
end

"""
Does rider `rd`'s assignment (pickup `j`, drop-off `k`) follow `form`'s station choice on `built`? On each `:nearest`
side the station must be that side's nearest; DARPFormulation takes both sides separately, so a rider whose nearest
pickup and nearest drop-off are no pair within the limits has no assignment that follows it.
"""
function follows_choice(data, problem, form, rd, j, k, built)
    prs, jn, kn = choice_pairs(data, problem, rd, built)
    isempty(prs) && return true
    darp_pickup_stations(form) === :nearest && j != jn && return false
    darp_dropoff_stations(form) === :nearest && k != kn && return false
    return true
end

"""Riders of `fmap` whose nearest pickup and nearest drop-off on `built` are no pair within the limits."""
broken_nearest_pairs(data, problem, fmap, built) =
    count(rd -> ((prs, jn, kn) = choice_pairs(data, problem, rd, built); !isempty(prs) && !((jn, kn) in prs)),
          Iterators.flatten(fmap.riders))

@testset "Station choice: DARPVCC*Formulation and DARPFormulation" begin
    data = darp_test_data()
    k = 4
    # door-to-door 4.0: on this grid (60 s drive, 214 s walk per edge) riders get several pairs within the limits
    problem = StationSelectionProblem(data, k; walking_limit_s=300.0, door_to_door_limit_ratio=4.0)
    vcc = choice_form(DARPVCCFormulation)

    @testset "the four formulations: station choice by type, fields checked, old keywords refused" begin
        for (T, ps, ds) in ((DARPVCCFormulation, :any, :any), (DARPVCCPickupFormulation, :any, :nearest),
                            (DARPVCCDropoffFormulation, :nearest, :any), (DARPFormulation, :nearest, :nearest))
            f = choice_form(T)
            @test f isa AbstractDARPFormulation
            @test darp_pickup_stations(f) === ps && darp_dropoff_stations(f) === ds
            @test fieldnames(T) == fieldnames(DARPVCCFormulation)
            @test_throws ArgumentError T(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4,
                                         n_vehicles=0, start_station_id=100, pickup_deadline_s=600.0)
            @test_throws UndefKeywordError T(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4,
                                             n_vehicles=2, start_station_id=100)
            # the keywords of 846f4c3 are refused with a message naming the formulations, never ignored
            err = try
                T(drive_time_weight=1.0, walk_cost_weight=0.01, rejection_penalty=1.0e4, n_vehicles=2,
                  start_station_id=100, pickup_deadline_s=600.0, pickup_stations=:any, dropoff_stations=:any)
                nothing
            catch e
                e
            end
            @test err isa ArgumentError && occursin("DARPVCCFormulation", err.msg)
        end
        rows(T) = create_darp_route_map(problem, choice_form(T), data).choice_rows
        nrows(T) = sum(length(r) for rs in rows(T) for r in rs)
        @test nrows(DARPVCCFormulation) == 0
        @test nrows(DARPVCCPickupFormulation) > 0 && nrows(DARPVCCDropoffFormulation) > 0
        # DARPFormulation: both sides' rows, rider by rider
        key(rs) = Set((x.near, x.partner, x.farther) for x in rs)
        for (rb, rp, rd) in zip(Iterators.flatten(rows(DARPFormulation)), Iterators.flatten(rows(DARPVCCPickupFormulation)),
                                Iterators.flatten(rows(DARPVCCDropoffFormulation)))
            @test key(rb) == union(key(rp), key(rd))
        end
    end

    for T in (DARPVCCDropoffFormulation, DARPVCCPickupFormulation, DARPFormulation)
        form = choice_form(T)
        @testset "$T" begin
            mapping = create_darp_route_map(problem, form, data)
            @test sum(length(rows) for rs in mapping.choice_rows for rows in rs) > 0
            # the full enumerated LP: Gurobi's reduced costs = darp_column_reduced_cost with the folded duals
            b = StationSelection.build_model(problem, form, DirectMIPSolver())
            relax_integrality(b.model)
            set_silent(b.model)
            optimize!(b.model)
            @test termination_status(b.model) == MOI.OPTIMAL
            lp = objective_value(b.model)
            duals = StationSelection.extract_duals(b, b.mapping, b.model)
            for (i, v) in enumerate(b.model[:darp_theta])
                c = b.mapping.columns[b.model[:darp_theta_column][i]]
                @test isapprox(reduced_cost(v), darp_column_reduced_cost(c, duals[c.scenario]); atol=1e-6)
            end
            n_binding = count(cr -> abs(dual(cr)) > 1e-9, values(b.model[:darp_choice]))
            # column generation reaches the enumerated LP
            res = run_opt(problem, form, darp_cg())
            @test res.metadata["cg_converged"]
            @test isapprox(res.objective_value, lp; rtol=1e-7)
            # every fixed set: its recourse = DARPVCCFormulation's master over the columns that follow the rule; never
            # below DARPVCCFormulation's recourse
            sid = data.array_idx_to_station_id
            best = Inf
            n_dearer = 0
            n_broken = 0
            for S in darp_subsets(mapping.candidate_indices, k)
                ids = [sid[j] for j in S]
                r = darp_station_set_recourse(problem, form, DirectMIPSolver(), ids)
                @test r.termination_status == SOLVE_OPTIMAL
                best = min(best, r.objective_value)
                fixed = StationSelectionProblem(restrict_candidate_stations(data, ids), k; walking_limit_s=300.0,
                                                door_to_door_limit_ratio=4.0)
                fmap = create_darp_route_map(fixed, vcc, fixed.data)
                cols, st = enumerate_darp_route_columns(fixed, vcc, fmap; max_routes=10^7, time_limit_sec=600.0)
                @test !st["enumeration_truncated"]
                keep = [c for c in cols if all(follows_choice(fixed.data, fixed, form, fmap.riders[c.scenario][q], j, kk, S)
                                               for (q, j, kk) in c.assignments)]
                StationSelection.add_darp_route_columns!(fmap, keep)
                m = StationSelection._darp_master(fixed, vcc, fmap; relax=false)
                set_silent(m)
                optimize!(m)
                @test isapprox(objective_value(m), r.objective_value; rtol=1e-9, atol=1e-6)
                r_vcc = darp_station_set_recourse(problem, vcc, DirectMIPSolver(), ids)
                @test r_vcc.objective_value <= r.objective_value + 1e-6
                r.objective_value > r_vcc.objective_value + 1e-6 && (n_dearer += 1)
                plan = darp_plan(r)
                @test verify_darp_plan(plan, fixed, form, ids; objective_value=darp_plan_objective(plan, fixed, form))
                T === DARPFormulation && (n_broken += broken_nearest_pairs(fixed.data, fixed, fmap, S))
            end
            # the selection optimum is the best fixed set's, and its plan follows the rule
            direct = run_opt(problem, form, DirectMIPSolver())
            @test direct.termination_status == SOLVE_OPTIMAL
            @test isapprox(best, direct.objective_value; rtol=1e-9)
            built = darp_selected_station_ids(direct)
            plan = darp_plan(direct)
            @test verify_darp_plan(plan, problem, form, built; objective_value=darp_plan_objective(plan, problem, form))
            @test n_dearer > 0
            @info "station choice $T: $n_binding binding choice rows in the enumerated LP, $n_dearer of 70 sets dearer " *
                  "than DARPVCCFormulation" * (T === DARPFormulation ? "; $n_broken (set, rider) cases whose nearest " *
                  "pickup and nearest drop-off are no pair within the limits" : "")
        end
    end

    @testset "verify_darp_plan rejects a station the formulation does not leave the rider" begin
        # under DARPVCCFormulation, find a served rider of some set's optimum that boards (alights) at a station other
        # than its nearest within the limits; under a :nearest formulation on that side that plan must fail
        sid = data.array_idx_to_station_id
        found = Dict(:pickup => false, :dropoff => false)
        for S in darp_subsets(create_darp_route_map(problem, vcc, data).candidate_indices, k)
            ids = [sid[j] for j in S]
            fixed = StationSelectionProblem(restrict_candidate_stations(data, ids), k; walking_limit_s=300.0,
                                            door_to_door_limit_ratio=4.0)
            plan = darp_plan(darp_station_set_recourse(problem, vcc, DirectMIPSolver(), ids))
            msg = T -> try
                verify_darp_plan(plan, fixed, choice_form(T), ids); ""
            catch e
                e.msg
            end
            for (side, T, text) in ((:pickup, DARPVCCDropoffFormulation, "takes the nearest built pickup station"),
                                    (:dropoff, DARPVCCPickupFormulation, "takes the nearest built drop-off station"))
                m1 = msg(T)
                isempty(m1) && continue
                @test occursin(text, m1) && occursin(string(nameof(T)), m1)
                @test occursin(text, msg(DARPFormulation))     # no VCC fails on that side too
                found[side] = true
            end
            all(values(found)) && break
        end
        @test found[:pickup] && found[:dropoff]
    end
end
