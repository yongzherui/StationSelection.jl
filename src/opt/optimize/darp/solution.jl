"""
Reading a DARP formulation result: the built stations, the plan (stops and riders tables, as
DARPVCC.jl's `extract_plan`), an independent check of a plan from the data alone
(`verify_darp_plan`), and the recourse value of a given station set (`darp_station_set_recourse`).
"""

export darp_selected_station_ids, darp_plan, verify_darp_plan, darp_plan_objective
export restrict_candidate_stations, darp_station_set_recourse

"""Station ids with `y > 0.5` in a solved DARP formulation model (the built stations of an integer solution)."""
darp_selected_station_ids(result::OptResult)::Vector{Int} =
    sort([result.mapping.array_idx_to_station_id[j] for j in eachindex(result.model[:y]) if value(result.model[:y][j]) > 0.5])

"""
    darp_plan(result) -> (stops::DataFrame, riders::DataFrame)

The plan of an INTEGER DARP formulation solution (Direct MIP, or CG with integer recovery): one
vehicle per driven column (`θ > 0.5`), numbered per scenario. A rider covered by two driven
columns rides the first; its events in the others become `"travel"` rows (the vehicle still
drives there), so `darp_plan_objective` is then below the MIP objective by that rider's
duplicated walking.

- `stops`: `scenario, vehicle, seq, station_id, time_s, action` (`pickup`/`dropoff`/`travel`), `request_id` (0 on
  travel rows), `pax`, `column`
- `riders`: `scenario, request_id, row, pax, release_s, served, vehicle, board_station_id, alight_station_id,
  board_time_s, alight_time_s, access_walk_s, egress_walk_s, direct_drive_time_s`
"""
function darp_plan(result::OptResult)
    m = result.model
    mapping = result.mapping::DARPRouteMap
    m[:darp_relaxed] && error("darp_plan needs an integer solution (DirectMIPSolver, or CGSolver with recover_integer_solution)")
    problem = m[:darp_problem]::StationSelectionProblem
    W = problem.data.walking_costs
    ids = mapping.array_idx_to_station_id
    driven = [m[:darp_theta_column][i] for i in eachindex(m[:darp_theta]) if value(m[:darp_theta][i]) > 0.5]
    stops = DataFrame(scenario=Int[], vehicle=Int[], seq=Int[], station_id=Int[], time_s=Float64[], action=String[],
                      request_id=Int[], pax=Int[], column=Int[])
    ride = Dict{Tuple{Int, Int}, NamedTuple}()
    vehicles = zeros(Int, length(mapping.riders))
    for id in sort(driven; by=id -> (mapping.columns[id].scenario, id))
        c = mapping.columns[id]
        s = c.scenario
        rd = mapping.riders[s]
        vehicles[s] += 1
        v = vehicles[s]
        mine = Set(r for r in c.riders if !haskey(ride, (s, r)))
        board = Dict{Int, Tuple{Int, Float64}}()
        for (seq, e) in enumerate(c.events)
            keep = e.kind !== :travel && e.rider in mine
            push!(stops, (s, v, seq, ids[e.station_idx], e.time_s, keep ? String(e.kind) : "travel",
                          keep ? rd[e.rider].request_id : 0, keep ? rd[e.rider].pax : 0, id))
            keep || continue
            if e.kind === :pickup
                board[e.rider] = (e.station_idx, e.time_s)
            else
                j, tb = board[e.rider]
                r = rd[e.rider]
                ride[(s, e.rider)] = (vehicle=v, j=j, k=e.station_idx, tb=tb, ta=e.time_s,
                                      access=W[r.origin_idx, j], egress=W[e.station_idx, r.dest_idx])
            end
        end
    end
    riders = DataFrame(scenario=Int[], request_id=Int[], row=Int[], pax=Int[], release_s=Float64[], served=Bool[],
                       vehicle=Int[], board_station_id=Int[], alight_station_id=Int[], board_time_s=Float64[],
                       alight_time_s=Float64[], access_walk_s=Float64[], egress_walk_s=Float64[],
                       direct_drive_time_s=Float64[])
    for s in eachindex(mapping.riders), (r, rd) in enumerate(mapping.riders[s])
        x = get(ride, (s, r), nothing)
        if x === nothing
            push!(riders, (s, rd.request_id, rd.row, rd.pax, rd.release_s, false, 0, 0, 0, NaN, NaN, NaN, NaN,
                           rd.direct_drive_time_s))
        else
            push!(riders, (s, rd.request_id, rd.row, rd.pax, rd.release_s, true, x.vehicle, ids[x.j], ids[x.k], x.tb,
                           x.ta, x.access, x.egress, rd.direct_drive_time_s))
        end
    end
    return (stops=stops, riders=riders)
end

"""
    darp_plan_objective(plan, problem, formulation) -> Float64

The objective of a plan from the plan alone: `drive_time_weight` x vehicle drive seconds (every leg
from the start station (none with `start_station_id = :any`), travel rows included) + `walk_cost_weight` x walked passenger-seconds +
`rejection_penalty` x unserved requests (per request, whatever its passengers; owner 2026-12-03).
"""
function darp_plan_objective(plan, problem::StationSelectionProblem, formulation::AbstractDARPFormulation)::Float64
    data = problem.data
    idx(id) = data.station_id_to_array_idx[id]
    drive = 0.0
    for g in groupby(plan.stops, [:scenario, :vehicle])
        gs = sort(g, :seq)
        prev = _darp_start_index(formulation, data, idx(gs.station_id[1]))
        for row in eachrow(gs)
            k = idx(row.station_id)
            k == prev || (drive += data.routing_costs[prev, k])
            prev = k
        end
    end
    sv = plan.riders[plan.riders.served, :]
    walk = sum(sv.pax .* (sv.access_walk_s .+ sv.egress_walk_s); init=0.0)
    unserved = count(!, plan.riders.served)
    return formulation.drive_time_weight * drive + formulation.walk_cost_weight * walk +
           formulation.rejection_penalty * unserved
end

"""
    verify_darp_plan(plan, problem, formulation, built_station_ids; objective_value=nothing, tol=1e-6) -> true

Independent re-check of a plan, stop by stop, from `problem.data` and the scenarios' requests alone
(not the map's rider data, not the timing oracle). Throws listing every violation. Per scenario:
every request listed once; a served rider has one pickup and one later drop-off on the same vehicle;
at most `n_vehicles` vehicles; boarding and alighting at built stations, different, each walk within
the walking limit; assumption (A3): no boarding where walk(a, d) < walk(o, a) and no alighting where
walk(o, e) <= walk(e, d), with both walks within the limit; event times >= previous + drive (from the start station at 0; no first drive with `start_station_id = :any`); board >= request
time + access walk and <= request time + pickup deadline; alight + egress walk <= request time +
door-to-door ratio x drive(o, d); nobody left on board; station choice (each `:nearest` side,
`darp_pickup_stations` / `darp_dropoff_stations`): the rider boards (alights) at its nearest built station on that side among those in a
pair within the limits (recomputed here from the built set, walking and drive times). With `objective_value`: the
plan's objective (`darp_plan_objective`) equals it (relative 1e-6).
"""
function verify_darp_plan(plan, problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                          built_station_ids::AbstractVector{<:Integer}; objective_value::Union{Nothing, Real}=nothing,
                          tol::Float64=1e-6)
    data = problem.data
    idx(id) = data.station_id_to_array_idx[id]
    T, W = data.routing_costs, data.walking_costs
    built = Set(Int.(built_station_ids))
    length(built) == problem.k || error("verify_darp_plan: $(length(built)) built stations, k = $(problem.k)")
    built_idx = sort([idx(id) for id in built])
    sid = data.array_idx_to_station_id
    choice = darp_pickup_stations(formulation) === :nearest || darp_dropoff_stations(formulation) === :nearest
    errs = String[]
    for (s, scenario) in enumerate(data.scenarios)
        reqs = Dict(Int(row.id) => row for row in eachrow(scenario.requests))
        rows = plan.riders[plan.riders.scenario .== s, :]
        sort(rows.request_id) == sort(collect(keys(reqs))) ||
            push!(errs, "scenario $s: plan.riders does not list each request once")
        st = plan.stops[plan.stops.scenario .== s, :]
        vehicles = sort(unique(st.vehicle))
        length(vehicles) <= formulation.n_vehicles ||
            push!(errs, "scenario $s: $(length(vehicles)) vehicles > n_vehicles $(formulation.n_vehicles)")
        boards = Dict{Int, Tuple{Int, Int, Float64}}()
        alights = Dict{Int, Tuple{Int, Int, Float64}}()
        for v in vehicles
            vs = sort(st[st.vehicle .== v, :], :seq)
            prev, tprev, load = _darp_start_index(formulation, data, idx(vs.station_id[1])), 0.0, 0
            for row in eachrow(vs)
                tag = "scenario $s vehicle $v event $(row.seq)"
                k = idx(row.station_id)
                d = k == prev ? 0.0 : T[prev, k]
                row.time_s >= tprev + d - tol || push!(errs, "$tag: time $(row.time_s) < previous $tprev + drive $d")
                prev, tprev = k, row.time_s
                row.action == "travel" && continue
                row.station_id in built || push!(errs, "$tag: station $(row.station_id) not built")
                if row.action == "pickup"
                    haskey(boards, row.request_id) && push!(errs, "$tag: request $(row.request_id) picked up twice")
                    boards[row.request_id] = (v, k, row.time_s)
                    load += 1
                elseif row.action == "dropoff"
                    haskey(alights, row.request_id) && push!(errs, "$tag: request $(row.request_id) dropped twice")
                    alights[row.request_id] = (v, k, row.time_s)
                    haskey(boards, row.request_id) || push!(errs, "$tag: request $(row.request_id) dropped before pickup")
                    load -= 1
                else
                    push!(errs, "$tag: unknown action $(row.action)")
                end
            end
            load == 0 || push!(errs, "scenario $s vehicle $v ends with $load riders on board")
        end
        for (rid, req) in reqs
            haskey(boards, rid) || (haskey(alights, rid) && push!(errs, "scenario $s request $rid dropped, never picked up"); continue)
            haskey(alights, rid) || (push!(errs, "scenario $s request $rid picked up, never dropped"); continue)
            o, dd = Int(req.origin_idx), Int(req.dest_idx)
            release = Dates.value(req.request_time - scenario.start_time) / 1000.0
            vb, a, tb = boards[rid]
            va, e, ta = alights[rid]
            tag = "scenario $s request $rid"
            vb == va || push!(errs, "$tag: boards vehicle $vb, alights vehicle $va")
            a != e || push!(errs, "$tag: boards and alights at the same station")
            h = problem.walking_limit_s + tol
            W[o, a] <= h || push!(errs, "$tag: access walk $(W[o, a]) > limit")
            W[e, dd] <= h || push!(errs, "$tag: egress walk $(W[e, dd]) > limit")
            W[o, a] <= h && W[a, dd] <= h && W[a, dd] < W[o, a] &&
                push!(errs, "$tag: boards at station $(data.array_idx_to_station_id[a]), a drop-off station under " *
                            "(A3) (walk to destination $(W[a, dd]) < walk from origin $(W[o, a]))")
            W[o, e] <= h && W[e, dd] <= h && W[o, e] <= W[e, dd] &&
                push!(errs, "$tag: alights at station $(data.array_idx_to_station_id[e]), a pickup station under " *
                            "(A3) (walk from origin $(W[o, e]) <= walk to destination $(W[e, dd]))")
            tb >= release + W[o, a] - tol || push!(errs, "$tag: boards at $tb before reaching the stop")
            tb <= release + formulation.pickup_deadline_s + tol || push!(errs, "$tag: pickup deadline missed (board $tb)")
            ta + W[e, dd] <= release + problem.door_to_door_limit_ratio * T[o, dd] + tol ||
                push!(errs, "$tag: door-to-door limit missed")
            if choice
                acc = [j for j in built_idx if W[o, j] <= h && !(W[j, dd] <= h && W[j, dd] < W[o, j])]
                egr = [j for j in built_idx if W[j, dd] <= h && !(W[o, j] <= h && W[o, j] <= W[j, dd])]
                within = (j, k) -> j != k && release + W[o, j] <= release + formulation.pickup_deadline_s + 1e-9 &&
                    release + W[o, j] + T[j, k] <= release + problem.door_to_door_limit_ratio * T[o, dd] - W[k, dd] + 1e-9
                prs = [(j, k) for j in acc for k in egr if within(j, k)]
                if darp_pickup_stations(formulation) === :nearest && !isempty(prs)
                    jn = argmin(j -> (W[o, j], sid[j]), unique(first.(prs)))
                    a == jn || push!(errs, "$tag: boards at station $(sid[a]), but $(nameof(typeof(formulation))) takes the " *
                                           "nearest built pickup station within the limits, $(sid[jn])")
                end
                if darp_dropoff_stations(formulation) === :nearest && !isempty(prs)
                    kn = argmin(k -> (W[k, dd], sid[k]), unique(last.(prs)))
                    e == kn || push!(errs, "$tag: alights at station $(sid[e]), but $(nameof(typeof(formulation))) takes the " *
                                           "nearest built drop-off station within the limits, $(sid[kn])")
                end
            end
        end
    end
    if objective_value !== nothing
        recomputed = darp_plan_objective(plan, problem, formulation)
        abs(recomputed - objective_value) <= 1e-6 * max(1.0, abs(objective_value)) ||
            push!(errs, "objective $(objective_value) != recomputed $(recomputed)")
    end
    isempty(errs) || error("verify_darp_plan: $(length(errs)) violation(s):\n  " * join(errs, "\n  "))
    return true
end

"""
    restrict_candidate_stations(data, station_ids) -> StationSelectionData

A copy of `data` whose candidate stations (`:candidate` column, see `candidate_station_mask`) are
exactly `station_ids`; every other station stays as a demand location. Costs and scenarios shared.
"""
function restrict_candidate_stations(data::StationSelectionData, station_ids::AbstractVector{<:Integer})::StationSelectionData
    keep = Set(Int.(station_ids))
    unknown = setdiff(keep, Set(data.array_idx_to_station_id))
    isempty(unknown) || throw(ArgumentError("stations not in the data: $(sort(collect(unknown)))"))
    stations = copy(data.stations)
    stations.candidate = [Int(id) in keep for id in stations.id]
    return StationSelectionData(stations, data.n_stations, data.station_id_to_array_idx, data.array_idx_to_station_id,
                                data.walking_costs, data.routing_costs, data.scenarios)
end

"""
    darp_station_set_recourse(problem, formulation, solver, station_ids) -> OptResult

The recourse value of a FIXED station set: the same problem with the candidates restricted to
`station_ids` and `k = length(station_ids)` (so `y = 1` on exactly those), solved by `solver`.
With the set fixed the model is DARPVCC.jl's `RouteCoveringFormulation` on it (the offline DARP).
"""
function darp_station_set_recourse(problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                                   solver::AbstractSolver, station_ids::AbstractVector{<:Integer})::OptResult
    ids = sort(unique(Int.(station_ids)))
    data = restrict_candidate_stations(problem.data, ids)
    fixed = StationSelectionProblem(data, length(ids); walking_limit_s=problem.walking_limit_s,
                                    door_to_door_limit_ratio=problem.door_to_door_limit_ratio)
    return run_opt(fixed, formulation, solver)
end
