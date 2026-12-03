"""
Exact re-timing of a fixed stop sequence (the vehicle may stand still anywhere): choose the
waits and which riders to serve (at which visits) to maximise the total reward. Ported from
DARPVCC.jl's `retime.jl` (2026-12-01) without the ride-time limit.

A visit `h` has an arrival `arr_h` and a departure `dep_h >= arr_h`; `arr_{h+1} >= dep_h +
drive`. Riders alight at the arrival and board no later than their deadline, so rider `p` on
visits `(a, b)` with window `[e, l]` and drop-off deadline `D` needs

    arr_a <= l,   dep_a >= e,   arr_b <= D.

1. **Fast path.** Every rider takes their best RELAXED pair (necessary conditions only). If that
   whole set is feasible together (`_darp_schedule_earliest!`), it is optimal.
2. **MIP** otherwise: the arrival/departure model above with one binary per (rider, a, b, pair)
   candidate, Gurobi, `retime_time_limit_sec`. Its choice is re-checked by the timing oracle; a
   choice the oracle rejects (numerical edge) is repaired by dropping the lowest-reward rider.

The column is built on the SHORTCUT sequence (visits that serve nobody removed): with waiting
allowed and shortest-path drive times, skipping a visit never makes a timing infeasible and never
adds drive time.
"""

# Gurobi environments of the re-timing MIP. A Gurobi environment must not be used by two threads at once, and pricing
# runs scenarios on several threads (`_darp_pricing_round`), so each MIP takes an idle environment from this pool (a new
# one when none is idle) and returns it after freeing its model: at most one environment per concurrent MIP.
const _RETIME_ENVS = Any[]
const _RETIME_ENVS_LOCK = ReentrantLock()

function _with_retime_env(f)
    env = lock(_RETIME_ENVS_LOCK) do
        isempty(_RETIME_ENVS) ? Gurobi.Env() : pop!(_RETIME_ENVS)
    end
    try
        return f(env)
    finally
        lock(_RETIME_ENVS_LOCK) do
            push!(_RETIME_ENVS, env)
        end
    end
end

"""
Relaxed credit of pair `i` at no-wait time `u` for a pickup at no-wait time `ca` (each rider waits
privately): `u + max(0, e - ca) <= D`. Necessary for any timing of the sequence.
"""
@inline _relaxed_credit_ok(data::DARPPricingData, i::Int, ca::Float64, u::Float64) =
    u + max(0.0, data.pick_early[data.pair_pick[i]] - ca) <= data.pair_deadline[i] + 1e-9

"""Relaxed-feasible `(a, b, pair)` candidates per rider position on `seq` with no-wait times `C`."""
function _retime_candidates(data::DARPPricingData, seq::Vector{Int}, C::Vector{Float64})
    cands = [Tuple{Int, Int, Int}[] for _ in eachindex(data.rider_index)]
    n = length(seq)
    for q in eachindex(data.pick_rider)
        p = data.pick_rider[q]
        l = data.pick_late[q]
        for a in 1:n
            (seq[a] == data.pick_vertex[q] && data.is_stop[seq[a]] && C[a] <= l + 1e-9) || continue
            for b in (a + 1):n
                for i in data.pairs_of[q]
                    data.pair_vertex[i] == seq[b] || continue
                    _relaxed_credit_ok(data, i, C[a], C[b]) && push!(cands[p], (a, b, i))
                end
            end
        end
    end
    return cands
end

"""
The event sequence of a choice `chosen[p] = (a, b, pair)` on `seq`: at each visit drop-offs, then
pickups in increasing latest boarding time. `shortcut = true` keeps only serving visits; otherwise
visits that serve nobody (up to the last serving one) are travel events.
Returns `(stations, riders_seq, is_pickup, is_travel, visit_of)`.
"""
function _retime_events(data::DARPPricingData, mapping::DARPRouteMap, seq::Vector{Int},
                        chosen::Dict{Int, Tuple{Int, Int, Int}}; shortcut::Bool)
    rd = mapping.riders[data.scenario]
    drops = Dict{Int, Vector{Int}}()
    picks = Dict{Int, Vector{Int}}()
    for (p, (a, b, _)) in chosen
        push!(get!(picks, a, Int[]), p)
        push!(get!(drops, b, Int[]), p)
    end
    last = isempty(chosen) ? 0 : maximum(b for (_, b, _) in values(chosen))
    stations = Int[]; riders_seq = Int[]; is_pickup = Bool[]; is_travel = Bool[]; visit_of = Int[]
    for h in 1:last
        st = data.vertex_station[seq[h]]
        served = haskey(drops, h) || haskey(picks, h)
        if !served
            if !shortcut && h >= 2
                push!(stations, st); push!(riders_seq, 0); push!(is_pickup, false)
                push!(is_travel, true); push!(visit_of, h)
            end
            continue
        end
        for p in sort(get(drops, h, Int[]))
            push!(stations, st); push!(riders_seq, data.rider_index[p]); push!(is_pickup, false)
            push!(is_travel, false); push!(visit_of, h)
        end
        for p in sort(get(picks, h, Int[]); by=p -> (rd[data.rider_index[p]].latest_board_s, p))
            push!(stations, st); push!(riders_seq, data.rider_index[p]); push!(is_pickup, true)
            push!(is_travel, false); push!(visit_of, h)
        end
    end
    return stations, riders_seq, is_pickup, is_travel, visit_of
end

"""Does `chosen` have a feasible timing on `seq` (full sequence, travel events kept)?"""
function _retime_feasible(data, mapping, ctx, seq, chosen)::Bool
    isempty(chosen) && return true
    st, rs, pk, tr, _ = _retime_events(data, mapping, seq, chosen; shortcut=false)
    times = Float64[]
    return _darp_schedule_earliest!(times, st, rs, pk, mapping.riders[data.scenario], ctx; is_travel=tr)
end

_chosen_reward(data, chosen) = sum((data.pair_reward[i] for (_, _, i) in values(chosen)); init=0.0)

"""The arrival/departure MIP over `cands`; returns `(chosen, status::Symbol)`."""
function _retime_mip(data::DARPPricingData, seq::Vector{Int}, C::Vector{Float64},
                     cands::Vector{Vector{Tuple{Int, Int, Int}}}, time_limit_sec::Float64)
    all(isempty, cands) && return Dict{Int, Tuple{Int, Int, Int}}(), :mip_optimal
    return _with_retime_env(env -> _retime_mip(env, data, seq, C, cands, time_limit_sec))
end

function _retime_mip(env, data::DARPPricingData, seq::Vector{Int}, C::Vector{Float64},
                     cands::Vector{Vector{Tuple{Int, Int, Int}}}, time_limit_sec::Float64)
    n = maximum((b for cs in cands for (_, b, _) in cs); init=1)
    emax = maximum((data.pick_early[data.pair_pick[i]] for cs in cands for (_, _, i) in cs); init=0.0)
    Tmax = max(0.0, emax) + C[n] + 1.0     # the earliest timing of any feasible choice stays below this
    big = maximum((max(abs(data.pick_late[data.pair_pick[i]]), abs(data.pair_deadline[i]))
                   for cs in cands for (_, _, i) in cs); init=0.0)
    M = 2 * Tmax + big + 1.0
    m = Model(() -> Gurobi.Optimizer(env))
    set_silent(m)
    set_time_limit_sec(m, time_limit_sec)
    set_optimizer_attribute(m, "Threads", 1)
    # a certificate needs the optimum (DARPVCC 2026-12-01: MIPGap 1e-4 lost 2e-5..3e-5 of a winner's reward)
    set_optimizer_attribute(m, "MIPGap", 0.0)
    set_optimizer_attribute(m, "IntFeasTol", 1e-9)
    @variable(m, 0 <= arr[1:n] <= Tmax)
    @variable(m, 0 <= dep[1:n] <= Tmax)
    fix(arr[1], 0.0; force=true)
    @constraint(m, [h in 1:n], dep[h] >= arr[h])
    @constraint(m, [h in 1:(n - 1)], arr[h + 1] >= dep[h] + data.drive[seq[h], seq[h + 1]])
    idx = [(p, c) for p in eachindex(cands) for c in cands[p]]
    @variable(m, z[1:length(idx)], Bin)
    for p in eachindex(cands)
        ks = [k for k in eachindex(idx) if idx[k][1] == p]
        isempty(ks) || @constraint(m, sum(z[k] for k in ks) <= 1)
    end
    for (k, (p, (a, b, i))) in enumerate(idx)
        q = data.pair_pick[i]
        e, l, D = data.pick_early[q], data.pick_late[q], data.pair_deadline[i]
        @constraint(m, arr[a] <= l + M * (1 - z[k]))
        @constraint(m, dep[a] >= e * z[k])
        @constraint(m, arr[b] <= D + M * (1 - z[k]))
    end
    @objective(m, Max, sum(data.pair_reward[idx[k][2][3]] * z[k] for k in eachindex(idx)))
    optimize!(m)
    chosen = Dict{Int, Tuple{Int, Int, Int}}()
    status = :mip_no_solution
    if result_count(m) > 0
        for k in eachindex(idx)
            value(z[k]) > 0.5 && (chosen[idx[k][1]] = idx[k][2])
        end
        status = termination_status(m) == MOI.OPTIMAL ? :mip_optimal : :mip_time_limit
    end
    # free the Gurobi model here, in this task, before its environment goes back to the pool: a finalizer run later by
    # the garbage collector, on any thread, would touch the environment while another MIP uses it
    finalize(JuMP.unsafe_backend(m))
    return chosen, status
end

"""
    _retime_route(data, problem, formulation, mapping, ctx, route, time_limit_sec; mip=true, source="exact")
        -> (column, reward, relaxed_reward, status)

Re-time one stop sequence `route = [(vertex, C), ...]` exactly; `column` is the shortcut route as a
`DARPRouteColumn` (`nothing` if it serves nobody). `status`: `:fast`, `:mip_optimal`,
`:mip_time_limit`, `:mip_no_solution`, with `_repaired` appended when the oracle rejected the MIP's
choice. With `mip = false` a rejected fast-path choice is repaired greedily (`:greedy_repaired`).
"""
function _retime_route(data::DARPPricingData, problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                       mapping::DARPRouteMap, ctx::DARPRouteContext, route::Vector{Tuple{Int, Float64}},
                       time_limit_sec::Float64; mip::Bool=true, source::String="exact")
    seq = [v for (v, _) in route]
    C = [t for (_, t) in route]
    cands = _retime_candidates(data, seq, C)
    chosen = Dict{Int, Tuple{Int, Int, Int}}()
    for p in eachindex(cands)
        isempty(cands[p]) && continue
        chosen[p] = cands[p][argmax([(data.pair_reward[i], a, -b) for (a, b, i) in cands[p]])]
    end
    relaxed_reward = _chosen_reward(data, chosen)
    status = :fast
    if !_retime_feasible(data, mapping, ctx, seq, chosen)
        if mip
            chosen, status = _retime_mip(data, seq, C, cands, time_limit_sec)
        else
            status = :greedy
        end
        if !_retime_feasible(data, mapping, ctx, seq, chosen)
            status = Symbol(status, :_repaired)
            while !isempty(chosen) && !_retime_feasible(data, mapping, ctx, seq, chosen)
                worst = argmin(p -> data.pair_reward[chosen[p][3]], collect(keys(chosen)))
                delete!(chosen, worst)
            end
        end
    end
    reward = _chosen_reward(data, chosen)
    isempty(chosen) && return nothing, reward, relaxed_reward, status
    return _retime_column(data, formulation, mapping, ctx, seq, chosen, source), reward, relaxed_reward, status
end

"""The shortcut route of a feasible choice as a `DARPRouteColumn` (earliest timing by the oracle)."""
function _retime_column(data::DARPPricingData, formulation::AbstractDARPFormulation, mapping::DARPRouteMap,
                        ctx::DARPRouteContext, seq::Vector{Int}, chosen::Dict{Int, Tuple{Int, Int, Int}},
                        source::String)
    s = data.scenario
    rd = mapping.riders[s]
    st, rs, pk, tr, visit_of = _retime_events(data, mapping, seq, chosen; shortcut=true)
    times = Float64[]
    if !_darp_schedule_earliest!(times, st, rs, pk, rd, ctx; is_travel=tr)
        # cannot happen when the full sequence is feasible (triangle inequality, waiting allowed)
        st, rs, pk, tr, visit_of = _retime_events(data, mapping, seq, chosen; shortcut=false)
        _darp_schedule_earliest!(times, st, rs, pk, rd, ctx; is_travel=tr) ||
            error("re-timing: the oracle rejects a choice it accepted on the full sequence")
    end
    events = [tr[e] ? DARPRouteEvent(0, st[e], :travel, times[e]) :
              DARPRouteEvent(rs[e], st[e], pk[e] ? :pickup : :dropoff, times[e]) for e in eachindex(st)]
    return _darp_column_from_events(s, events, rd, ctx, formulation, source)
end

"""
A `DARPRouteColumn` from timed events: drive over the visited stations from the start station
(consecutive equal stations add nothing), walking and cost under the formulation, assignments.
"""
function _darp_column_from_events(s::Int, events::Vector{DARPRouteEvent}, rd::Vector{DARPRider},
                                  ctx::DARPRouteContext, formulation::AbstractDARPFormulation, source::String)
    drive = 0.0
    prev = ctx.start_station_idx
    board = Dict{Int, Int}()
    alight = Dict{Int, Int}()
    for e in events
        drive += _darp_drive(ctx, prev, e.station_idx)
        prev = e.station_idx
        e.kind === :pickup && (board[e.rider] = e.station_idx)
        e.kind === :dropoff && (alight[e.rider] = e.station_idx)
    end
    keys(board) == keys(alight) || error("a column must drop every rider it picks up")
    riders = sort!(collect(keys(board)))
    assignments = [(r, board[r], alight[r]) for r in riders]
    walk = sum((rd[r].pax * (ctx.walking_time_s[rd[r].origin_idx, j] + ctx.walking_time_s[k, rd[r].dest_idx])
                for (r, j, k) in assignments); init=0.0)
    cost = formulation.drive_time_weight * drive + formulation.walk_cost_weight * walk
    return DARPRouteColumn(0, s, events, riders, assignments, drive, walk, cost, Dict{String, Any}("source" => source))
end

"""Travel cost of a search route's stop sequence `[(vertex, C), ...]`."""
_seq_travel(data, seq) = sum((data.cost[seq[h - 1][1], seq[h][1]] for h in 2:length(seq)); init=0.0)

"""
Re-time a search's harvested sequences (negative reduced cost) into columns, keeping the best per
rider set into `by_riders`; adds to the counters in `tally`. Past the call's time limit, re-timing
continues for at most `retime_time_limit_sec` more, without the MIP (fast path, else greedy repair).
"""
function _retime_harvest!(by_riders, data, problem, formulation, mapping, ctx, res, to_seq, duals::DARPDuals,
                          settings, t0, tally, source::String)
    for (k, (g, route)) in enumerate(res.harvested)
        g - duals.fleet < -1e-9 || continue
        over = time() - t0 > settings.time_limit_sec
        if k > 1 && over && time() - t0 > settings.time_limit_sec + settings.retime_time_limit_sec
            tally.skipped[] += 1
            continue
        end
        seq = to_seq(route)
        col, reward, _, status = _retime_route(data, problem, formulation, mapping, ctx, seq,
                                               settings.retime_time_limit_sec; mip=k == 1 || !over, source=source)
        tally.retimed[] += 1
        tally.counts[status] = get(tally.counts, status, 0) + 1
        tally.loss[] += (_seq_travel(data, seq) - g) - reward
        col === nothing && continue
        rc = darp_column_reduced_cost(col, duals)
        old = get(by_riders, col.riders, nothing)
        (old === nothing || rc < old[1]) && (by_riders[col.riders] = (rc, col))
    end
    return by_riders
end
