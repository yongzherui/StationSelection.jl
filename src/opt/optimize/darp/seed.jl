"""
The greedy initial columns of the DARP formulations' CG master (as DARPVCC.jl's `seed.jl`, in
continuous time): with an empty master every rider's dual is the rejection penalty, every route
looks hugely profitable and the first pricing round is by far the most expensive (DARPVCC profile
2026-11-24: ~99% of a window's time).

Per scenario:
1. **Greedy chains.** Riders in order of request time; each is appended, alone (picked up and
   dropped before the next), to the vehicle where it adds the least cost (drive x weight + walking
   x weight, over every access and egress station), or to a new vehicle while fewer than
   `n_vehicles` are used.
2. **Single-rider routes**, one per rider, from the start station.

Every seed is checked by the timing oracle.
"""

export darp_seed_columns

"""Cheapest way to serve `rider` next from station `v` at time `t`: `(added_cost, board, drop, j, k)` or `nothing`."""
function _darp_seed_serve(rider::DARPRider, v::Int, t::Float64, ctx::DARPRouteContext)
    T = ctx.drive_time_s
    W = ctx.walking_time_s
    best = nothing
    for j in rider.access
        to_j = _darp_drive(ctx, v, j)
        board = max(t + to_j, rider.release_s + W[rider.origin_idx, j])
        board <= rider.latest_board_s + 1e-9 || continue
        for k in rider.egress
            k == j && continue
            drop = board + T[j, k]
            drop <= rider.latest_arrival_s - W[k, rider.dest_idx] + 1e-9 || continue
            added = ctx.drive_time_weight * (to_j + T[j, k]) +
                    ctx.walk_cost_weight * rider.pax * (W[rider.origin_idx, j] + W[k, rider.dest_idx])
            (best === nothing || added < best[1] - 1e-12) && (best = (added, board, drop, j, k))
        end
    end
    return best
end

function _darp_seed_column(s, events, rd, ctx, formulation)
    times = Float64[]
    _darp_schedule_earliest!(times, [e.station_idx for e in events], [e.rider for e in events],
                             [e.kind === :pickup for e in events], rd, ctx) ||
        error("greedy seed of scenario $s fails the timing oracle")
    timed = [DARPRouteEvent(e.rider, e.station_idx, e.kind, times[i]) for (i, e) in enumerate(events)]
    return _darp_column_from_events(s, timed, rd, ctx, formulation, "seed")
end

"""
    darp_seed_columns(problem, formulation, mapping) -> Vector{DARPRouteColumn}

The greedy chains and single-rider routes of every scenario (ids still to be assigned).
"""
function darp_seed_columns(problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                           mapping::DARPRouteMap)::Vector{DARPRouteColumn}
    columns = DARPRouteColumn[]
    for s in eachindex(mapping.riders)
        rd = mapping.riders[s]
        isempty(rd) && continue
        ctx = DARPRouteContext(problem, formulation, mapping; scenario=s)
        unservable = Set(mapping.unservable[s])
        order = sort!([r for r in eachindex(rd) if !(r in unservable)]; by=r -> (rd[r].release_s, r))
        routes = Tuple{Int, Float64, Vector{DARPRouteEvent}}[]     # (station, time, events)
        for r in order
            best = nothing                                            # (added, route index or 0, serve)
            for (ri, (v, t, _)) in enumerate(routes)
                sv = _darp_seed_serve(rd[r], v, t, ctx)
                sv === nothing && continue
                (best === nothing || sv[1] < best[1] - 1e-12) && (best = (sv[1], ri, sv))
            end
            if length(routes) < formulation.n_vehicles
                sv = _darp_seed_serve(rd[r], ctx.start_station_idx, 0.0, ctx)
                sv !== nothing && (best === nothing || sv[1] < best[1] - 1e-12) && (best = (sv[1], 0, sv))
            end
            best === nothing && continue
            _, ri, (_, board, drop, j, k) = best
            if ri == 0
                push!(routes, (ctx.start_station_idx, 0.0, DARPRouteEvent[]))
                ri = length(routes)
            end
            evs = routes[ri][3]
            push!(evs, DARPRouteEvent(r, j, :pickup, board), DARPRouteEvent(r, k, :dropoff, drop))
            routes[ri] = (k, drop, evs)
        end
        for (_, _, evs) in routes
            push!(columns, _darp_seed_column(s, evs, rd, ctx, formulation))
        end
        for r in order
            sv = _darp_seed_serve(rd[r], ctx.start_station_idx, 0.0, ctx)
            sv === nothing && continue
            _, board, drop, j, k = sv
            push!(columns, _darp_seed_column(s, [DARPRouteEvent(r, j, :pickup, board),
                                                 DARPRouteEvent(r, k, :dropoff, drop)], rd, ctx, formulation))
        end
    end
    return columns
end
