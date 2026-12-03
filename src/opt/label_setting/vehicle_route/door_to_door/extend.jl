# The door-to-door-only label's children: the departures from a stop and the moves to the next one. See README.md.

"""
Next-station filter (metric drive times only): is a move to stop `k`, arriving at `arrival` with `leaving` (the riders'
states as the vehicle leaves), useful? Yes if a rider completes a pair at `k` or could take `k` as a cheaper best
pickup; otherwise the visit can be shortcut.
"""
function _door_useful_move(dd::DoorToDoorData, leaving::Vector{DoorRider}, k::Int, arrival::Float64)::Bool
    @inbounds for (p, at) in dd.drops_here[k]
        _door_completed_pair(dd, p, leaving[p], at, arrival) != 0 && return true
    end
    @inbounds for q in dd.base.picks_at[k]
        _door_improves_pickup(dd, q, arrival, leaving) && return true
    end
    return false
end

"""
The child of `L` at stop `k`, leaving `L.vertex` at `departure` with `leaving` (the riders' states after the departure's
best pickups): `(drive, arrival, cost, travel, riders)`, the pairs completed at `k` made (on a copy of `leaving`).
"""
function _door_child(dd::DoorToDoorData, L::DoorLabel, departure::Float64, leaving::Vector{DoorRider}, k::Int)
    base = dd.base
    τ = base.drive[L.vertex, k]
    arrival = departure + τ
    riders = copy(leaving)
    gain = _door_complete_pairs!(riders, dd, k, arrival)
    arc_cost = base.cost[L.vertex, k]
    return L.drive + τ, arrival, L.cost + arc_cost - gain, L.travel + arc_cost, riders
end

"""
The children of `L`, handed to `emit(k, departure, leaving, parent)` (`leaving`, the riders' states as the vehicle
leaves, is shared by the children of one departure: `_door_child` copies it). The vehicle leaves at its arrival,
or later only to let one more rider board who would take this stop as a cheaper best pickup: at that rider's walk
arrival. A later departure where no best pickup changed is dominated by the earlier one and skipped. Per departure one
move to every other stop reachable by the last drop-off deadline (and useful, under the next-station filter `filt`).
"""
function _door_expand!(emit, dd::DoorToDoorData, L::DoorLabel, id::Int, filt::Bool, stats::DepartureSearchStats)
    base = dd.base
    v = L.vertex
    boarding = [q for q in base.picks_at[v] if _door_improves_pickup(dd, q, L.arrival, L.riders)]
    sort!(boarding; by=q -> base.pick_early[q])     # in the order the riders walk in
    leaving = copy(L.riders)
    i = 1
    n = length(boarding)
    departure = L.arrival
    while true
        changed = false
        @inbounds while i <= n && base.pick_early[boarding[i]] <= departure + _DEP_TOL
            changed |= _door_take_best_pickup!(leaving, dd, boarding[i])
            i += 1
        end
        if departure == L.arrival || changed
            stats.departures += 1
            for k in 1:base.n_vertices
                (k == v || !base.is_stop[k]) && continue
                arrival = departure + base.drive[v, k]
                arrival <= dd.horizon + _DEP_TOL || continue
                if filt && !_door_useful_move(dd, leaving, k, arrival)
                    stats.moves_skipped += 1
                    continue
                end
                emit(k, departure, leaving, id)
            end
        else
            stats.departures_skipped += 1           # no best pickup changed: dominated by the earlier departure
        end
        i > n && break
        departure = base.pick_early[boarding[i]]    # wait for the next rider to walk in
    end
    return nothing
end
