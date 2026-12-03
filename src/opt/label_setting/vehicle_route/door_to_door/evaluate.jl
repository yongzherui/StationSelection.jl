# The independent oracle of the door-to-door-only search on a given route. See README.md.

export evaluate_door_to_door_route

"""
    evaluate_door_to_door_route(dd, route) -> (travel_cost, reward, reduced_cost)

Independent oracle of the door-to-door-only search on its own route `[(vertex, drive, arrival), ...]` (from the start
vertex at time 0; the departure from visit `h` is the arrival at `h + 1` minus the drive): a rider can board at every
visit of one of its pickup stops that arrives by its pickup deadline (the rider's, not the one the search cuts by (A4):
so it also checks that the cut loses nothing) and leaves after its walk arrival, and every rider gets its best pair
over such a visit and a later visit of one of its drop-off stops by the deadline (under (A3), which
`_door_to_door_data` checks, never a stop it can board at). It keeps every stop a rider can board at, not one best
pickup: so it also checks that the best pickup is all the label needs. Prizes are computed from the duals and walking
costs, not read from the pair table. The search never credits a rider more than the oracle does (its best pickup is
one of the stops the oracle keeps), so the total checked in `accept.jl` checks every rider.
"""
function evaluate_door_to_door_route(dd::DoorToDoorData, route::AbstractVector{<:Tuple{Int, <:Real, <:Real}})
    base = dd.base
    isempty(route) && throw(ArgumentError("empty route"))
    (route[1][1] == base.start_vertex && abs(route[1][2]) <= 1e-9 && abs(route[1][3]) <= 1e-9) ||
        throw(ArgumentError("route must start at the start vertex at time 0"))
    n = length(route)
    travel = 0.0
    dep = zeros(n)
    for h in 2:n
        (v, c, t), (k, c2, t2) = route[h - 1], route[h]
        (k != v && base.is_stop[k]) || throw(ArgumentError("visit $h: consecutive stops must differ and be stops"))
        abs(c2 - (c + base.drive[v, k])) <= 1e-7 || throw(ArgumentError("visit $h: C must be cumulative drive times"))
        t2 >= t + base.drive[v, k] - 1e-7 || throw(ArgumentError("visit $h: arrival earlier than the drive allows"))
        dep[h - 1] = t2 - base.drive[v, k]
        travel += base.cost[v, k]
    end
    can_board = falses(length(base.pick_rider))      # per option: the rider could board at a visit so far
    best = zeros(length(base.rider_index))
    for h in 1:n
        (v, _, T) = route[h]
        if h >= 2
            for (p, at) in dd.drops_here[v]
                T <= dd.drop_deadline[p][at] + _DEP_TOL || continue
                for q in dd.options_of[p]
                    can_board[q] || continue
                    ρ = dd.dual[p] - dd.access_cost[q] - dd.drop_cost[p][at]
                    ρ > best[p] && (best[p] = ρ)
                end
            end
        end
        if h < n
            for q in base.picks_at[v]
                (T <= base.pick_late[q] + _DEP_TOL && base.pick_early[q] <= dep[h] + _DEP_TOL) && (can_board[q] = true)
            end
        end
    end
    reward = sum(best)
    return (travel_cost=travel, reward=reward, reduced_cost=travel - reward - base.fleet_dual)
end
