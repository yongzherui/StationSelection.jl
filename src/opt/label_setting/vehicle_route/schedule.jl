"""
Timing of one vehicle's event sequence under `DARPFormulation`'s guarantees: does SOME timing
satisfy them, and what is the earliest one? The vehicle may stand still at any time.

With no ride-time limit every guarantee is a lower bound on a pickup (the rider walks there
first) or an upper bound (pickup deadline, drop-off deadline, the horizon for a travel event),
so serving every event as early as possible is the earliest timing and is feasible iff any
timing is (DARPVCC.jl's `schedule.jl` needs a fixed point only for the ride-time limit):

- travel:   t_1 >= drive(start, s_1);  t_{i+1} >= t_i + drive(s_i, s_{i+1})
- pickup of r at a:   release_r + walk(o_r, a) <= t <= release_r + pickup deadline
- drop-off of r at e:  t <= latest_arrival_r - walk(e, d_r)    (door-to-door limit)
- travel event (nobody served): t <= `ctx.horizon_s`

Adding events only adds constraints, so an infeasible prefix has no feasible extension.
"""

"""
    DARPRouteContext(problem, formulation, mapping; scenario)

Per-scenario constants of the enumeration, re-timing and the timing check: drive and walking
matrices (compact station indices), the start station, the weights, `horizon_s` (no travel event
after the last door-to-door deadline).
"""
struct DARPRouteContext
    drive_time_s::Matrix{Float64}
    walking_time_s::Matrix{Float64}
    start_station_idx::Int
    drive_time_weight::Float64
    walk_cost_weight::Float64
    horizon_s::Float64
end

function DARPRouteContext(problem::StationSelectionProblem, formulation::DARPFormulation, mapping::DARPRouteMap;
                          scenario::Int=1)
    d = problem.data
    rd = isempty(mapping.riders) ? DARPRider[] : mapping.riders[scenario]
    horizon = maximum((r.latest_arrival_s for r in rd); init=0.0)
    return DARPRouteContext(d.routing_costs, d.walking_costs, mapping.start_station_idx,
                            formulation.drive_time_weight, formulation.walk_cost_weight, horizon)
end

"""
    _darp_schedule_earliest!(times, stations, riders_seq, is_pickup, rd, ctx; is_travel=nothing) -> Bool

The earliest timing of the event sequence into `times` (resized); `false` when none exists.
`riders_seq[i]` is ignored for a travel event (`is_travel[i]`).
"""
function _darp_schedule_earliest!(times::Vector{Float64}, stations::Vector{Int}, riders_seq::Vector{Int},
                                  is_pickup::AbstractVector{Bool}, rd::Vector{DARPRider}, ctx::DARPRouteContext;
                                  is_travel::Union{Nothing, AbstractVector{Bool}}=nothing)::Bool
    n = length(stations)
    resize!(times, n)
    tol = 1e-6
    T = ctx.drive_time_s
    W = ctx.walking_time_s
    prev = ctx.start_station_idx
    t = 0.0
    @inbounds for i in 1:n
        st = stations[i]
        t += st == prev ? 0.0 : T[prev, st]
        prev = st
        if is_travel !== nothing && is_travel[i]
            t <= ctx.horizon_s + tol || return false
        else
            r = rd[riders_seq[i]]
            if is_pickup[i]
                t = max(t, r.release_s + W[r.origin_idx, st])
                t <= r.latest_board_s + tol || return false
            else
                t <= r.latest_arrival_s - W[st, r.dest_idx] + tol || return false
            end
        end
        times[i] = t
    end
    return true
end
