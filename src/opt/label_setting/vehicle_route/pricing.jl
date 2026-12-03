"""
The pricing interface of the DARP formulations' route pricer: the settings of one call, the result,
and the entry point. The pricer only searches the route universe the formulation defines (the
one `enumerate_darp_route_columns` builds), so its answer is the master's minimum reduced cost
over that universe.

A rider's reward for boarding at `j` and alighting at `k` is

    ρ[r, j, k] = π_r - (walk_cost_weight * pax_r * walk(o_r, j) - μ_{r,j}) - (walk_cost_weight * pax_r * walk(k, d_r) - μ_{r,k})

(`π` coverage dual >= 0, `μ` linking duals <= 0), and a route's reduced cost is
`travel cost - Σ_r max(0, best feasible ρ[r, ., .]) - fleet_dual`, the master's reduced cost of
the column (route, its served riders at their stations).
"""

export DARPPricingResult, price_darp_routes

"""
    DARPPricingSettings(; time_limit_sec=Inf, retime_time_limit_sec=10.0, beam_width=0,
                        beam_bucket_s=60.0, log_calls=false, compensated_dominance=true)

One call's settings (built by the column-generation hooks from `CGPricingConfig`).
`beam_width = 0` is the exact search; `beam_width > 0` a heuristic beam search on the same label
(per stop and per `beam_bucket_s` of arrival time at most `beam_width` labels expanded): real
columns, no bound, never certifies. `compensated_dominance = false` replaces the capped
dominance test by conventional dominance (item by item; `door_to_door/README.md`): the same
optimum, fewer labels discarded.
"""
struct DARPPricingSettings
    time_limit_sec::Float64
    retime_time_limit_sec::Float64
    beam_width::Int
    beam_bucket_s::Float64
    log_calls::Bool
    compensated_dominance::Bool

    function DARPPricingSettings(; time_limit_sec::Real=Inf, retime_time_limit_sec::Real=10.0, beam_width::Integer=0,
                                 beam_bucket_s::Real=60.0, log_calls::Bool=false, compensated_dominance::Bool=true)
        time_limit_sec > 0 || throw(ArgumentError("time_limit_sec must be positive"))
        retime_time_limit_sec > 0 || throw(ArgumentError("retime_time_limit_sec must be positive"))
        beam_width >= 0 || throw(ArgumentError("beam_width must be >= 0 (0 = the exact search)"))
        beam_bucket_s > 0 || throw(ArgumentError("beam_bucket_s must be positive"))
        new(Float64(time_limit_sec), Float64(retime_time_limit_sec), Int(beam_width), Float64(beam_bucket_s), log_calls,
            compensated_dominance)
    end
end

"""
    DARPPricingResult

- `status`: `:optimal` (search exhausted: `reduced_cost` is the minimum over the route universe) or
  `:time_limit` (best found, not certified; every beam-search call)
- `reduced_cost`: of the best route found; the empty route (`-fleet_dual`) is a candidate, so this is
  never above `-fleet_dual`
- `reduced_cost_bound`: a lower bound on the minimum when `status == :optimal` or
  `statistics["bound_valid"]`; the best column's reduced cost otherwise
- `column`: the best route (`nothing` when the empty route is best); `columns`: every harvested
  improving route, re-timed, best first, one per rider set
- `statistics`: label counts, timings, the call's outcome
"""
struct DARPPricingResult
    status::Symbol
    reduced_cost::Float64
    reduced_cost_bound::Float64
    column::Union{Nothing, DARPRouteColumn}
    columns::Vector{DARPRouteColumn}
    statistics::Dict{String, Any}
end

"""Is the result's `reduced_cost_bound` a valid lower bound (an exhausted search or an explicit valid bound)?"""
_darp_bound_valid(res::DARPPricingResult) =
    res.status === :optimal || get(res.statistics, "bound_valid", false) === true

"""
    price_darp_routes(problem, formulation, mapping, s, duals; settings=DARPPricingSettings())
        -> DARPPricingResult

Minimum-reduced-cost route of scenario `s` under `duals::DARPDuals` (rider indices as in
`mapping.riders[s]`), by the door-to-door-only search. Refuses formulations with a ride-time limit
(there is none in the DARP formulations).
"""
function price_darp_routes(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, mapping::DARPRouteMap,
                           s::Int, duals::DARPDuals; settings::DARPPricingSettings=DARPPricingSettings())
    length(duals.coverage) == length(mapping.riders[s]) ||
        throw(ArgumentError("need one coverage dual per rider of scenario $s"))
    return _price_door_to_door_only(problem, formulation, mapping, s, duals, settings)
end
