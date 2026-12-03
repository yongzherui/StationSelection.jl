# The door-to-door-only pricing call. See README.md.

"""
One pricing call: the search; its value checked against the oracle on its own route; the winning
stop sequence re-timed (`retime.jl`), which must keep all its credited reward (the search's
schedules are real: `statistics["certificate_ok"]`); the harvest re-timed into columns. Finished:
`status = :optimal`, `reduced_cost_bound` = the minimum. Time limit: `status = :time_limit`, and
`reduced_cost_bound` = `min(best, open bound) - fleet_dual`, still a valid bound
(`statistics["bound_valid"]`). With `beam_width > 0` a HEURISTIC call: real columns, `status =
:time_limit`, no bound (`statistics["bound_valid"] = false`, `pricing_outcome = "heuristic"`).
"""
function _price_door_to_door_only(problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                                  mapping::DARPRouteMap, s::Int, duals::DARPDuals, settings::DARPPricingSettings)
    t0 = time()
    fleet_dual = duals.fleet
    base = _darp_pricing_data(problem, formulation, mapping, s, duals)
    dd = _door_to_door_data(base, duals)
    ctx = DARPRouteContext(problem, formulation, mapping; scenario=s)
    res = _door_search(dd, settings)
    ev = evaluate_door_to_door_route(dd, res.route)
    abs((ev.travel_cost - ev.reward) - res.best_g) <= 1e-6 * max(1.0, abs(res.best_g)) ||
        error("door_to_door_only pricing: search value $(res.best_g) != oracle value $(ev.travel_cost - ev.reward) " *
              "on its own route")
    heuristic = settings.beam_width > 0
    source = heuristic ? "beam" : "exact"
    to_seq = route -> [(v, c) for (v, c, _) in route]
    seq = to_seq(res.route)
    credited = _seq_travel(base, seq) - res.best_g
    tc = time()
    _, reward, _, cert_status = _retime_route(base, problem, formulation, mapping, ctx, seq,
                                              settings.retime_time_limit_sec; source=source)
    certificate_sec = time() - tc
    certificate_ok = reward >= credited - 1e-6 * max(1.0, abs(credited))
    tally = (retimed=Ref(0), skipped=Ref(0), loss=Ref(0.0), counts=Dict{Symbol, Int}())
    by_riders = Dict{Vector{Int}, Tuple{Float64, DARPRouteColumn}}()
    tr = time()
    _retime_harvest!(by_riders, base, problem, formulation, mapping, ctx, res, to_seq, duals, settings, t0, tally, source)
    retime_sec = time() - tr
    ranked = sort!(collect(values(by_riders)); by=first)
    columns = [c for (rc, c) in ranked if rc < -1e-9]
    best_rc, best_col = isempty(ranked) || ranked[1][1] >= -fleet_dual ? (-fleet_dual, nothing) : ranked[1]
    bound = heuristic ? -Inf : min(res.best_g, res.open_bound)    # Inf open bound when the exact search finished
    reduced_bound = isfinite(bound) ? min(bound - fleet_dual, best_rc) : best_rc
    st = res.statistics
    st["retimed"] = tally.retimed[]
    st["retime_skipped"] = tally.skipped[]
    st["retime_sec"] = retime_sec
    st["retime_reward_net_loss"] = tally.loss[]
    for (k, v) in tally.counts
        st["retime_" * string(k)] = v
    end
    st["certificate_sec"] = certificate_sec
    st["certificate_ok"] = certificate_ok
    st["certificate_status"] = string(cert_status)
    st["pricing_exact"] = !heuristic && res.status === :optimal && certificate_ok
    st["bound_valid"] = isfinite(bound)
    improving = best_rc < -1e-9
    # finished: an improving column, or none exists; a negative minimum without an improving re-timed column would be a
    # re-timing failure (certificate lost reward): inconclusive
    st["pricing_outcome"] = heuristic ? "heuristic" : improving ? "columns_found" :
        res.status !== :optimal ? "time_limit" :
        res.best_g - fleet_dual >= -1e-9 ? "no_improving_column" : "inconclusive"
    st["call_stop"] = string(res.status)
    st["total_sec"] = time() - t0
    if settings.log_calls
        println(heuristic ? "    door-to-door-only beam pricing call (width $(settings.beam_width)): " :
                            "    door-to-door-only pricing call: ",
                "scenario $s, $(round(st["total_sec"]; digits=2)) s, search $(res.status) ",
                "($(st["generated"]) labels, $(st["expanded"]) expanded, $(st["dominated"]) dominated, ",
                "$(st["pruned_by_bound"]) pruned), min rc $(round(res.best_g - fleet_dual; digits=4)), bound ",
                isfinite(bound) ? round(bound - fleet_dual; digits=4) : "none",
                ", certificate $(certificate_ok ? "ok" : "LOST REWARD") ($(cert_status)), columns $(length(columns))")
        flush(stdout)
    end
    status = heuristic ? :time_limit : res.status
    return DARPPricingResult(status, best_rc, reduced_bound, best_col, columns, st)
end
