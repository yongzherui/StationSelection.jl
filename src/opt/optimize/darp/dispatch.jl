"""
`CGSolver` hooks for `DARPRouteMap` (see `opt/solvers/cg/hooks.jl`).

Each iteration prices with the beam searches of `CGPricingConfig.beam_widths` in turn (default
4, 16; heuristics, no bound); the first that finds an improving column prices the iteration.
Only when none does, the exact search runs, the round's budget split across scenarios; only an
exact round can set `:label_setting_pricing_exhausted` (the loop's certificate). Every round
prices the scenarios on all Julia threads (`julia --threads`), as Joint LAR's pricer does
(`label_setting/round.jl`); `_darp_pricing_round` gives the budget rule. A certifying
re-price (budget above `pricing_time_limit_sec`) skips the beams: they already failed on these
duals. Every exact round whose scenario bounds are all valid updates the Lagrangian bound
`z + n_vehicles x Σ_s min(0, min reduced cost_s)` (each scenario's columns sum to at most
`n_vehicles` by the fleet row), kept in `mapping.cg` and reported as `cg_lp_lower_bound`.
"""

function extract_duals(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model)
    cov = m[:darp_coverage]
    fleet = m[:darp_fleet]
    link = m[:darp_link]
    choice = m[:darp_choice]
    duals = DARPDuals[]
    for s in eachindex(mapping.riders)
        π = [dual(cov[s][r]) for r in eachindex(mapping.riders[s])]
        μ = Dict{Tuple{Int, Int}, Float64}()
        for r in eachindex(mapping.riders[s]), j in mapping.link_stations[s][r]
            d = dual(link[(s, r, j)])
            d == 0.0 || (μ[(r, j)] = d)
        end
        # station-choice rows: a column has coefficient 1 in row (s, r, n) iff it boards or alights r at a station of
        # the row's `farther` list, so the row's dual is a cost of that (rider, station), added to its linking dual
        for r in eachindex(mapping.riders[s]), (n, row) in enumerate(mapping.choice_rows[s][r])
            d = dual(choice[(s, r, n)])
            d == 0.0 && continue
            for j in row.farther
                μ[(r, j)] = get(μ, (r, j), 0.0) + d
            end
        end
        push!(duals, DARPDuals(π, μ, dual(fleet[s])))
    end
    return duals
end

"""
One pricing round over every scenario at `beam_width` (0 = exact). Returns the improving columns
(best first) and `(min_rc, all_exact, bound_valid, calls, workers)`.

The scenarios are priced concurrently, as Joint LAR's pricer does (`label_setting/round.jl`):
`workers = min(Threads.nthreads(), scenarios to price)` tasks each take the next scenario from a
shared counter (DARPVCC.jl's work queue), so a hard scenario holds one thread while the others
move on. A call's budget is the round's remaining wall time x `min(1, workers / scenarios not yet
started)`: no call runs past the round's `time_limit_sec`, every scenario gets at least its share
of what is left, and slack left by fast scenarios goes to the later ones. With one thread this is
the serial rule (the remainder re-divided equally before each scenario); with at least as many
threads as scenarios every scenario gets the whole round, as in Joint LAR. The results are
assembled in scenario order, so the columns and records do not depend on which thread priced what.
"""
function _darp_pricing_round(problem, formulation, mapping::DARPRouteMap, duals::Vector{DARPDuals}, solver::CGSolver,
                             time_limit_sec::Real, beam_width::Int, settings)
    S = length(mapping.riders)
    deadline = time() + time_limit_sec
    todo = [s for s in 1:S if length(mapping.unservable[s]) < length(mapping.riders[s])]
    results = Vector{Union{Nothing, DARPPricingResult}}(nothing, S)
    workers = max(1, min(Threads.nthreads(), length(todo)))
    next = Threads.Atomic{Int}(1)
    function work()
        while true
            i = Threads.atomic_add!(next, 1)
            i > length(todo) && return nothing
            s = todo[i]
            budget = max(1e-3, (deadline - time()) * min(1.0, workers / (length(todo) - i + 1)))
            call = DARPPricingSettings(time_limit_sec=budget, retime_time_limit_sec=settings.retime_time_limit_sec,
                                       beam_width=beam_width, beam_bucket_s=settings.beam_bucket_s,
                                       compensated_dominance=settings.compensated_dominance)
            results[s] = price_darp_routes(problem, formulation, mapping, s, duals[s]; settings=call)
        end
    end
    if workers == 1
        work()
    else
        @sync for _ in 1:workers
            Threads.@spawn work()
        end
    end
    candidates = Tuple{Float64, DARPRouteColumn}[]
    min_rc = Float64[]
    all_exact = true
    bound_valid = true
    calls = NamedTuple[]
    for s in 1:S
        res = results[s]
        if res === nothing    # every rider unservable: only the empty route
            push!(min_rc, -duals[s].fleet)
            continue
        end
        push!(min_rc, res.reduced_cost_bound)
        all_exact &= res.status === :optimal
        bound_valid &= _darp_bound_valid(res)
        for c in res.columns
            rc = darp_column_reduced_cost(c, duals[s])
            rc < -solver.reduced_cost_tol && push!(candidates, (rc, c))
        end
        st = res.statistics
        push!(calls, (scenario=s, status=res.status, outcome=st["pricing_outcome"], reduced_cost=res.reduced_cost,
                      bound=res.reduced_cost_bound, columns=length(res.columns), labels=st["generated"],
                      expanded=st["expanded"], peak_frontier=st["peak_frontier"], sec=st["total_sec"],
                      certificate_ok=st["certificate_ok"]))
    end
    sort!(candidates; by=first)
    return [c for (_, c) in candidates], (min_rc=min_rc, all_exact=all_exact, bound_valid=bound_valid, calls=calls,
                                          workers=workers)
end

function _darp_record_round!(mapping::DARPRouteMap, solver::CGSolver, kind::String, beam_width::Int, z::Float64,
                             columns, info, sec::Float64, n_vehicles::Int)
    lb = info.bound_valid && kind == "exact" ?
        z + n_vehicles * sum(min(0.0, rc) for rc in info.min_rc; init=0.0) : NaN
    isnan(lb) || (mapping.cg.lagrangian_bound = max(mapping.cg.lagrangian_bound, lb))
    row = (round=length(mapping.cg.rounds) + 1, kind=kind, beam_width=beam_width, master_objective=z,
           columns=length(columns), all_exact=info.all_exact, bound_valid=info.bound_valid,
           min_rc=minimum(info.min_rc; init=0.0), lagrangian_bound=lb, best_lagrangian_bound=mapping.cg.lagrangian_bound,
           sec=sec, workers=info.workers, calls=info.calls)
    push!(mapping.cg.rounds, row)
    if !solver.config.silent
        println(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), " DARP pricing round $(row.round) ($kind",
                beam_width > 0 ? " $beam_width" : "", "): master ", @sprintf("%.4f", z), ", ", length(columns),
                " columns, min rc ", @sprintf("%.4f", row.min_rc), info.all_exact ? ", exhausted" : "",
                isnan(lb) ? "" : @sprintf(", bound %.4f (best %.4f)", lb, mapping.cg.lagrangian_bound),
                @sprintf(", %.2f s", sec),
                info.workers > 1 ? @sprintf(" on %d threads (searches %.1f s)", info.workers,
                                            sum(c.sec for c in info.calls; init=0.0)) : "",
                ", pool $(length(mapping.columns))")
        flush(stdout)
    end
    return nothing
end

function price_columns(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model, duals, solver::CGSolver;
                       time_limit_sec::Real=solver.pricing_time_limit_sec)
    problem = m[:darp_problem]::StationSelectionProblem
    formulation = m[:darp_formulation]::AbstractDARPFormulation
    settings = m[:darp_settings]
    z = objective_value(m)
    certifying = time_limit_sec > solver.pricing_time_limit_sec + 1e-9
    if !certifying
        for w in settings.beam_widths
            t0 = time()
            columns, info = _darp_pricing_round(problem, formulation, mapping, duals, solver, time_limit_sec, w, settings)
            mapping.cg.beam_rounds += 1
            _darp_record_round!(mapping, solver, "beam", w, z, columns, info, time() - t0, formulation.n_vehicles)
            if !isempty(columns)
                m[:label_setting_pricing_exhausted] = false
                return columns
            end
        end
    end
    t0 = time()
    columns, info = _darp_pricing_round(problem, formulation, mapping, duals, solver, time_limit_sec, 0, settings)
    mapping.cg.exact_rounds += 1
    m[:label_setting_pricing_exhausted] = info.all_exact
    _darp_record_round!(mapping, solver, "exact", 0, z, columns, info, time() - t0, formulation.n_vehicles)
    return columns
end

function add_columns!(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model, columns)::Int
    ids = add_darp_route_columns!(mapping, collect(DARPRouteColumn, columns))
    _darp_add_columns_to_master!(m, mapping, ids)
    return length(ids)
end

"""The master in its true domain (`y`, `θ` binary) over the whole pool: the restricted master heuristic."""
function integer_recovery_build(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model)::BuildResult
    problem = m[:darp_problem]::StationSelectionProblem
    formulation = m[:darp_formulation]::AbstractDARPFormulation
    mip = _darp_master(problem, formulation, mapping; relax=false)
    _darp_stash!(mip, problem, formulation, m[:darp_settings])
    return BuildResult(mip, mapping, nothing, _darp_counts(mip, mapping), build_result.metadata)
end

function cg_extra_metadata(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model)
    rec = mapping.cg
    # the LP's station values (read before integer recovery replaces the model): station id => y, y > 0 only
    y = m[:y]
    lp_y = has_values(m) ? Dict(mapping.array_idx_to_station_id[j] => value(y[j]) for j in eachindex(y) if value(y[j]) > 1e-9) :
        Dict{Int, Float64}()
    return Dict{String, Any}(
        "darp_lp_station_values" => lp_y,
        "cg_lp_lower_bound" => rec.lagrangian_bound,
        "darp_seed_columns" => rec.seed_columns,
        "darp_beam_rounds" => rec.beam_rounds,
        "darp_exact_rounds" => rec.exact_rounds,
        "darp_pool_columns" => length(mapping.columns),
        "darp_pricing_rounds" => copy(rec.rounds),
        "darp_dominance" => m[:darp_settings].compensated_dominance ? "capped" : "conventional",
    )
end
