"""
`CGSolver.recourse_column_recovery` for the DARP formulations (`AbstractDARPFormulation` on a `DARPRouteMap`; owner
2026-12-03; the hooks in `opt/solvers/cg/hooks.jl`). The first stage is a station set: one block of the master LP's y
(`_recourse_station_block`), taken as it is (a rider with no pair inside it is rejected at the rejection penalty, so
every k-set has a recourse). Its recourse is `darp_station_set_recourse`: the same formulation with the candidates
restricted to the set and k = |set|, solved by the fixed-set `CGSolver` of `RecourseColumnRecovery` (the offline
DARP on that set).

Its columns carry over as they are: a DARP column names stations by data index and riders by their index in the
scenario's request order, both independent of the candidate set (`DARPRouteMap`), and under (A3) a station's side for
a rider depends on walks only. `add_darp_route_columns!` de-duplicates them against the pool and numbers them anew.
"""

recourse_column_recovery_check(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model, rcr) = nothing

"""
On by default (owner 2026-12-03, `CGSolver(recourse_column_recovery = true)`): the A/B's settings
(`default_recourse_column_recovery`) when the solve recovers an integer solution (the added columns serve the
integer recovery; they leave a certified LP as it is) and the station set is free: more candidates than k. A fixed
set (`darp_station_set_recourse`: candidates = the set, k = |set|) rounds to itself, so it runs without.
"""
function recourse_column_recovery_default(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model, solver)
    free = length(mapping.candidate_indices) > (m[:darp_problem]::StationSelectionProblem).k
    return solver.recover_integer_solution && free ? default_recourse_column_recovery(solver) : nothing
end

function recourse_column_recovery_first_stage(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model)
    k = (m[:darp_problem]::StationSelectionProblem).k
    set = _recourse_station_block(value.(m[:y]), k)
    return length(set) == k ? set : nothing
end

function recourse_column_recovery_solve(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model,
                                        first_stage::AbstractVector{<:Integer}, solver::CGSolver)
    problem = m[:darp_problem]::StationSelectionProblem
    formulation = m[:darp_formulation]::AbstractDARPFormulation
    res = darp_station_set_recourse(problem, formulation, solver, mapping.array_idx_to_station_id[first_stage])
    rm = res.model
    integer = !Bool(rm[:darp_relaxed]) && has_values(rm) && res.objective_value !== nothing
    solution = DARPRouteColumn[]
    if integer
        for (v, id) in zip(rm[:darp_theta], rm[:darp_theta_column])
            value(v) > 0.5 && push!(solution, res.mapping.columns[id])
        end
    end
    md = res.metadata
    return (value=integer ? Float64(res.objective_value) : Inf,
            lp=Float64(get(md, "cg_lp_objective_value", NaN)), converged=Bool(get(md, "cg_converged", false)),
            stop=string(get(md, "cg_stop_reason", "")), columns=copy(res.mapping.columns), solution=solution)
end

"""
The recovery MIP's start: `y` = 1 on the set (0 on the other free stations), `θ` = 1 on the pool columns equal to the
solution's (`_darp_column_key`), 0 on the rest; the unserved slacks left to the solver.
"""
function recourse_column_recovery_start!(build_result::BuildResult, mapping::DARPRouteMap, m::JuMP.Model,
                                         first_stage, solution)
    keys_used = Set(_darp_column_key(c) for c in solution)
    found = 0
    for (v, id) in zip(m[:darp_theta], m[:darp_theta_column])
        use = _darp_column_key(mapping.columns[id]) in keys_used
        found += use
        set_start_value(v, use ? 1.0 : 0.0)
    end
    if found != length(keys_used)
        @warn "recourse column recovery: $(length(keys_used) - found) column(s) of the best fixed-set solution are " *
              "not in the pool; the integer recovery runs without a start"
        foreach(v -> set_start_value(v, nothing), m[:darp_theta])
        return nothing
    end
    y = m[:y]
    open_station = falses(length(y))
    open_station[first_stage] .= true
    for j in eachindex(y)
        is_fixed(y[j]) || set_start_value(y[j], open_station[j] ? 1.0 : 0.0)
    end
    return nothing
end
