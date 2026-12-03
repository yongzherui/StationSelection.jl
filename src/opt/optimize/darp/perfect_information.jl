"""
Solving `PerfectInformationFormulation`: every scenario alone as a one-scenario DARP formulation (`formulation.darp`), added up.
With a `y_s` per scenario the scenarios share no variable and no row, so this IS the model's
optimum (no decomposition error); it is also why there is no `build_model` for it.
"""

export PerfectInformationResult, restrict_scenarios, perfect_information_plan, perfect_information_scenario_table

"""
    PerfectInformationResult

What `run_opt(problem, ::PerfectInformationFormulation, solver)` returns. Scenario `s` of `problem` is
`scenario_problems[s]` (the same problem with only that scenario), solved as `formulation.darp`
into `scenario_results[s]`, an ordinary `OptResult` (`darp_plan`, `darp_selected_station_ids`
and `verify_darp_plan` apply to it with `scenario_problems[s]`).

- `objective_value`: Σ_s of the scenario objectives (each an integer plan's MIP objective when the
  solver recovers one, else the LP); `nothing` if a scenario has none.
- `lower_bound`: Σ_s of the scenario bounds: the LP when pricing exhausted (`cg_converged`), else
  the Lagrangian bound (`cg_lp_lower_bound`); the MIP's best bound under `DirectMIPSolver`.
  A valid lower bound on the model's optimum, hence on every single set's recourse.
- `station_ids[s]`: the `k` stations of scenario `s`'s plan (`nothing` without an integer plan).
- `termination_status`: the worst scenario status (`SOLVE_OPTIMAL` only if every scenario is).
- `runtime_sec`: wall time of all scenarios.
"""
struct PerfectInformationResult
    termination_status::SolveStatus
    objective_value::Union{Nothing, Float64}
    lower_bound::Float64
    station_ids::Vector{Union{Nothing, Vector{Int}}}
    scenario_problems::Vector{StationSelectionProblem}
    scenario_results::Vector{OptResult}
    runtime_sec::Float64
end

"""
    restrict_scenarios(data, scenario_indices) -> StationSelectionData

A copy of `data` with only the scenarios `scenario_indices` (in that order); stations and costs
shared.
"""
function restrict_scenarios(data::StationSelectionData, scenario_indices::AbstractVector{<:Integer})::StationSelectionData
    all(i -> 1 <= i <= length(data.scenarios), scenario_indices) ||
        throw(ArgumentError("scenario indices $(scenario_indices) outside 1:$(length(data.scenarios))"))
    return StationSelectionData(data.stations, data.n_stations, data.station_id_to_array_idx,
                                data.array_idx_to_station_id, data.walking_costs, data.routing_costs,
                                data.scenarios[scenario_indices])
end

"""A scenario result's lower bound on its own optimum (see `PerfectInformationResult.lower_bound`)."""
function _perfect_information_scenario_bound(r::OptResult)::Float64
    md = r.metadata
    if haskey(md, "cg_converged")
        md["cg_converged"] || return get(md, "cg_lp_lower_bound", -Inf)
        return get(md, "cg_lp_objective_value", something(r.objective_value, -Inf))
    end
    r.termination_status in (SOLVE_OPTIMAL, SOLVE_FEASIBLE) || return -Inf
    return JuMP.objective_bound(r.model)
end

"""
    run_opt(problem::StationSelectionProblem, formulation::PerfectInformationFormulation, solver)
        -> PerfectInformationResult

Solve every scenario of `problem` alone, as `formulation.darp` with `solver`
(`CGSolver`, or `DirectMIPSolver` on tiny instances), and add them up. Logs one line per scenario
unless `solver.config.silent`.
"""
function run_opt(problem::StationSelectionProblem, formulation::PerfectInformationFormulation,
                 solver::AbstractSolver)::PerfectInformationResult
    t0 = time()
    data = problem.data
    S = length(data.scenarios)
    S >= 1 || throw(ArgumentError("PerfectInformationFormulation needs at least one scenario"))
    loud = !solver.config.silent
    problems = StationSelectionProblem[]
    results = OptResult[]
    sets = Union{Nothing, Vector{Int}}[]
    for s in 1:S
        p = StationSelectionProblem(restrict_scenarios(data, [s]), problem.k; walking_limit_s=problem.walking_limit_s,
                                    door_to_door_limit_ratio=problem.door_to_door_limit_ratio)
        t1 = time()
        r = run_opt(p, formulation.darp, solver)
        integer = r.objective_value !== nothing && !r.model[:darp_relaxed]
        push!(problems, p)
        push!(results, r)
        push!(sets, integer ? darp_selected_station_ids(r) : nothing)
        if loud
            sc = data.scenarios[s]
            println(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"), " PerfectInformationFormulation scenario $s of $S (",
                    sc.label, ", ", nrow(sc.requests), " requests): ", string(r.termination_status),
                    r.objective_value === nothing ? ", no objective" : @sprintf(", objective %.4f", r.objective_value),
                    @sprintf(", bound %.4f, %.1f s", _perfect_information_scenario_bound(r), time() - t1))
            flush(stdout)
        end
    end
    objective = any(r -> r.objective_value === nothing, results) ? nothing : sum(r -> r.objective_value, results)
    status = maximum(r -> r.termination_status, results)
    return PerfectInformationResult(status, objective, sum(_perfect_information_scenario_bound, results), sets, problems,
                                    results, time() - t0)
end

function build_model(problem::StationSelectionProblem, formulation::PerfectInformationFormulation,
                     solver::AbstractSolver)
    throw(ArgumentError("PerfectInformationFormulation has no single model to build: run_opt solves each scenario " *
                        "alone as its DARP formulation"))
end

"""
    perfect_information_plan(result::PerfectInformationResult) -> (stops::DataFrame, riders::DataFrame)

Every scenario's `darp_plan`, stacked, with `scenario` set to the scenario's index in the original
problem (each scenario's own plan numbers it 1). Needs an integer plan in every scenario.
"""
function perfect_information_plan(result::PerfectInformationResult)
    plans = [darp_plan(r) for r in result.scenario_results]
    for (s, p) in enumerate(plans)
        p.stops.scenario .= s
        p.riders.scenario .= s
    end
    return (stops=reduce(vcat, (p.stops for p in plans)), riders=reduce(vcat, (p.riders for p in plans)))
end

"""
    perfect_information_scenario_table(result::PerfectInformationResult) -> DataFrame

One row per scenario: `scenario, label, requests, status, lp_certified` (`missing` under
`DirectMIPSolver`), `objective, lower_bound, runtime_sec, stations` (space-separated ids, `""`
without an integer plan).
"""
function perfect_information_scenario_table(result::PerfectInformationResult)::DataFrame
    rows = map(enumerate(result.scenario_results)) do (s, r)
        sc = result.scenario_problems[s].data.scenarios[1]
        ids = result.station_ids[s]
        (scenario=s, label=sc.label, requests=nrow(sc.requests), status=string(r.termination_status),
         lp_certified=get(r.metadata, "cg_converged", missing),
         objective=something(r.objective_value, NaN), lower_bound=_perfect_information_scenario_bound(r),
         runtime_sec=r.runtime_sec, stations=ids === nothing ? "" : join(ids, " "))
    end
    return DataFrame(rows)
end
