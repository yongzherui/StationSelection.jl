"""
`build_model` for `StationSelectionProblem` x `AbstractDARPFormulation`, with `CGSolver` (LP master,
greedy initial columns, columns priced by the door-to-door-only label) or `DirectMIPSolver`
(every route enumerated, one MIP; tiny instances). One master constructor serves the CG master,
its integer recovery and the Direct MIP, so the three cannot drift.
"""

"""Beam widths `CGSolver` tries before the exact search when `CGPricingConfig.beam_widths` is `nothing` (DARPVCC's)."""
const DARP_DEFAULT_BEAM_WIDTHS = [4, 16]

"""Budgets of the Direct MIP's enumeration; a truncated enumeration is an error (it would not be a reference)."""
const _DARP_ENUMERATION_MAX_ROUTES = 5_000_000
const _DARP_ENUMERATION_TIME_LIMIT_SEC = 3600.0

"""
The door-to-door-only settings of a `CGPricingConfig`, refusing everything the DARP formulations
cannot honour (another pricer, a warm start, relaxed-cluster settings, the M3 capacity).
"""
function _darp_pricing_settings(pricing::CGPricingConfig)
    mode = something(pricing.mode, :door_to_door_only)
    mode === :door_to_door_only || throw(ArgumentError(
        "the DARP formulations are priced by :door_to_door_only (the default), got pricing mode $(repr(pricing.mode))"))
    isnothing(pricing.warm_start_mode) || throw(ArgumentError("the DARP formulations have no warm-start pricer"))
    isnothing(pricing.relaxed_cluster_count) || throw(ArgumentError("the DARP formulations have no relaxed-cluster pricer"))
    isnothing(pricing.vehicle_capacity) || throw(ArgumentError("the DARP formulations are uncapacitated"))
    return (beam_widths=something(pricing.beam_widths, DARP_DEFAULT_BEAM_WIDTHS), beam_bucket_s=pricing.beam_bucket_s,
            retime_time_limit_sec=pricing.retime_time_limit_sec, compensated_dominance=pricing.compensated_dominance)
end

"""
    _darp_master(problem, formulation, mapping; relax) -> JuMP.Model

The master over `mapping`'s current pool: `y` (binary, or [0,1] when `relax`), the station
limit, `u[s][r] ∈ [0,1]`, coverage, fleet, linking and station-choice rows, every pool column. Stashed on the
model: `:darp_unserved`, `:darp_coverage`, `:darp_fleet`, `:darp_link` (keyed `(s, r, station)`), `:darp_choice`
(keyed `(s, r, n)`, n indexing `mapping.choice_rows[s][r]`), `:darp_theta` and `:darp_theta_column` (pool id of each
θ), `:darp_relaxed`.
"""
function _darp_master(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, mapping::DARPRouteMap;
                      relax::Bool)
    data = problem.data
    m = Model(() -> Gurobi.Optimizer())
    add_station_selection_variables!(m, data; relax_integrality=relax)
    add_station_limit_constraint!(m, data, problem.k)
    y = m[:y]
    S = length(mapping.riders)
    u = [[@variable(m, lower_bound=0.0, upper_bound=1.0, base_name="darp_unserved[$s,$r]")
          for r in eachindex(mapping.riders[s])] for s in 1:S]
    cov = [[@constraint(m, u[s][r] >= 1.0) for r in eachindex(mapping.riders[s])] for s in 1:S]
    fleet = [@constraint(m, AffExpr(0.0) <= Float64(formulation.n_vehicles)) for _ in 1:S]
    link = Dict{Tuple{Int, Int, Int}, ConstraintRef}()
    for s in 1:S, r in eachindex(mapping.riders[s]), j in mapping.link_stations[s][r]
        link[(s, r, j)] = @constraint(m, -y[j] <= 0.0)
    end
    choice = Dict{Tuple{Int, Int, Int}, ConstraintRef}()
    for s in 1:S, r in eachindex(mapping.riders[s]), (n, row) in enumerate(mapping.choice_rows[s][r])
        choice[(s, r, n)] = @constraint(m, y[row.near] + y[row.partner] <= 2.0)
    end
    @objective(m, Min, sum((formulation.rejection_penalty * u[s][r]
                            for s in 1:S for r in eachindex(mapping.riders[s])); init=AffExpr(0.0)))
    m[:darp_unserved] = u
    m[:darp_coverage] = cov
    m[:darp_fleet] = fleet
    m[:darp_link] = link
    m[:darp_choice] = choice
    m[:darp_theta] = VariableRef[]
    m[:darp_theta_column] = Int[]
    m[:darp_relaxed] = relax
    _darp_add_columns_to_master!(m, mapping, eachindex(mapping.columns))
    return m
end

"""Add the pool columns `ids` to the master (θ continuous >= 0 in the LP, binary otherwise)."""
function _darp_add_columns_to_master!(m::JuMP.Model, mapping::DARPRouteMap, ids)
    relax = m[:darp_relaxed]::Bool
    θ = m[:darp_theta]
    cols = m[:darp_theta_column]
    cov = m[:darp_coverage]
    fleet = m[:darp_fleet]
    link = m[:darp_link]
    choice = m[:darp_choice]
    for id in ids
        c = mapping.columns[id]
        s = c.scenario
        v = relax ? @variable(m, lower_bound=0.0, base_name="darp_theta[$id]") :
                    @variable(m, binary=true, base_name="darp_theta[$id]")
        push!(θ, v)
        push!(cols, id)
        set_objective_coefficient(m, v, c.cost)
        set_normalized_coefficient(fleet[s], v, 1.0)
        for (r, j, k) in c.assignments
            set_normalized_coefficient(cov[s][r], v, 1.0)
            set_normalized_coefficient(link[(s, r, j)], v, 1.0)
            set_normalized_coefficient(link[(s, r, k)], v, 1.0)
            uses = mapping.choice_uses[s][r]
            for n in union(get(uses, j, Int[]), get(uses, k, Int[]))
                set_normalized_coefficient(choice[(s, r, n)], v, 1.0)
            end
        end
    end
    return nothing
end

function _darp_counts(m::JuMP.Model, mapping::DARPRouteMap)
    variables = Dict("y" => length(m[:y]), "darp_theta" => length(m[:darp_theta]),
                     "darp_unserved" => sum(length, m[:darp_unserved]; init=0))
    constraints = Dict("darp_coverage" => sum(length, m[:darp_coverage]; init=0),
                       "darp_fleet" => length(m[:darp_fleet]), "darp_link" => length(m[:darp_link]),
                       "darp_choice" => length(m[:darp_choice]))
    extras = Dict("riders" => sum(length, mapping.riders; init=0),
                  "unservable_riders" => sum(length, mapping.unservable; init=0),
                  "candidate_stations" => length(mapping.candidate_indices))
    return ModelCounts(variables, constraints, extras)
end

function _darp_stash!(m::JuMP.Model, problem, formulation, settings)
    m[:darp_problem] = problem
    m[:darp_formulation] = formulation
    m[:darp_settings] = settings
    return m
end

"""
    build_model(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, solver::CGSolver) -> BuildResult

The LP master seeded with the greedy initial columns (`darp_seed_columns`). Pricing runs the
scenarios on all Julia threads, as Joint LAR's does, whatever `parallel_scenario_pricing` says
(`_darp_pricing_round`); `initial_columns` is not supported (the seeds are always made).
"""
function build_model(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, solver::CGSolver)::BuildResult
    settings = _darp_pricing_settings(solver.pricing)
    isnothing(solver.initial_columns) || throw(ArgumentError(
        "the DARP formulations make their own greedy initial columns; CGSolver(initial_columns = ...) is not supported"))
    mapping = create_darp_route_map(problem, formulation, problem.data)
    ids = add_darp_route_columns!(mapping, darp_seed_columns(problem, formulation, mapping))
    mapping.cg.seed_columns = length(ids)
    m = _darp_master(problem, formulation, mapping; relax=true)
    _darp_stash!(m, problem, formulation, settings)
    m[:label_setting_pricing_exhausted] = false
    metadata = Dict{String, Any}("darp_seed_columns" => length(ids))
    return BuildResult(m, mapping, nothing, _darp_counts(m, mapping), metadata)
end

"""
    build_model(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, solver::DirectMIPSolver) -> BuildResult

Every route enumerated (`enumerate_darp_route_columns`), the master as one MIP. Throws when the
enumeration hits its budget (`_DARP_ENUMERATION_MAX_ROUTES`, `_DARP_ENUMERATION_TIME_LIMIT_SEC`).
"""
function build_model(problem::StationSelectionProblem, formulation::AbstractDARPFormulation, solver::DirectMIPSolver)::BuildResult
    mapping = create_darp_route_map(problem, formulation, problem.data)
    columns, stats = enumerate_darp_route_columns(problem, formulation, mapping;
        max_routes=_DARP_ENUMERATION_MAX_ROUTES, time_limit_sec=_DARP_ENUMERATION_TIME_LIMIT_SEC)
    stats["enumeration_truncated"] && error("$(nameof(typeof(formulation))): the route enumeration hit its budget " *
        "($(stats["enumeration_routes"]) routes, $(round(stats["enumeration_sec"]; digits=1)) s); the instance is " *
        "too large for DirectMIPSolver")
    add_darp_route_columns!(mapping, columns)
    m = _darp_master(problem, formulation, mapping; relax=false)
    _darp_stash!(m, problem, formulation, nothing)
    return BuildResult(m, mapping, nothing, _darp_counts(m, mapping), stats)
end
