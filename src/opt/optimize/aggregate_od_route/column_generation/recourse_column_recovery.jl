"""
`CGSolver.recourse_column_recovery` for Joint LAR (`AggregateODRouteJointRoutingAssignmentFormulation` on an
`AggregateODRouteMap`; owner 2026-12-03; the hooks in `opt/solvers/cg/hooks.jl`). The first stage is a station set:
one block of the master LP's y, repaired so that every demand group keeps a station pair inside it (Joint LAR has no
unserved slack: a set leaving a group without a pair has no feasible recourse). Its recourse is Joint LAR with the
candidates restricted to the set and k = |set|, the same formulation object, solved by the fixed-set `CGSolver`
of `RecourseColumnRecovery`; the ExplorationCG arm `hybrid_lp`'s `price_set` and `repair_set` (main repo
`experiments/2026-11-13_exploration_cg`). LAR (`AggregateODRouteBaseFormulation`) refuses the setting.
"""

"""
Joint LAR only, with a fixed-set pricer that generates routes of the same model: the M3 family
(`:exact_no_anticipation`) has its own route rules (`first_boarding`, `first_stop_walk_limit`, the heuristic
`vehicle_capacity`), so both pricers are in it with the same settings, or neither is.
"""
function recourse_column_recovery_check(build_result::BuildResult, mapping::AggregateODRouteMap, m::JuMP.Model, rcr)
    formulation = m[:aggregate_od_route_formulation]
    formulation isa AggregateODRouteJointRoutingAssignmentFormulation || throw(ArgumentError(
        "CGSolver(recourse_column_recovery = ...): among the aggregate-OD-route formulations only Joint LAR " *
        "(AggregateODRouteJointRoutingAssignmentFormulation) implements it, not $(nameof(typeof(formulation)))"))
    main_mode = m[:joint_routing_assignment_pricing_mode]
    fixed = rcr.solver.pricing
    m3(mode) = mode === :exact_no_anticipation
    m3(main_mode) == m3(something(fixed.mode, :exact)) || throw(ArgumentError(
        "CGSolver(recourse_column_recovery = ...): the fixed-set pricer $(repr(something(fixed.mode, :exact))) and " *
        "the master's $(repr(main_mode)) generate routes of different models (:exact_no_anticipation has its own " *
        "route rules): give the fixed-set solver the master's pricer family"))
    if m3(main_mode)
        main = (m[:joint_routing_assignment_first_boarding], m[:joint_routing_assignment_first_stop_walk_limit],
                get(JuMP.object_dictionary(m), :joint_vehicle_capacity, nothing))
        mine = (fixed.first_boarding, fixed.first_stop_walk_limit, fixed.vehicle_capacity)
        main == mine || throw(ArgumentError(
            "CGSolver(recourse_column_recovery = ...): the fixed-set pricer's (first_boarding, first_stop_walk_limit, " *
            "vehicle_capacity) = $mine differ from the master's $main: they would generate routes of another model"))
    end
    return nothing
end

"""
One block of the LP's y (`_recourse_station_block`), repaired to cover every demand group
(`_joint_recourse_repair`); `nothing` when the block is short of k stations or no repair covers every group.
"""
function recourse_column_recovery_first_stage(build_result::BuildResult, mapping::AggregateODRouteMap,
                                              m::JuMP.Model)
    y = value.(m[:y])
    k = Int(m[:joint_routing_assignment_l])
    set = _recourse_station_block(y, k)
    length(set) == k || return nothing
    return _joint_recourse_repair(set, y, mapping, k)
end

"""Demand groups `(o, d)` (positive demand) with no valid station pair inside `S` (a walk-only pair always covers)."""
function _joint_recourse_uncovered(S::AbstractSet{Int}, mapping::AggregateODRouteMap)::Vector{Tuple{Int, Int}}
    out = Tuple{Int, Int}[]
    for s in sort(collect(keys(mapping.Omega_s))), (p, (o, d)) in enumerate(mapping.Omega_s[s])
        mapping.Q_s[s][p] > 0 || continue
        any(pr -> is_walk_only_pair(pr) || (pr[1] in S && pr[2] in S), get_valid_jk_pairs(mapping, o, d)) ||
            push!(out, (o, d))
    end
    return unique(out)
end

"""
    _joint_recourse_repair(set, y, mapping, k) -> Union{Nothing, Vector{Int}}

Make the k-station `set` cover every demand group (ExplorationCG's `repair_set`): for each uncovered group add the
valid pair needing the fewest new stations (ties: the highest y), then drop stations while coverage holds, never those
at y = 1, the set's own stations first (lowest y first), then the added ones, until k remain. `nothing` when a group
has no pair at all or k stations cannot cover them all this way.
"""
function _joint_recourse_repair(set::Vector{Int}, y::AbstractVector{<:Real}, mapping::AggregateODRouteMap, k::Integer;
                                tol::Real=1e-6)
    S = Set(set)
    added = Set{Int}()
    uncovered = _joint_recourse_uncovered(S, mapping)
    isempty(uncovered) && return sort(set)
    while !isempty(uncovered)
        o, d = first(uncovered)
        best = nothing
        best_key = (typemax(Int), 0.0)
        for pr in get_valid_jk_pairs(mapping, o, d)
            is_walk_only_pair(pr) && continue
            missing_stations = setdiff(Set(pr), S)
            key = (length(missing_stations), -sum((y[i] for i in missing_stations); init=0.0))
            key < best_key && (best = missing_stations; best_key = key)
        end
        best === nothing && return nothing
        union!(S, best)
        union!(added, best)
        uncovered = _joint_recourse_uncovered(S, mapping)
    end
    keep = Set(i for i in S if y[i] >= 1 - tol)
    for i in sort(collect(setdiff(S, keep)); by=i -> (i in added, y[i], i))
        length(S) <= k && break
        delete!(S, i)
        isempty(_joint_recourse_uncovered(S, mapping)) || push!(S, i)
    end
    return length(S) == k ? sort(collect(S)) : nothing
end

"""
The fixed-set Joint LAR: the same formulation with the candidates restricted to the set and k = |set|, solved by
`solver`; every column of its final pool (its seeds, priced columns and capacity splits) re-numbered for this master
(fresh ids above its pool's, as the pricer numbers them), and the columns of its integer solution.
"""
function recourse_column_recovery_solve(build_result::BuildResult, mapping::AggregateODRouteMap, m::JuMP.Model,
                                        first_stage::AbstractVector{<:Integer}, solver::CGSolver)
    data = m[:joint_routing_assignment_data]::StationSelectionData
    formulation = m[:aggregate_od_route_formulation]
    ids = mapping.array_idx_to_station_id[first_stage]
    problem = StationSelectionProblem(restrict_candidate_stations(data, ids), length(ids);
                                      walking_limit_s=mapping.walking_limit_s,
                                      door_to_door_limit_ratio=mapping.door_to_door_limit_ratio)
    res = run_opt(problem, formulation, solver)
    res.mapping.Omega_s == mapping.Omega_s || error(
        "recourse column recovery: the fixed-set map has other demand groups than the master's; its columns' " *
        "group indices would not carry over")
    rm = res.model
    pool = rm[:joint_routing_assignment_columns]
    integer = !Bool(rm[:joint_routing_assignment_relax_integrality]) && has_values(rm) &&
              res.objective_value !== nothing
    solution = Any[]
    if integer
        theta = rm[:joint_routing_assignment_theta]
        for id in sort(collect(keys(theta)))
            value(theta[id]) > 0.5 && push!(solution, pool[id])
        end
    end
    next_id = maximum(keys(m[:joint_routing_assignment_columns]); init=0) + 1
    columns = [JointRoutingAssignmentRouteColumn(next_id + i - 1, c.route, c.assignments, c.tau;
                                                 metadata=copy(c.metadata))
               for (i, c) in enumerate(pool[id] for id in sort(collect(keys(pool))))]
    md = res.metadata
    return (value=integer ? Float64(res.objective_value) : Inf,
            lp=Float64(get(md, "cg_lp_objective_value", NaN)), converged=Bool(get(md, "cg_converged", false)),
            stop=string(get(md, "cg_stop_reason", "")), columns=columns, solution=solution)
end

"""
The recovery MIP's start: `y` = 1 on the set (0 on the other free stations), `theta` = 1 on the pool column with each
solution column's signature (the master keeps the shortest column per signature, as good or better), 0 on the rest;
`x_walk` left to the solver. A solution column with no column of its signature in the pool (it was offered to this
master, so this should not happen) leaves the MIP without a start, with a warning.
"""
function recourse_column_recovery_start!(build_result::BuildResult, mapping::AggregateODRouteMap, m::JuMP.Model,
                                         first_stage, solution)
    signatures = m[:joint_routing_assignment_column_signatures]
    use = Set{Int}()
    for c in solution
        id = get(signatures, (Int(c.metadata["scenario"]), _joint_routing_assignment_column_signature(c)), nothing)
        if id === nothing
            @warn "recourse column recovery: a column of the best fixed-set solution is not in the pool; the " *
                  "integer recovery runs without a start"
            return nothing
        end
        push!(use, id)
    end
    y = m[:y]
    open_station = falses(length(y))
    open_station[first_stage] .= true
    for j in eachindex(y)
        is_fixed(y[j]) || set_start_value(y[j], open_station[j] ? 1.0 : 0.0)
    end
    for (id, v) in m[:joint_routing_assignment_theta]
        set_start_value(v, id in use ? 1.0 : 0.0)
    end
    return nothing
end
