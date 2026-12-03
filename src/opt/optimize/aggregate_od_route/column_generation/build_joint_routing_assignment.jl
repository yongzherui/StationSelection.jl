"""
`build_model` for `StationSelectionProblem` paired with
`AggregateODRouteJointRoutingAssignmentFormulation` -- the real joint routing+assignment
master: `y` (station), `x_walk` (direct-walk, station-free), and route columns (`θ`)
whose own coefficients directly carry OD assignment. No separate assignment variable `x`
exists here -- routing and assignment are decided by the same variable, which is what
makes this "joint" (see the formulation's own docstring for why the earlier `y`/`x`/`θ`
two-layer model this session briefly built under this same name was not that). No
unserved-demand slack either: `aggregate_od_route_validate_feasible_coverage`
(`data/maps/aggregate_od_route_map.jl`, shared with `AggregateODRouteBaseFormulation`'s
own `build_model`) proves every demand group has a real coverage option before any
variable is built.

Built directly off `AggregateODRouteMap` -- no separate `MasterData`/`Passenger`
structures, matching every other `AggregateODRouteProblem` build path. Demand groups are
keyed by `(s, p)::Tuple{Int,Int}` throughout (`p` the position of `(o,d)` within
`mapping.Omega_s[s]`); `data` and the objective/column-cost
scalars are stashed on `m[...]` (mirrors `m[:aggregate_od_route_route_regularization_weight]`)
so the `CGSolver` hooks -- which only ever see `build_result`/`m`, not `problem` -- can
read them back.

`build_model` itself is a thin entry point over `_build_joint_routing_assignment_model`,
the shared master-construction body: the LP-relaxed CG master and the post-CG
integer-recovery MIP (`integer_recovery_build`, this file, `CGSolver`'s
`recover_integer_solution=true` hook) are otherwise identical constructions -- same
variables/constraints/objective wiring -- differing only in `relax_integrality` and which
column pool seeds `theta`. Building two structurally-identical models by hand in two
places is exactly the drift risk a shared body avoids.
"""

"""
    _validate_joint_routing_assignment_initial_columns(data, mapping, ride_time_limit_ratio, columns)

Error unless every `(p, j, k)` a supplied column carries is valid for this problem: `p` is
a demand group of the column's scenario, `(j, k)` is in that OD's `get_valid_jk_pairs`,
and the route rides from a visit of `j` to a later visit of `k` within
`joint_routing_assignment_ride_limit` (the detour limit capped by the door-to-door
budget). The ride check is the shortest such ride along the route, so it is necessary, not
the pricer's full pickup-window replay.
"""
function _validate_joint_routing_assignment_initial_columns(
    data::StationSelectionData,
    mapping::AggregateODRouteMap,
    ride_time_limit_ratio::Float64,
    columns,
)
    for column in columns
        s = Int(column.metadata["scenario"])
        omega = mapping.Omega_s[s]
        route = column.route
        for (p, j, k) in column.assignments
            1 <= p <= length(omega) || error(
                "initial column $(column.id): demand group $p is not in scenario $s's " *
                "$(length(omega)) groups -- was it priced on a different problem?")
            o, d = omega[p]
            (j, k) in get_valid_jk_pairs(mapping, o, d) || error(
                "initial column $(column.id): pair $((j, k)) is not valid for OD $((o, d)) " *
                "(walking limit / door_to_door_limit_ratio = $(mapping.door_to_door_limit_ratio))")
            limit = joint_routing_assignment_ride_limit(data, mapping, ride_time_limit_ratio, o, d, j, k)
            ride = Inf
            for a in eachindex(route), b in (a + 1):lastindex(route)
                (route[a] == j && route[b] == k) || continue
                ride = min(ride, sum(get_routing_cost(data, route[i], route[i + 1]) for i in a:(b - 1)))
            end
            ride <= limit + 1e-9 || error(
                "initial column $(column.id): OD $((o, d)) via $((j, k)) rides $(ride) s on " *
                "route $(route), over its limit $(limit) s (ride_time_limit_ratio = $ride_time_limit_ratio, " *
                "door_to_door_limit_ratio = $(mapping.door_to_door_limit_ratio))")
        end
    end
    return nothing
end

"""
    _joint_routing_assignment_group_requests(data, mapping) -> Dict{Int, Vector{Int}}

Requests per demand group, parallel to `mapping.Omega_s[s]`, whatever `demand_weighting`
says (`Q_s` is 1 under `:unit`): the seats a group takes in a capacitated vehicle.
"""
function _joint_routing_assignment_group_requests(data::StationSelectionData, mapping::AggregateODRouteMap)
    return Dict(s => length.(mapping.group_rows_s[s]) for s in 1:n_scenarios(data))
end

"""
    _joint_routing_assignment_column_max_load(column, requests) -> Int

Most requests on board on any arc of `column`, from its `assignment_positions` metadata
(every pricer and the two-stop seeds record it). A column without positions is an error
under a capacity: its load cannot be checked.
"""
function _joint_routing_assignment_column_max_load(column, requests::Dict{Int, Vector{Int}})::Int
    pos = get(column.metadata, "assignment_positions", nothing)
    pos === nothing && error("column $(column.id) has no assignment_positions; its load under a vehicle capacity cannot be checked")
    s = Int(column.metadata["scenario"])
    arc = zeros(Int, max(length(column.route) - 1, 0))
    for (p, _j, _k) in column.assignments
        a, b = pos[p]
        for e in a:(b - 1); arc[e] += requests[s][p]; end
    end
    return maximum(arc; init = 0)
end

"""
    build_model(problem::StationSelectionProblem,
                formulation::AggregateODRouteJointRoutingAssignmentFormulation,
                solver::CGSolver) -> BuildResult

Free assignment only. Always LP-relaxed (`CGSolver` needs valid simplex duals off this
master).

Seed columns default to every two-stop route (`joint_routing_assignment_two_stop_seed_columns`):
an empty pool is technically feasible via `x_walk` alone whenever direct walking covers
every demand group, but two-stop routes remove the first several CG iterations' phase of
hunting for *any* feasible column per demand group instead of improving routing cost.
`solver.initial_columns`, when given, overrides that default entirely -- e.g. to resume
CG from a previously discovered pool instead of the generic two-stop seed. Supplied columns
are checked against THIS problem (`_validate_joint_routing_assignment_initial_columns`):
a pool priced under another `door_to_door_limit_ratio`, `ride_time_limit_ratio` or demand set would
otherwise enter the master carrying assignments this model forbids, or `p` indices that
point at a different OD.
"""
function build_model(
        problem::StationSelectionProblem,
        formulation::AggregateODRouteJointRoutingAssignmentFormulation,
        solver::CGSolver,
    )::BuildResult
    data = problem.data
    mapping = create_aggregate_od_route_map(problem, formulation, data)
    aggregate_od_route_validate_feasible_coverage(data, mapping)

    isnothing(solver.initial_columns) || _validate_joint_routing_assignment_initial_columns(
        data, mapping, formulation.ride_time_limit_ratio, solver.initial_columns)
    # Under `:exact_no_anticipation` with `first_boarding = :after_first_walker` the vehicle
    # leaves its first stop when the first rider boards, so a two-stop bundle may only carry
    # riders who reach `j` together (`exact_no_anticipation/seeding.jl`).
    seed_first_walker = solver.pricing.mode === :exact_no_anticipation &&
        solver.pricing.first_boarding in (:after_first_walker, :after_last_walker)
    m4_seeds = solver.pricing.mode === :exact_no_anticipation &&
               solver.pricing.first_boarding === :start_now_walk_limit
    initial_columns = something(
        solver.initial_columns,
        seed_first_walker ?
            joint_routing_assignment_two_stop_seed_columns_first_walker(
                data, mapping; pickup_deadline_s = formulation.pickup_deadline_s,
                gather = solver.pricing.first_boarding === :after_last_walker) :
            joint_routing_assignment_two_stop_seed_columns(
                data, mapping;
                # M4: a first-stop bundle may carry only riders within first_stop_walk_limit;
                # seed singletons only (a lone rider's [j, k] is fine: the vehicle can wait for them).
                singletons_only = m4_seeds,
                # ... and only riders who reach j by the pickup deadline (owner 2026-11-19)
                max_seed_walk = m4_seeds ? formulation.pickup_deadline_s : Inf),
    )
    cap = formulation.vehicle_capacity
    if !isnothing(cap)
        requests = _joint_routing_assignment_group_requests(data, mapping)
        if isnothing(solver.initial_columns)
            # Two-stop bundles over capacity are dropped; their groups keep their singleton seeds.
            initial_columns = [c for c in initial_columns if _joint_routing_assignment_column_max_load(c, requests) <= cap]
        else
            for c in initial_columns
                _joint_routing_assignment_column_max_load(c, requests) <= cap || error(
                    "initial column $(c.id) carries more than vehicle_capacity = $cap requests on some arc")
            end
        end
    end
    return _build_joint_routing_assignment_model(
        data, mapping, problem.k, formulation;
        relax_integrality = true,
        initial_columns = initial_columns,
        pricing = solver.pricing,
    )
end

"""
    _build_joint_routing_assignment_model(data, mapping, l, formulation;
        relax_integrality, initial_columns, pricing) -> BuildResult

Shared master-construction body -- everything `build_model` above needs for the
LP-relaxed CG master, and everything `integer_recovery_build` below needs to rebuild the
exact same master as a genuine MIP seeded with CG's own discovered column pool instead of
the two-stop seed.

`relax_integrality` threads through to every master variable family: `y`
(`add_station_selection_variables!`), `x_walk`
(`add_walk_variables!`, shared with `AggregateODRouteBaseFormulation`'s own
`build_model`), and `theta` -- the latter not as a
direct argument but stashed as `m[:joint_routing_assignment_relax_integrality]`, since
`theta` variables are created by `add_joint_routing_assignment_column!`, which is also
called later by the fixed-signature `add_columns!` `CGSolver` hook mid-CG and so can't
take the flag as an explicit parameter.

`l` and every formulation scalar are stashed on `m` (mirrors the rest of this function's
`m[:joint_routing_assignment_*]` convention) purely so `integer_recovery_build`, which
only ever sees `build_result`/`m` like every other `CGSolver` hook (not the original
`problem`/`formulation` objects), can read them back to reconstruct an equivalent
`formulation` and rebuild.
"""
function _build_joint_routing_assignment_model(
        data::StationSelectionData,
        mapping::AggregateODRouteMap,
        l::Int,
        formulation::AggregateODRouteJointRoutingAssignmentFormulation;
        relax_integrality::Bool,
        initial_columns,
        pricing::CGPricingConfig=CGPricingConfig(),
    )::BuildResult
    m = Model(() -> Gurobi.Optimizer())

    # ---- 1. Parameters ----
    # Scalars/tables the CGSolver hooks need later: they only ever see `build_result`/`m`,
    # not `problem`/`formulation`, so anything pricing, column-adding, or integer-recovery
    # rebuilding requires has to be stashed here.
    n = data.n_stations
    # The subset every joint build shares (cost weights + pool containers), so this master
    # and the Benders subproblem cannot drift apart on them -- see
    # `optimize/aggregate_od_route/joint_shared.jl`.
    _stash_joint_routing_assignment_cost_parameters!(
        m, data, formulation; relax_integrality = relax_integrality,
    )
    m[:joint_routing_assignment_l] = l
    # heuristic M3 capacity by column splitting (capacity_split.jl); CGPricingConfig checks the mode
    _joint_split_stash!(m, data, mapping, pricing.vehicle_capacity)
    m[:joint_routing_assignment_compensated_dominance] = pricing.compensated_dominance
    # The pricer is the SOLVER's choice (`CGSolver.pricing`, a `CGPricingConfig`), resolved
    # to a concrete symbol here and stashed so every later pricing call -- and
    # `metadata["cg_final_pricing_mode"]` -- reads one settled value rather than
    # re-resolving a `nothing` default. `DirectMIPSolver`'s own build of this same master
    # passes no config and lands on `:exact`, which is inert there: it enumerates its pool
    # up front and never prices.
    pricing.mode === :door_to_door_only && throw(ArgumentError(
        "pricing mode :door_to_door_only belongs to the DARP formulations, not Joint LAR"))
    cap = formulation.vehicle_capacity
    if isnothing(cap)
        pricing.mode === :exact_capacitated && throw(ArgumentError(
            "pricing mode :exact_capacitated needs a formulation with vehicle_capacity set"))
        m[:joint_routing_assignment_pricing_mode] = something(pricing.mode, :exact)
    else
        # A capacity changes the model, so only the capacitated pricer prices it; every other
        # pricer would generate routes the model forbids.
        something(pricing.mode, :exact_capacitated) === :exact_capacitated || throw(ArgumentError(
            "vehicle_capacity = $cap requires pricing mode :exact_capacitated (or nothing), got $(repr(pricing.mode))"))
        isnothing(pricing.warm_start_mode) || throw(ArgumentError(
            "vehicle_capacity is not supported with a pricing warm_start_mode"))
        m[:joint_routing_assignment_pricing_mode] = :exact_capacitated
    end
    m[:joint_routing_assignment_vehicle_capacity] = cap
    m[:joint_routing_assignment_group_requests] = isnothing(cap) ? nothing :
        _joint_routing_assignment_group_requests(data, mapping)
    m[:joint_routing_assignment_first_boarding] = pricing.first_boarding
    m[:joint_routing_assignment_first_stop_walk_limit] = pricing.first_stop_walk_limit
    # Precomputed once here (not per pricing call): pricing needs a dense node list and a
    # full station-to-station routing-cost table, exactly what the discarded MasterData
    # cached -- caching them on `m` avoids re-deriving an O(n^2) table every CG iteration.
    m[:joint_routing_assignment_nodes] = candidate_station_indices(data)
    travel_cost = Dict{Tuple{Int, Int}, Float64}()
    for i in 1:n, j in 1:n
        i == j && continue
        cost = get_routing_cost(data, i, j)
        isfinite(cost) && (travel_cost[(i, j)] = cost)
    end
    m[:joint_routing_assignment_travel_cost] = travel_cost
    # Station partition for the relaxed-cluster certification pricer
    # (`label_setting/joint_routing_assignment/relaxed_cluster/`). Computed HERE, once: the
    # relaxation is valid for any partition, but a partition constant for the whole solve
    # is what makes `relaxed_cluster_count` a meaningful swept parameter and successive
    # rounds' bounds comparable.
    #
    # `relaxed_cluster_max_count` deliberately RELAXES that. With it set, this partition is
    # a starting point and each scenario refines its own copy (see below and
    # `relaxed_cluster/utils/refinement/refine.jl`), so `K` becomes a trajectory rather
    # than a scalar and cross-round bounds are no longer comparable. That is the trade refinement makes, and
    # it is why refinement is opt-in and off by default. `CGPricingConfig` rejects a
    # relaxed-cluster mode without a count (and a count without such a mode), so an absent
    # partition here means no relaxed-cluster mode was asked for.
    m[:joint_routing_assignment_relaxed_cluster_guide_routes] = pricing.relaxed_cluster_guide_routes
    m[:joint_routing_assignment_aligned_subset_max] = pricing.relaxed_cluster_aligned_subset_max
    if !isnothing(pricing.relaxed_cluster_count)
        m[:joint_routing_assignment_station_clustering] = cluster_stations_by_travel_cost(
            m[:joint_routing_assignment_nodes], travel_cost, pricing.relaxed_cluster_count,
        )
        # The NESTED macro layer for `:relaxed_cluster_two_tier`, built here for the same
        # reason the meso layer is: the two tiers must be identical across every CG
        # iteration or K1 is not a meaningful swept parameter and successive rounds' macro
        # cuts are not comparable. `_nested_macro_clustering` returns the parent map
        # alongside, and BOTH are stashed -- a parent map separated from its partition
        # mis-translates cuts, and a mis-applied cut EXCLUDES relaxed routes, so that
        # failure surfaces as a false certificate rather than an error.
        if !isnothing(pricing.relaxed_cluster_macro_count)
            macro_clustering, macro_parent = _nested_macro_clustering(
                m[:joint_routing_assignment_station_clustering],
                pricing.relaxed_cluster_macro_count, travel_cost,
            )
            m[:joint_routing_assignment_macro_clustering] = macro_clustering
            m[:joint_routing_assignment_macro_parent] = macro_parent
        end
        # Per-(round x scenario) guide diagnostics -- how big a station subset the relaxation
        # actually handed the exact pricer. Phase 1 of `_run_pricing_round` is threaded over
        # scenarios, so the lock is not optional: `push!` onto a shared Vector from several
        # threads is a data race.
        m[:relaxed_cluster_guide_stats] = Any[]
        m[:relaxed_cluster_guide_lock] = ReentrantLock()
        # Witness-guided refinement state, live only when a ceiling was asked for.
        #
        # PER SCENARIO, deliberately: each scenario prices its own duals, so a cell that is
        # a fiction in one may be perfectly tight in another, and refining globally would
        # over-split for scenarios that never complained. It also removes the need for a
        # lock -- the certification round threads over scenarios and each writes only its
        # own index of these vectors (`_pricing_scenarios` is `1:length(scenarios)`, so the
        # scenario id IS the index).
        #
        # Both start as copies of the one build-time partition, so a run with refinement
        # off behaves exactly as before.
        if !isnothing(pricing.relaxed_cluster_max_count)
            n_s = length(mapping.scenarios)
            m[:joint_routing_assignment_scenario_clusterings] =
                StationClustering[m[:joint_routing_assignment_station_clustering] for _ in 1:n_s]
            m[:joint_routing_assignment_scenario_splits] = zeros(Int, n_s)
            # Why each barren round split or did not -- see
            # `relaxed_cluster/utils/refinement/refine.jl`'s `_relaxed_cluster_refine!`.
            m[:joint_routing_assignment_scenario_refine_stats] = [Dict{Symbol, Int}() for _ in 1:n_s]
        end
    end
    m[:joint_routing_assignment_relaxed_cluster_max_count] = pricing.relaxed_cluster_max_count
    # ---- 2. Variables ----
    variable_counts = Dict{String, Int}()
    variable_counts["station_selection"] =
        add_station_selection_variables!(m, data; relax_integrality = relax_integrality)
    y = m[:y]
    x_walk = add_walk_variables!(m, data, mapping; relax_integrality = relax_integrality)
    variable_counts["x_walk"] = length(x_walk)

    # ---- 3. Constraints ----
    constraint_counts = Dict{String, Int}()
    coverage = add_joint_routing_assignment_coverage_constraints!(m, data, mapping, x_walk)
    pickup_link, dropoff_link = add_joint_routing_assignment_station_linking_constraints!(m, data, mapping, y)
    m[:joint_routing_assignment_coverage] = coverage
    m[:joint_routing_assignment_pickup_link] = pickup_link
    m[:joint_routing_assignment_dropoff_link] = dropoff_link
    constraint_counts["coverage"] = length(coverage)
    constraint_counts["pickup_link"] = length(pickup_link)
    constraint_counts["dropoff_link"] = length(dropoff_link)
    constraint_counts["station_limit"] = add_station_limit_constraint!(m, data, l; equality = true)
    endpoint_feasibility = add_aggregate_od_route_endpoint_feasibility_constraints!(m, data, mapping, y)
    constraint_counts["endpoint_feasibility"] = length(endpoint_feasibility)

    # ---- 4. Objective ----
    set_joint_routing_assignment_objective!(m, data, mapping, x_walk)

    # ---- 5. Seed initial columns ----
    # Not model construction: this populates the pool through the same
    # `add_joint_routing_assignment_column!` path `add_columns!` uses mid-solve, which is
    # why it has to run after every constraint row and the objective above already exist
    # -- it wires `theta` coefficients into `coverage`/`pickup_link`/`dropoff_link` and
    # patches the objective in place, none of which can target something that isn't built
    # yet.
    n_seeded = 0
    seeded = Any[]
    for column in initial_columns
        _theta, action = add_joint_routing_assignment_column!(m, data, mapping, column)
        action === :added && (n_seeded += 1; push!(seeded, column))
    end
    # heuristic M3 capacity: split the over-capacity seeds (LP master only; no-op when off)
    n_split = _joint_split_pass!(m, data, mapping, seeded)

    extra_counts = Dict{String, Int}(
        "demand_groups" => sum(length(mapping.Omega_s[s]) for s in 1:n_scenarios(data); init = 0),
        "seed_columns_added" => n_seeded,
        "split_columns_added" => n_split,
    )
    counts = ModelCounts(variable_counts, constraint_counts, extra_counts)
    return BuildResult(m, mapping, nothing, counts, Dict{String, Any}())
end

"""
    integer_recovery_build(build_result::BuildResult, mapping::AggregateODRouteMap, m::JuMP.Model) -> BuildResult

`CGSolver` hook (`opt/solvers/cg/hooks.jl`, `recover_integer_solution=true`): rebuilds
the joint routing+assignment master from scratch via `_build_joint_routing_assignment_model`
as a genuine MIP -- `y`/`theta`/`x_walk` all binary -- seeded with exactly the column pool
CG discovered (`m[:joint_routing_assignment_columns]`), not the two-stop seed
`build_model` uses. No further pricing happens against the rebuilt model;
`CGSolver.optimize_model` just re-optimizes it once after this returns (the standard
"restricted master heuristic": feasible and a valid upper bound, but not guaranteed
optimal against the unrestricted column set, since pricing only ever ran against LP
duals).

Feasibility of the rebuild is guaranteed regardless of which columns got discovered:
`x_walk` (always present for every demand group in this formulation) carries no `y`/`z`
linking at all, so "walk everyone directly, activate no routes" is always binary-feasible
for any `y` satisfying the station budget.

Reconstructs an equivalent `formulation` from the scalars `_build_joint_routing_assignment_model`
stashed on `m` at the original build -- this hook only ever sees `build_result`/`mapping`/`m`,
like every other `CGSolver` hook, not the original `problem`/`formulation` objects.
`CGSolver` hook real logic (dispatched from
`optimize/aggregate_od_route/column_generation/dispatch.jl`, which disambiguates from
`AggregateODRouteBaseFormulation`'s own `integer_recovery_build` by formulation type, since
both share `mapping::AggregateODRouteMap`).
"""
function _aggregate_od_route_integer_recovery_build(
    ::AggregateODRouteJointRoutingAssignmentFormulation,
    build_result::BuildResult, mapping::AggregateODRouteMap, m::JuMP.Model,
)::BuildResult
    data = m[:joint_routing_assignment_data]
    l = Int(m[:joint_routing_assignment_l])
    formulation = AggregateODRouteJointRoutingAssignmentFormulation(
        route_regularization_weight = m[:joint_routing_assignment_route_regularization_weight],
        walk_cost_weight = m[:joint_routing_assignment_walk_cost_weight],
        repositioning_time = m[:joint_routing_assignment_repositioning_time],
        pickup_deadline_s = m[:joint_routing_assignment_pickup_deadline_s],
        ride_time_limit_ratio = m[:joint_routing_assignment_ride_time_limit_ratio],
        max_stops = m[:joint_routing_assignment_max_stops],
        vehicle_capacity = m[:joint_routing_assignment_vehicle_capacity],
    )
    initial_columns = collect(values(m[:joint_routing_assignment_columns]))
    # heuristic M3 capacity: the MIP keeps only columns within capacity (or one group alone)
    if _joint_split_on(m)
        pax = m[:joint_split_group_pax]; cap = Int(m[:joint_vehicle_capacity])
        n0 = length(initial_columns)
        initial_columns = [c for c in initial_columns if _joint_split_column_ok(c, pax, cap)]
        _joint_split_count!(m, "mip_columns_dropped", n0 - length(initial_columns))
        _joint_split_count!(m, "mip_columns_kept", length(initial_columns))
    end
    rebuilt = _build_joint_routing_assignment_model(
        data, mapping, l, formulation;
        relax_integrality = false,
        initial_columns = initial_columns,
        pricing = _joint_routing_assignment_rebuilt_pricing_config(m),
    )
    # one counter Dict for the whole solve: metadata (read before recovery) holds this same object
    _joint_split_on(m) && (rebuilt.model[:joint_split_stats] = m[:joint_split_stats])
    return rebuilt
end

"""
    _joint_routing_assignment_rebuilt_pricing_config(m) -> CGPricingConfig

The `CGPricingConfig` an `integer_recovery_build` rebuild should carry, read back off what
the original build stashed. The cluster count comes from the *partition* rather than a
stashed scalar: the partition is the authoritative record, and its `n_clusters` is what
`cluster_stations_by_travel_cost` actually produced after dropping any empty cell.

Recovery does no pricing at all, so the rebuilt model never uses any of this; it is
reconstructed only so the rebuilt model carries the same pricing state as the original,
rather than silently reverting to defaults. `warm_start_mode` is deliberately dropped --
it describes a phase of the CG loop that has already finished.
"""
function _joint_routing_assignment_rebuilt_pricing_config(m::JuMP.Model)::CGPricingConfig
    count = haskey(m.obj_dict, :joint_routing_assignment_station_clustering) ?
        m[:joint_routing_assignment_station_clustering].n_clusters : nothing
    macro_count = haskey(m.obj_dict, :joint_routing_assignment_macro_clustering) ?
        m[:joint_routing_assignment_macro_clustering].n_clusters : nothing
    return CGPricingConfig(
        mode = m[:joint_routing_assignment_pricing_mode]::Symbol,
        compensated_dominance = Bool(m[:joint_routing_assignment_compensated_dominance]),
        relaxed_cluster_count = count,
        relaxed_cluster_max_count = m[:joint_routing_assignment_relaxed_cluster_max_count],
        relaxed_cluster_guide_routes = Int(m[:joint_routing_assignment_relaxed_cluster_guide_routes]),
        relaxed_cluster_macro_count = macro_count,
        relaxed_cluster_aligned_subset_max = Int(m[:joint_routing_assignment_aligned_subset_max]),
        first_boarding = m[:joint_routing_assignment_first_boarding]::Symbol,
        first_stop_walk_limit = m[:joint_routing_assignment_first_stop_walk_limit]::Float64,
        vehicle_capacity = get(m.obj_dict, :joint_vehicle_capacity, nothing),
    )
end
