"""
`DARPRouteMap`: the index bookkeeping of `DARPFormulation` -- the riders of each scenario with
their access and egress stations among the candidates and their deadlines, the linking keys,
and the route column pool. `build_model` reads it and never recomputes any of it. Ported from
DARPVCC.jl's `RouteCoveringMap` (2026-12-01); the differences are the candidate stations (a
free first stage instead of a fixed open set) and columns identified by their station
assignment, not only their riders (two routes serving the same riders at different stations
touch different linking rows).
"""

export DARPRider, DARPRouteEvent, DARPRouteColumn, DARPRouteMap, create_darp_route_map

"""
    DARPRider

One request of one scenario, as `DARPFormulation` sees it. Times are seconds after the
scenario start; station fields are compact station indices.

- `row`: row of the request in `scenario.requests`; `request_id`: its `:id`
- `origin_idx`, `dest_idx`, `pax` (the requests' `:pax` column, 1 without it), `release_s`
- `direct_drive_time_s`: drive(o, d)
- `access`: candidate stations within the walking limit of the origin; `egress`: of the destination.
  Assumption (A3) (owner 2026-12-02): no station is both a pickup and a drop-off station of the same
  rider, so the lists are disjoint: a station within the limit of both ends is a pickup station if
  walk(o, j) <= walk(j, d) (a tie goes to pickup), else a drop-off station (`_darp_split_access_egress`).
  The rider's own origin station is therefore pickup-only and its own destination station drop-off-only.
- `latest_board_s`: release + pickup deadline
- `latest_arrival_s`: release + door-to-door ratio x drive(o, d) (at the destination, egress walk included)
"""
struct DARPRider
    row::Int
    request_id::Int
    origin_idx::Int
    dest_idx::Int
    pax::Int
    release_s::Float64
    direct_drive_time_s::Float64
    access::Vector{Int}
    egress::Vector{Int}
    latest_board_s::Float64
    latest_arrival_s::Float64
end

"""
    DARPRouteEvent(rider, station_idx, kind, time_s)

One event of a route: `kind` is `:pickup` or `:dropoff` of rider `rider` (index into the
scenario's riders), or `:travel` (`rider == 0`: the vehicle passes `station_idx` serving
nobody; kept only where a re-timed sequence needs it, or for a rider served twice in a plan).
"""
struct DARPRouteEvent
    rider::Int
    station_idx::Int
    kind::Symbol
    time_s::Float64

    function DARPRouteEvent(rider::Integer, station_idx::Integer, kind::Symbol, time_s::Real)
        kind in (:pickup, :dropoff, :travel) ||
            throw(ArgumentError("DARPRouteEvent kind must be :pickup, :dropoff or :travel, got :$kind"))
        (kind === :travel) == (rider == 0) ||
            throw(ArgumentError("a travel event has rider 0 and a service event a rider >= 1"))
        new(Int(rider), Int(station_idx), kind, Float64(time_s))
    end
end

"""
    DARPRouteColumn

A route column of `DARPFormulation`: one vehicle's events from the start station with a feasible
timing, the riders it serves (sorted), each rider's `(rider, boarding station, alighting
station)` (`assignments`, sorted by rider), its drive seconds, its passenger-weighted walking
seconds and its cost under the formulation's weights. `id` is its position in
`DARPRouteMap.columns`. `metadata` carries `"cg_iteration"` (stamped by `CGSolver`) and
`"source"` (`"seed"`, `"beam"`, `"exact"`, `"enumeration"`).
"""
struct DARPRouteColumn
    id::Int
    scenario::Int
    events::Vector{DARPRouteEvent}
    riders::Vector{Int}
    assignments::Vector{Tuple{Int, Int, Int}}
    drive_s::Float64
    walk_s::Float64
    cost::Float64
    metadata::Dict{String, Any}
end

_darp_with_id(c::DARPRouteColumn, id::Int) =
    DARPRouteColumn(id, c.scenario, c.events, c.riders, c.assignments, c.drive_s, c.walk_s, c.cost, c.metadata)

"""
Per-run record of the column-generation hooks (the generic `CGSolver` loop keeps no Lagrangian
bound and runs no beam searches): the best Lagrangian bound, one row per pricing round, counts.
"""
mutable struct DARPCGRecord
    lagrangian_bound::Float64
    seed_columns::Int
    beam_rounds::Int
    exact_rounds::Int
    rounds::Vector{NamedTuple}
end
DARPCGRecord() = DARPCGRecord(-Inf, 0, 0, 0, NamedTuple[])

"""
    DARPRouteMap <: AbstractStationSelectionMap

- `station_id_to_array_idx`, `array_idx_to_station_id`
- `candidate_indices`: compact indices of the candidate stations (sorted); `start_station_idx`
- `scenario_label_to_idx`, `scenario_idx_to_label`
- `riders[s]`: `DARPRider` of scenario `s`, in request order
- `unservable[s]`: riders no route can serve on station grounds alone (no access or no egress
  station); they stay in the model, covered only by `u`
- `link_stations[s][r]`: the stations of rider `r`'s linking rows (access ∪ egress, disjoint by
  (A3), sorted; empty when unservable)
- `columns`: the pool over all scenarios (global ids); `columns_by_scenario[s]`, `covering[s][r]`
- `column_keys`: `(scenario, assignments, cost rounded to 1e-9)` of every pool column (de-duplication)
- `cg`: `DARPCGRecord`
"""
struct DARPRouteMap <: AbstractStationSelectionMap
    station_id_to_array_idx::Dict{Int, Int}
    array_idx_to_station_id::Vector{Int}
    candidate_indices::Vector{Int}
    start_station_idx::Int
    scenario_label_to_idx::Dict{String, Int}
    scenario_idx_to_label::Vector{String}
    riders::Vector{Vector{DARPRider}}
    unservable::Vector{Vector{Int}}
    link_stations::Vector{Vector{Vector{Int}}}
    columns::Vector{DARPRouteColumn}
    columns_by_scenario::Vector{Vector{Int}}
    covering::Vector{Vector{Vector{Int}}}
    column_keys::Set{Tuple{Int, Vector{Tuple{Int, Int, Int}}, Float64}}
    cg::DARPCGRecord
end

_darp_column_key(c::DARPRouteColumn) = (c.scenario, c.assignments, round(c.cost; digits=9))

"""
    create_darp_route_map(problem, formulation, data) -> DARPRouteMap

Riders and their station options, with an EMPTY column pool. Requires routing costs (drive
seconds, shortest paths), a finite door-to-door limit and scenarios with a start time.
"""
function create_darp_route_map(problem::StationSelectionProblem, formulation::DARPFormulation,
                               data::StationSelectionData)::DARPRouteMap
    has_routing_costs(data) || throw(ArgumentError("DARPFormulation needs routing costs (drive seconds)"))
    isfinite(problem.door_to_door_limit_ratio) || throw(ArgumentError(
        "DARPFormulation needs a finite door_to_door_limit_ratio (the project standard is 2.0): without it riders " *
        "have no drop-off deadline"))
    haskey(data.station_id_to_array_idx, formulation.start_station_id) ||
        throw(ArgumentError("start_station_id $(formulation.start_station_id) is not a station of the data"))
    candidates = candidate_station_indices(data)
    length(candidates) >= problem.k ||
        throw(ArgumentError("k = $(problem.k) exceeds the $(length(candidates)) candidate stations"))
    start_idx = data.station_id_to_array_idx[formulation.start_station_id]
    label_to_idx, idx_to_label = create_scenario_label_mappings(data.scenarios)
    W = data.walking_costs
    T = data.routing_costs
    tol = 1e-9
    riders = Vector{Vector{DARPRider}}()
    unservable = Vector{Vector{Int}}()
    links = Vector{Vector{Vector{Int}}}()
    for scenario in data.scenarios
        scenario.start_time === nothing && throw(ArgumentError(
            "DARPFormulation needs scenarios with a start time (request times are measured from it); " *
            "scenario $(scenario.label) has none"))
        reqs = scenario.requests
        has_pax = :pax in propertynames(reqs)
        has_id = :id in propertynames(reqs)
        rs = DARPRider[]
        bad = Int[]
        ls = Vector{Int}[]
        for (row, req) in enumerate(eachrow(reqs))
            o, d = Int(req.origin_idx), Int(req.dest_idx)
            release = Dates.value(req.request_time - scenario.start_time) / 1000.0
            release >= -tol || throw(ArgumentError(
                "scenario $(scenario.label): request at row $row precedes the scenario start"))
            pax = has_pax ? Int(req.pax) : 1
            pax >= 1 || throw(ArgumentError("scenario $(scenario.label): request at row $row has pax = $pax"))
            access, egress = _darp_split_access_egress(W, o, d, candidates, problem.walking_limit_s + tol)
            τod = T[o, d]
            isfinite(τod) || throw(ArgumentError("no drive time from station index $o to $d"))
            r = DARPRider(row, has_id ? Int(req.id) : row, o, d, pax, max(release, 0.0), τod, access, egress,
                          release + formulation.pickup_deadline_s,
                          release + problem.door_to_door_limit_ratio * τod)
            push!(rs, r)
            if isempty(access) || isempty(egress)
                push!(bad, length(rs))
                push!(ls, Int[])
            else
                push!(ls, sort!(vcat(access, egress)))
            end
        end
        push!(riders, rs)
        push!(unservable, bad)
        push!(links, ls)
    end
    return DARPRouteMap(
        data.station_id_to_array_idx, data.array_idx_to_station_id, candidates, start_idx,
        label_to_idx, idx_to_label, riders, unservable, links,
        DARPRouteColumn[], [Int[] for _ in riders], [[Int[] for _ in rs] for rs in riders],
        Set{Tuple{Int, Vector{Tuple{Int, Int, Int}}, Float64}}(), DARPCGRecord(),
    )
end

"""
    _darp_split_access_egress(W, o, d, stations, limit) -> (access, egress)

The rider's pickup and drop-off stations among `stations` under assumption (A3): a station within
`limit` of the origin only is a pickup station, of the destination only a drop-off station; within
`limit` of both, a pickup station if `W[o, j] <= W[j, d]` (a tie goes to pickup), else a drop-off
station. As DARPVCC.jl's `_split_access_egress`.
"""
function _darp_split_access_egress(W::AbstractMatrix{<:Real}, o::Integer, d::Integer,
                                   stations::AbstractVector{Int}, limit::Real)
    access = Int[]
    egress = Int[]
    for j in stations
        from_o = W[o, j] <= limit
        to_d = W[j, d] <= limit
        if from_o && (!to_d || W[o, j] <= W[j, d])
            push!(access, j)
        elseif to_d
            push!(egress, j)
        end
    end
    return access, egress
end

"""
    add_darp_route_columns!(mapping, columns) -> Vector{Int}

Append the columns not already in the pool (same scenario, assignments and cost), reassigning
their `id` to the global position, and index them by scenario and rider. Returns the new ids.
"""
function add_darp_route_columns!(mapping::DARPRouteMap, columns::AbstractVector{DARPRouteColumn})::Vector{Int}
    ids = Int[]
    for c in columns
        key = _darp_column_key(c)
        key in mapping.column_keys && continue
        push!(mapping.column_keys, key)
        id = length(mapping.columns) + 1
        push!(mapping.columns, _darp_with_id(c, id))
        push!(mapping.columns_by_scenario[c.scenario], id)
        for r in c.riders
            push!(mapping.covering[c.scenario][r], id)
        end
        push!(ids, id)
    end
    return ids
end
