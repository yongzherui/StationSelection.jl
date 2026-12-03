"""
Exhaustive enumeration of a DARP formulation's route universe over the candidate stations, for
TINY instances only (`DirectMIPSolver`, and the tests' reference every pricer is checked
against). Ported from DARPVCC.jl's `enumeration.jl` (2026-12-01). It shares no code with the
pricer except the timing oracle (`_darp_schedule_earliest!`).

Depth-first over event sequences from the start station. A sequence is extended by picking up a
rider not yet served at one of their access stations, or dropping an on-board rider at one of
their egress stations other than where they boarded, and kept only if the timing oracle finds a
timing (an infeasible prefix has no feasible extension). With shortest-path drive times and
waiting allowed a detour never helps, so routes hold service events only. Every time the vehicle
becomes empty the sequence so far is a complete route.

Columns with the same ASSIGNMENT (riders and each rider's boarding and alighting stations) touch
the same master rows and differ only in cost, so the cheapest route per assignment is kept.
"""

export enumerate_darp_route_columns

mutable struct _DARPEnumerationState
    stations::Vector{Int}
    riders_seq::Vector{Int}
    is_pickup::Vector{Bool}
    times::Vector{Float64}
    onboard::Vector{Int}
    board_station::Dict{Int, Int}
    served::BitVector
    nodes::Int
    routes::Int
    truncated::Bool
    best::Dict{Vector{Tuple{Int, Int, Int}}, DARPRouteColumn}
end

"""
    enumerate_darp_route_columns(problem, formulation, mapping; max_routes, time_limit_sec)
        -> (columns, stats)

All routes of every scenario (cheapest per assignment), ids still to be assigned. `stats`:
`"enumeration_truncated"` (a budget fired: the pool may be incomplete), `"enumeration_nodes"`,
`"enumeration_routes"`, `"enumeration_columns"`, `"enumeration_sec"`.
"""
function enumerate_darp_route_columns(problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                                      mapping::DARPRouteMap; max_routes::Int, time_limit_sec::Float64)
    t0 = time()
    deadline = t0 + time_limit_sec
    columns = DARPRouteColumn[]
    nodes = 0
    routes = 0
    truncated = false
    for (s, rd) in enumerate(mapping.riders)
        ctx = DARPRouteContext(problem, formulation, mapping; scenario=s)
        unservable = Set(mapping.unservable[s])
        candidates = [r for r in eachindex(rd) if !(r in unservable)]
        st = _DARPEnumerationState(Int[], Int[], Bool[], Float64[], Int[], Dict{Int, Int}(), falses(length(rd)),
                                   0, 0, false, Dict{Vector{Tuple{Int, Int, Int}}, DARPRouteColumn}())
        _darp_enumerate!(st, s, rd, candidates, ctx, formulation, max_routes - routes, deadline)
        nodes += st.nodes
        routes += st.routes
        truncated |= st.truncated
        append!(columns, sort!(collect(values(st.best)); by=c -> c.assignments))
        truncated && break
    end
    stats = Dict{String, Any}("enumeration_truncated" => truncated, "enumeration_nodes" => nodes,
                              "enumeration_routes" => routes, "enumeration_columns" => length(columns),
                              "enumeration_sec" => time() - t0)
    return columns, stats
end

_darp_enum_ok!(st, rd, ctx) = _darp_schedule_earliest!(st.times, st.stations, st.riders_seq, st.is_pickup, rd, ctx)

function _darp_enum_push!(st, r, station, pickup)
    push!(st.stations, station); push!(st.riders_seq, r); push!(st.is_pickup, pickup)
    return
end

function _darp_enum_pop!(st)
    pop!(st.stations); pop!(st.riders_seq); pop!(st.is_pickup)
    return
end

function _darp_enumerate!(st::_DARPEnumerationState, s::Int, rd::Vector{DARPRider}, candidates::Vector{Int},
                          ctx::DARPRouteContext, formulation::AbstractDARPFormulation, max_routes::Int, deadline::Float64)
    st.truncated && return
    if st.routes >= max_routes || (st.nodes % 1024 == 0 && time() > deadline)
        st.truncated = true
        return
    end
    for (i, r) in enumerate(st.onboard)                       # drop-offs
        b = st.board_station[r]
        for e in rd[r].egress
            e == b && continue
            _darp_enum_push!(st, r, e, false)
            if _darp_enum_ok!(st, rd, ctx)
                st.nodes += 1
                deleteat!(st.onboard, i)
                isempty(st.onboard) && _darp_enum_record!(st, s, rd, ctx, formulation)
                _darp_enumerate!(st, s, rd, candidates, ctx, formulation, max_routes, deadline)
                insert!(st.onboard, i, r)
            end
            _darp_enum_pop!(st)
            st.truncated && return
        end
    end
    for r in candidates                                       # pickups
        st.served[r] && continue
        for a in rd[r].access
            _darp_enum_push!(st, r, a, true)
            if _darp_enum_ok!(st, rd, ctx)
                st.nodes += 1
                st.served[r] = true
                st.board_station[r] = a
                push!(st.onboard, r)
                _darp_enumerate!(st, s, rd, candidates, ctx, formulation, max_routes, deadline)
                pop!(st.onboard)
                delete!(st.board_station, r)
                st.served[r] = false
            end
            _darp_enum_pop!(st)
            st.truncated && return
        end
    end
    return
end

function _darp_enum_record!(st, s, rd, ctx, formulation)
    st.routes += 1
    events = [DARPRouteEvent(st.riders_seq[i], st.stations[i], st.is_pickup[i] ? :pickup : :dropoff, st.times[i])
              for i in eachindex(st.stations)]
    col = _darp_column_from_events(s, events, rd, ctx, formulation, "enumeration")
    old = get(st.best, col.assignments, nothing)
    (old === nothing || col.cost < old.cost - 1e-9) && (st.best[col.assignments] = col)
    return
end
