# The door-to-door-only search (exact, or the beam search when `config.beam_width > 0`). See README.md. Ported from DARPVCC.jl (2026-12-01), unchanged.

"""
    _door_search(dd, config; observe=nothing) -> (status, best_g, route, best_credited, harvested, statistics, open_bound)

Best-first in the arrival time over real schedules (exact). Routes are `(vertex, C, T)` lists from the start vertex at
time 0 (`T` = arrival; the departure from a visit is the next arrival minus the drive). `open_bound`: `Inf` when the
search finished; after a time limit the smallest bound of the labels left open (and the cutoff), so that
`min(best_g, open_bound)` is a valid lower bound on the minimum.

`config.beam_width > 0` (owner 2026-11-30: a heuristic on this label): a beam search (as DARPVCC.jl's candidate-departure search has) on
these labels: per stop and per `config.beam_bucket_s` seconds of arrival time (a cell) at most `beam_width` labels are
expanded, a label entering a full cell only in place of its worst label not yet expanded, ranked by bound. Every label
is a real route, so the value is >= the minimum; status `:heuristic` (or `:time_limit`), never a bound.

`config.compensated_dominance = false` (owner 2026-12-02, for an A/B): conventional dominance
(`_door_dominates_conventional`) in place of the capped test.

No record is ever cleared (owner 2026-12-02, as in DARPVCC.jl): clearing one that can no longer pay ("forgetting",
`_door_forget!`) changed no decision of the search and saved no measurable time (A/B: lab
`studies/darpvcc_departures/forget_ab.jl`); recover from StationSelection c2d9d0a.
"""
function _door_search(dd::DoorToDoorData, config::DARPPricingSettings; observe=nothing)
    t0 = time()
    base = dd.base
    stats = DepartureSearchStats()
    n = base.n_vertices
    nr = length(base.rider_index)
    labels = DoorLabel[]
    alive = Bool[]
    heap = Tuple{Float64, Int}[]
    frontier = [Int[] for _ in 1:n]
    filt = _is_metric(base, dd.reach)
    best_g = 0.0
    best_id = 0
    status = :optimal
    pool = HarvestPool()
    gbuf = zeros(nr)
    rbuf = zeros(nr)
    cutoff() = _bound_cutoff(base.fleet_dual)
    # beam search: `beam_pending[v, b]` = (bound, id) of the labels of cell (v, b) not yet expanded, `beam_done[v, b]` =
    # those expanded; `beam_done + length(pending) <= beam_width` in every cell
    beam = config.beam_width > 0
    K = config.beam_width
    Δb = config.beam_bucket_s
    nbk = !beam ? 0 : isfinite(dd.horizon) ? min(floor(Int, max(dd.horizon, 0.0) / Δb) + 2, 10_000) : 1
    beam_cell(T) = clamp(floor(Int, max(T, 0.0) / Δb) + 1, 1, nbk)
    beam_pending = [Tuple{Float64, Int}[] for _ in 1:(beam ? n : 0), _ in 1:nbk]
    beam_done = zeros(Int, beam ? n : 0, nbk)
    function beam_worst(pend)                      # the pending label with the largest bound
        local w = 1
        @inbounds for i in 2:length(pend)
            pend[i][1] > pend[w][1] && (w = i)
        end
        return w
    end
    function beam_drop!(j)                         # j leaves its cell's pending list (expanded, dominated, pruned)
        local pend = beam_pending[labels[j].vertex, beam_cell(labels[j].T)]
        local i = findfirst(x -> x[2] == j, pend)
        i === nothing || deleteat!(pend, i)
        return
    end
    function note_best!(g, id)
        if g < best_g - 1e-12
            best_g = g
            best_id = id
        end
    end
    function frontier_index(list, t)          # first position whose label arrives at `t` or later
        lo, hi = 1, length(list) + 1
        @inbounds while lo < hi
            mid = (lo + hi) >>> 1
            labels[list[mid]].T < t ? (lo = mid + 1) : (hi = mid)
        end
        return lo
    end
    capped = config.compensated_dominance
    function dominates(A, B)
        stats.dominance_tests += 1
        return capped ? _door_dominates(dd, A, B) : _door_dominates_conventional(A, B)
    end
    function offer!(L::DoorLabel)
        observe === nothing || observe(L)
        local id = length(labels) + 1
        push!(labels, L)
        push!(alive, true)
        note_best!(L.g, id)
        _harvest_offer!(pool, L.a, L.g, id, base.fleet_dual)
        local bc = 0
        if beam                                    # a full cell takes L only in place of a worse pending label
            bc = beam_cell(L.T)
            local cell = beam_pending[L.vertex, bc]
            if beam_done[L.vertex, bc] + length(cell) >= K &&
               (isempty(cell) || L.lb >= cell[beam_worst(cell)][1] - 1e-12)
                stats.beam_rejected += 1
                alive[id] = false
                return
            end
        end
        local list = frontier[L.vertex]
        for j in list                                  # who can dominate L: arrived no later
            labels[j].T > L.T + _DEP_TOL && break
            alive[j] || continue
            if dominates(labels[j], L)
                stats.dominated += 1
                alive[id] = false
                return
            end
        end
        for idx in frontier_index(list, L.T - _DEP_TOL):length(list)
            local j = list[idx]                        # whom L can dominate: arrived no earlier
            alive[j] || continue
            if dominates(L, labels[j])
                alive[j] = false
                beam && beam_drop!(j)
                stats.dominated += 1
            end
        end
        filter!(j -> alive[j], list)
        insert!(list, frontier_index(list, L.T), id)
        stats.peak_frontier = max(stats.peak_frontier, length(list))
        if beam                                    # L takes a slot; a full cell drops its worst pending label
            local pend = beam_pending[L.vertex, bc]
            if beam_done[L.vertex, bc] + length(pend) >= K && !isempty(pend)
                local w = beam_worst(pend)         # worse than L (tested above; slots were only freed since)
                alive[pend[w][2]] = false
                deleteat!(pend, w)
                stats.beam_evicted += 1
            end
            push!(pend, (L.lb, id))
        end
        _heap_push!(heap, (L.T, id))
        return
    end
    function store_pruned!(k, C, T, g, travel, a, parent)   # kept only to read the route back
        local id = length(labels) + 1
        push!(labels, DoorLabel(k, C, T, g, travel, a, _DEP_NO_F, _DEP_NO_F, _DEP_NO_F, NaN, parent))
        push!(alive, false)
        note_best!(g, id)
        _harvest_offer!(pool, a, g, id, base.fleet_dual)
        stats.pruned_by_bound += 1
        return
    end
    function emit(k, d, α1, parent)
        stats.generated += 1
        local C, T, g, travel, a = _door_child(dd, labels[parent], d, α1, k)
        local tot, _ = _door_gains!(gbuf, rbuf, dd, k, T, a, α1)
        local lb = g - tot
        if lb >= cutoff()
            store_pruned!(k, C, T, g, travel, a, parent)
            return
        end
        offer!(DoorLabel(k, C, T, g, travel, a, copy(α1), copy(gbuf), copy(rbuf), lb, parent))
        return
    end

    stats.generated += 1
    a0 = zeros(nr)
    α10 = fill(Inf, nr)
    G0 = zeros(nr)
    R0 = zeros(nr)
    tot0, _ = _door_gains!(G0, R0, dd, base.start_vertex, 0.0, a0, α10)
    offer!(DoorLabel(base.start_vertex, 0.0, 0.0, 0.0, 0.0, a0, α10, G0, R0, -tot0, 0))
    best_id == 0 && (best_id = 1)
    open_id = 0
    while !isempty(heap)
        (_, id) = _heap_pop!(heap)
        alive[id] || continue
        L = labels[id]
        if L.lb >= cutoff()
            stats.pruned_by_bound += 1
            beam && beam_drop!(id)                 # frees its slot
            continue
        end
        if beam                                    # its slot now counts as expanded
            beam_drop!(id)
            beam_done[L.vertex, beam_cell(L.T)] += 1
        end
        stats.expanded += 1
        if time() - t0 > config.time_limit_sec
            status = :time_limit
            open_id = id
            break
        end
        _door_expand!(emit, dd, L, id, filt, stats)
    end
    open_bound = Inf
    if status === :time_limit && beam
        open_bound = -Inf                          # the beam drops labels: no bound
    elseif status === :time_limit
        open_bound = labels[open_id].lb
        for (_, j) in heap
            alive[j] && (open_bound = min(open_bound, labels[j].lb))
        end
        open_bound = min(open_bound, cutoff())
    end
    function chain(id)
        local r = Tuple{Int, Float64, Float64}[]
        while id != 0
            local lab = labels[id]
            push!(r, (lab.vertex, lab.C, lab.T))
            id = lab.parent
        end
        return reverse!(r)
    end
    beam && status === :optimal && (status = :heuristic)     # finished, but not exhaustive
    route = chain(best_id)
    best_credited = [p for p in eachindex(labels[best_id].a) if labels[best_id].a[p] > 1e-12]
    harvested = [(g, chain(id)) for (g, id) in _harvest_selection(pool)]
    statistics = Dict{String, Any}(
        "search" => "door_to_door_only", "pricer" => "door_to_door_only",
        "dominance" => capped ? "capped" : "conventional",
        "beam_width" => config.beam_width, "beam_bucket_s" => config.beam_bucket_s, "beam_cells" => nbk,
        "beam_rejected" => stats.beam_rejected, "beam_evicted" => stats.beam_evicted,
        "generated" => stats.generated, "expanded" => stats.expanded, "dominated" => stats.dominated,
        "pruned_by_bound" => stats.pruned_by_bound, "peak_frontier" => stats.peak_frontier, "trace_entries" => length(labels),
        "departures" => stats.departures, "departures_skipped" => stats.departures_skipped,
        "dominance_tests" => stats.dominance_tests, "next_station_filter" => filt, "moves_skipped" => stats.moves_skipped,
        "riders" => nr, "pickup_options" => length(base.pick_rider), "pairs" => length(base.pair_pick),
        "drop_offs" => sum(length, dd.drop_vertex; init=0), "search_sec" => time() - t0, "harvested" => length(pool),
        "open_bound" => open_bound,
    )
    return (status=status, best_g=best_g, route=route, best_credited=best_credited, harvested=harvested,
            statistics=statistics, open_bound=open_bound)
end
