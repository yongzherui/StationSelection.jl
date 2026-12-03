# The door-to-door-only search (exact, or the beam search when `config.beam_width > 0`). See README.md. As DARPVCC.jl's
# (2026-12-02), plus conventional dominance as an option.

"""
    _door_search(dd, config; observe=nothing) -> (status, best_g, route, best_credited, harvested, statistics, open_bound)

Best-first in the arrival time over real schedules (exact). `best_g`: the least `cost` (τ - Σ_p ρ_p) of a label, 0 for
the empty route. Routes are `(vertex, drive, arrival)` lists from the start vertex at time 0 (the departure from a visit
is the next arrival minus the drive). `open_bound`: `Inf` when the
search finished; after a time limit the smallest bound of the labels left open (and the cutoff), so that
`min(best_g, open_bound)` is a valid lower bound on the minimum.

A label is offered (`offer!`): it joins the harvest, then is dropped if a label at its stop dominates it, else drops
the labels it dominates and waits in the heap; a child whose lower bound cannot go below the fleet dual is kept only to
read the route back (`store_pruned!`).

`config.beam_width > 0` (owner 2026-11-30: a heuristic on this label): a beam search (as DARPVCC.jl's candidate-departure
search has) on these labels (`beam.jl`). Every label is a real route, so the value is >= the minimum; status `:heuristic` (or
`:time_limit`), never a bound.

`config.compensated_dominance = false` (owner 2026-12-02, for an A/B): conventional dominance
(`_door_dominates_conventional`) in place of the capped test.

No best pickup is ever cleared (owner 2026-12-02, as in DARPVCC.jl): clearing one that can no longer pay ("forgetting")
changed no decision of the search and saved no measurable time (A/B: lab `studies/darpvcc_departures/forget_ab.jl`);
recover from StationSelection c2d9d0a.
"""
function _door_search(dd::DoorToDoorData, config::DARPPricingSettings; observe=nothing)
    t0 = time()
    base = dd.base
    stats = DepartureSearchStats()
    n = base.n_vertices
    nr = length(base.rider_index)
    labels = DoorLabel[]
    alive = Bool[]
    heap = Tuple{Float64, Int}[]                     # (arrival, id): best-first in the arrival time
    frontier = [Int[] for _ in 1:n]                  # per stop: its live labels, by arrival
    filt = _is_metric(base, dd.reach)
    best_g = 0.0
    best_id = 0
    status = :optimal
    pool = HarvestPool()
    bounds_buf = Vector{DoorRiderBound}(undef, nr)
    cutoff() = _bound_cutoff(base.fleet_dual)
    beam = _door_beam(config, n, dd.horizon)
    beam_on = _door_beam_on(beam)
    function note_best!(cost, id)
        if cost < best_g - 1e-12
            best_g = cost
            best_id = id
        end
    end
    harvest!(riders, cost, id) = _door_harvest_offer!(pool, riders, cost, id, base.fleet_dual)
    function frontier_index(list, t)                 # first position whose label arrives at `t` or later
        lo, hi = 1, length(list) + 1
        @inbounds while lo < hi
            mid = (lo + hi) >>> 1
            labels[list[mid]].arrival < t ? (lo = mid + 1) : (hi = mid)
        end
        return lo
    end
    capped = config.compensated_dominance
    function dominates(A, B)
        stats.dominance_tests += 1
        return capped ? _door_dominates(dd, A, B) : _door_dominates_conventional(dd, A, B)
    end
    function offer!(L::DoorLabel)
        observe === nothing || observe(L)
        local id = length(labels) + 1
        push!(labels, L)
        push!(alive, true)
        note_best!(L.cost, id)
        harvest!(L.riders, L.cost, id)
        if beam_on && _door_beam_rejects(beam, L.vertex, L.arrival, L.lower_bound)
            stats.beam_rejected += 1
            alive[id] = false
            return
        end
        local list = frontier[L.vertex]
        for j in list                                # who can dominate L: arrived no later
            labels[j].arrival > L.arrival + _DEP_TOL && break
            alive[j] || continue
            if dominates(labels[j], L)
                stats.dominated += 1
                alive[id] = false
                return
            end
        end
        for idx in frontier_index(list, L.arrival - _DEP_TOL):length(list)
            local j = list[idx]                      # whom L can dominate: arrived no earlier
            alive[j] || continue
            if dominates(L, labels[j])
                alive[j] = false
                beam_on && _door_beam_drop!(beam, labels[j].vertex, labels[j].arrival, j)
                stats.dominated += 1
            end
        end
        filter!(j -> alive[j], list)
        insert!(list, frontier_index(list, L.arrival), id)
        stats.peak_frontier = max(stats.peak_frontier, length(list))
        if beam_on
            local evicted = _door_beam_take!(beam, L.vertex, L.arrival, L.lower_bound, id)
            if evicted != 0
                alive[evicted] = false
                stats.beam_evicted += 1
            end
        end
        _heap_push!(heap, (L.arrival, id))
        return
    end
    function store_pruned!(k, drive, arrival, cost, travel, riders, parent)   # kept only to read the route back
        local id = length(labels) + 1
        push!(labels, DoorLabel(k, drive, arrival, cost, travel, riders, _DOOR_NO_BOUNDS, NaN, parent))
        push!(alive, false)
        note_best!(cost, id)
        harvest!(riders, cost, id)
        stats.pruned_by_bound += 1
        return
    end
    function emit(k, departure, leaving, parent)
        stats.generated += 1
        local drive, arrival, cost, travel, riders = _door_child(dd, labels[parent], departure, leaving, k)
        local lb = cost - _door_bounds!(bounds_buf, dd, k, arrival, riders)
        if lb >= cutoff()
            store_pruned!(k, drive, arrival, cost, travel, riders, parent)
            return
        end
        offer!(DoorLabel(k, drive, arrival, cost, travel, riders, copy(bounds_buf), lb, parent))
        return
    end

    stats.generated += 1
    riders0 = fill(_DOOR_NOBODY, nr)
    bounds0 = Vector{DoorRiderBound}(undef, nr)
    U0 = _door_bounds!(bounds0, dd, base.start_vertex, 0.0, riders0)
    offer!(DoorLabel(base.start_vertex, 0.0, 0.0, 0.0, 0.0, riders0, bounds0, -U0, 0))
    best_id == 0 && (best_id = 1)
    open_id = 0
    while !isempty(heap)
        (_, id) = _heap_pop!(heap)
        alive[id] || continue
        L = labels[id]
        if L.lower_bound >= cutoff()
            stats.pruned_by_bound += 1
            beam_on && _door_beam_drop!(beam, L.vertex, L.arrival, id)      # frees its slot
            continue
        end
        beam_on && _door_beam_expanded!(beam, L.vertex, L.arrival, id)
        stats.expanded += 1
        if time() - t0 > config.time_limit_sec
            status = :time_limit
            open_id = id
            break
        end
        _door_expand!(emit, dd, L, id, filt, stats)
    end
    open_bound = Inf
    if status === :time_limit && beam_on
        open_bound = -Inf                            # the beam drops labels: no bound
    elseif status === :time_limit
        open_bound = labels[open_id].lower_bound
        for (_, j) in heap
            alive[j] && (open_bound = min(open_bound, labels[j].lower_bound))
        end
        open_bound = min(open_bound, cutoff())
    end
    function chain(id)
        local r = Tuple{Int, Float64, Float64}[]
        while id != 0
            local lab = labels[id]
            push!(r, (lab.vertex, lab.drive, lab.arrival))
            id = lab.parent
        end
        return reverse!(r)
    end
    beam_on && status === :optimal && (status = :heuristic)     # finished, but not exhaustive
    route = chain(best_id)
    best_credited = _door_served(labels[best_id].riders)
    harvested = [(g, chain(id)) for (g, id) in _harvest_selection(pool)]
    statistics = Dict{String, Any}(
        "search" => "door_to_door_only", "pricer" => "door_to_door_only",
        "beam_width" => config.beam_width, "beam_bucket_s" => config.beam_bucket_s, "beam_cells" => beam.cells,
        "beam_rejected" => stats.beam_rejected, "beam_evicted" => stats.beam_evicted,
        "dominance" => capped ? "capped" : "conventional",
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

"""The riders a label serves: those with a completed pair (prize > 1e-12, as a pair completes only above its rider's
prize by 1e-12)."""
_door_served(riders::Vector{DoorRider}) = [p for p in eachindex(riders) if riders[p].best_pair != 0]

"""Offer a label to the harvest (`search_utils.jl`): its signature is the riders it serves."""
@inline function _door_harvest_offer!(pool::HarvestPool, riders::Vector{DoorRider}, cost::Float64, id::Int,
                                      fleet_dual::Float64)
    cost - fleet_dual < -1e-9 || return
    _harvest_offer_signature!(pool, _door_served(riders), cost, id)
    return
end
