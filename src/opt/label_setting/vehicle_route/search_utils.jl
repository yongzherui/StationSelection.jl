"""
Helpers of the door-to-door-only label search (ported from DARPVCC.jl's `search_utils.jl`,
`harvest.jl` and the search statistics of `candidate_departures/types.jl`, 2026-12-01): a binary
min-heap of `(arrival time, label id)` for best-first in time, the shortest drive times between
pricing vertices, the metric test the next-station filter relies on, the search statistics, and
column harvesting.
"""

const _DEP_TOL = 1e-9
const _DEP_NO_F = Float64[]          # record vectors of pruned labels (never read)

mutable struct DepartureSearchStats
    generated::Int
    expanded::Int
    dominated::Int
    pruned_by_bound::Int
    peak_frontier::Int
    departures::Int            # departure choices generated
    departures_skipped::Int    # departure choices dropped: no pickup record changes
    moves_skipped::Int         # next-station filter
    dominance_tests::Int       # pairs compared
    beam_rejected::Int         # beam search: labels refused by a full cell
    beam_evicted::Int          # beam search: labels not yet expanded, replaced by a better one
end
DepartureSearchStats() = DepartureSearchStats(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)

function _heap_push!(h::Vector{Tuple{Float64, Int}}, x::Tuple{Float64, Int})
    push!(h, x)
    i = length(h)
    @inbounds while i > 1
        j = i >> 1
        h[j][1] <= h[i][1] && break
        h[i], h[j] = h[j], h[i]
        i = j
    end
    return h
end

function _heap_pop!(h::Vector{Tuple{Float64, Int}})::Tuple{Float64, Int}
    top = h[1]
    last = pop!(h)
    isempty(h) && return top
    h[1] = last
    i, n = 1, length(h)
    @inbounds while true
        l, r = 2i, 2i + 1
        m = i
        l <= n && h[l][1] < h[m][1] && (m = l)
        r <= n && h[r][1] < h[m][1] && (m = r)
        m == i && break
        h[i], h[m] = h[m], h[i]
        i = m
    end
    return top
end

"""Shortest drive times between pricing vertices (Floyd-Warshall): no route reaches `k` from `v` sooner."""
function _shortest_drive(data::DARPPricingData)::Matrix{Float64}
    D = copy(data.drive)
    n = data.n_vertices
    @inbounds for v in 1:n
        D[v, v] = 0.0
    end
    @inbounds for m in 1:n, i in 1:n
        Dim = D[i, m]
        isfinite(Dim) || continue
        for j in 1:n
            v = Dim + D[m, j]
            v < D[i, j] && (D[i, j] = v)
        end
    end
    return D
end

"""
`drive` is metric (every entry equals the shortest path `reach`): then a visit nobody boards or alights at can be
removed from any route without losing a credit or adding travel, since waiting replaces it. The next-station filter
relies on it, so the search applies the filter only on metric data. `read_routing_costs_from_segments` closes the
segment graph with shortest paths, so data read from files are metric; only a hand-built matrix can fail this.
"""
_is_metric(data::DARPPricingData, reach::Matrix{Float64}) =
    all(data.drive[i, j] <= reach[i, j] + 1e-6 * max(1.0, reach[i, j])
        for i in 1:data.n_vertices, j in 1:data.n_vertices if i != j)

"""
Column harvesting: while the search runs, keep the best label for every distinct SIGNATURE -- the set of riders
whose reward the label has credited (`a[p] > 0`) -- among labels whose reduced cost `g - fleet_dual` is negative. The
pricing result returns all of them, best first, as columns. The search still finds the single best route exactly
(certification depends only on that); the others are the extra routes a round adds to the master.
"""
const HarvestPool = Dict{Vector{Int}, Tuple{Float64, Int}}   # signature => (g, label id)

"""Offer a label to the harvest: kept if its reduced cost is negative and best for its signature."""
@inline function _harvest_offer!(pool::HarvestPool, a::Vector{Float64}, g::Float64, id::Int, fleet_dual::Float64)
    g - fleet_dual < -1e-9 || return
    _harvest_offer_signature!(pool, [p for p in eachindex(a) if a[p] > 1e-12], g, id)
    return
end

"""Offer a label with a negative reduced cost and signature `sig` (sorted rider positions): kept if best for it."""
@inline function _harvest_offer_signature!(pool::HarvestPool, sig::Vector{Int}, g::Float64, id::Int)
    isempty(sig) && return
    old = get(pool, sig, nothing)
    (old === nothing || g < old[1] - 1e-12) && (pool[sig] = (g, id))
    return
end

"""The harvested (g, id) pairs, best first."""
_harvest_selection(pool::HarvestPool) = sort!(collect(values(pool)); by=first)

"""The bound below which a label must be able to go to be kept: the fleet dual (a negative reduced cost)."""
@inline _bound_cutoff(fleet_dual::Float64) = fleet_dual - 1e-9
