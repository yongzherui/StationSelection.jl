export DARPDuals, darp_column_reduced_cost

"""
The real-valued instance of one scenario that the door-to-door-only search, exact re-timing and
the greedy seeds read (ported from DARPVCC.jl's `ContinuousPricingData`, 2026-12-01). No time
grid: every time is in seconds. No ride-time limit (see `AbstractDARPFormulation`).

Vertices `1:n_vertices` are the candidate stations (`is_stop`), then the start station if it is
not a candidate. Riders are the scenario's riders with at least one usable (pickup option,
drop-off) pair; `rider_index[p]` maps back to `mapping.riders[s]`. Pickup options `q` (flattened
over riders, a rider's options consecutive): `pick_rider[q]`, `pick_vertex[q]`, window
`[pick_early[q], pick_late[q]]` (walk arrival `e`, pickup deadline `l`), access cost
`pick_cost[q]` (`α`: walking cost plus the negated linking dual of that station); `picks_at[v]`.
Pairs `i` (flattened over options): `pair_pick[i]`, `pair_vertex[i]` (drop-off vertex),
`pair_deadline[i]` (`D`, the door-to-door limit at the stop), `pair_drop_cost[i]` (`γ`: egress
walking cost plus the negated linking dual), `pair_reward[i]` (`ρ = π - α - γ > 0`); `pairs_of[q]`
and `drops_at[v]` index them. `max_reward[p]`: the rider's best `ρ`; `last_useful[p]`: the latest
drop-off deadline of its pairs; `horizon`: the largest of those.
"""
struct DARPPricingData
    scenario::Int
    n_vertices::Int
    vertex_station::Vector{Int}
    start_vertex::Int
    is_stop::BitVector
    drive::Matrix{Float64}
    cost::Matrix{Float64}
    horizon::Float64

    rider_index::Vector{Int}
    max_reward::Vector{Float64}
    last_useful::Vector{Float64}

    pick_rider::Vector{Int}
    pick_vertex::Vector{Int}
    pick_early::Vector{Float64}
    pick_late::Vector{Float64}
    pick_cost::Vector{Float64}
    picks_at::Vector{Vector{Int}}
    pairs_of::Vector{Vector{Int}}

    pair_pick::Vector{Int}
    pair_vertex::Vector{Int}
    pair_deadline::Vector{Float64}
    pair_drop_cost::Vector{Float64}
    pair_reward::Vector{Float64}
    drops_at::Vector{Vector{Int}}

    fleet_dual::Float64
end

"""
    DARPDuals(coverage, link, fleet)

The duals of one scenario's rows in a DARP formulation's master: `coverage[r] >= 0` per rider,
`link[(r, station_idx)] <= 0` per linking row (missing = 0), `fleet <= 0`.
"""
struct DARPDuals
    coverage::Vector{Float64}
    link::Dict{Tuple{Int, Int}, Float64}
    fleet::Float64
end

"""Zero duals except `coverage` (seeds, tests)."""
DARPDuals(coverage::AbstractVector{<:Real}) = DARPDuals(Float64.(coverage), Dict{Tuple{Int, Int}, Float64}(), 0.0)

"""Reduced cost of a column under one scenario's duals: cost - Σ π_r - Σ (μ_{r,j} + μ_{r,k}) - fleet dual."""
function darp_column_reduced_cost(c::DARPRouteColumn, duals::DARPDuals)::Float64
    rc = c.cost - duals.fleet
    for (r, j, k) in c.assignments
        rc -= duals.coverage[r] + get(duals.link, (r, j), 0.0) + get(duals.link, (r, k), 0.0)
    end
    return rc
end

"""
    _darp_pricing_data(problem, formulation, mapping, s, duals) -> DARPPricingData

Per rider, pickup options with window `[e, l]` and pairs with drop-off deadline `D` and reward
`ρ = π - α - γ > 0`. Every filter is a necessary condition (board >= e, ride >= stop-to-stop
drive). Riders no route can serve (`mapping.unservable[s]`) are left out.
"""
function _darp_pricing_data(problem::StationSelectionProblem, formulation::AbstractDARPFormulation,
                            mapping::DARPRouteMap, s::Int, duals::DARPDuals)::DARPPricingData
    data = problem.data
    vertex_station = copy(mapping.candidate_indices)
    is_stop = trues(length(vertex_station))
    # the start: the start station's vertex (a stop, or appended as a non-stop vertex); when vehicles start anywhere
    # (start_station_idx 0) a non-stop vertex of no station, 0 s to every stop and never entered (Inf)
    start_vertex = mapping.start_station_idx == 0 ? nothing : findfirst(==(mapping.start_station_idx), vertex_station)
    if start_vertex === nothing
        push!(vertex_station, mapping.start_station_idx)
        push!(is_stop, false)
        start_vertex = length(vertex_station)
    end
    nv = length(vertex_station)
    vertex_of = Dict(st => v for (v, st) in enumerate(vertex_station) if st != 0)
    Tm = data.routing_costs
    W = data.walking_costs
    drive = [vertex_station[i] == 0 ? 0.0 : vertex_station[j] == 0 ? Inf : Float64(Tm[vertex_station[i], vertex_station[j]])
             for i in 1:nv, j in 1:nv]
    for i in 1:nv
        drive[i, i] = 0.0
    end
    cost = [vertex_station[j] == 0 && i != j ? Inf : formulation.drive_time_weight * drive[i, j] for i in 1:nv, j in 1:nv]
    for i in 1:nv, j in 1:nv
        (i == j || vertex_station[i] == 0 || vertex_station[j] == 0) && continue
        (isfinite(drive[i, j]) && drive[i, j] > 0) || throw(ArgumentError(
            "DARP formulation pricing needs finite positive drive times between different stations " *
            "(stations $(vertex_station[i]) -> $(vertex_station[j]): $(drive[i, j]))"))
    end
    w = formulation.walk_cost_weight

    rider_index = Int[]; max_reward = Float64[]; last_useful = Float64[]
    pick_rider = Int[]; pick_vertex = Int[]; pick_early = Float64[]; pick_late = Float64[]; pick_cost = Float64[]
    pairs_of = Vector{Int}[]
    pair_pick = Int[]; pair_vertex = Int[]; pair_deadline = Float64[]; pair_drop_cost = Float64[]
    pair_reward = Float64[]

    unservable = Set(mapping.unservable[s])
    for (r, rd) in enumerate(mapping.riders[s])
        r in unservable && continue
        π = duals.coverage[r]
        π > 0 || continue
        p = length(rider_index) + 1
        options = Tuple{Int, Float64, Float64, Float64, Vector{NTuple{4, Float64}}}[]
        for j in rd.access
            e = rd.release_s + W[rd.origin_idx, j]
            l = rd.latest_board_s
            (isfinite(e) && e <= l + 1e-9) || continue
            α = w * rd.pax * W[rd.origin_idx, j] - get(duals.link, (r, j), 0.0)
            pairs = NTuple{4, Float64}[]
            for k in rd.egress
                k == j && continue
                τ = Tm[j, k]
                D = rd.latest_arrival_s - W[k, rd.dest_idx]
                (isfinite(τ) && isfinite(D) && e + τ <= D + 1e-9) || continue
                γ = w * rd.pax * W[k, rd.dest_idx] - get(duals.link, (r, k), 0.0)
                ρ = π - α - γ
                ρ > 0 || continue
                push!(pairs, (Float64(vertex_of[k]), D, γ, ρ))
            end
            isempty(pairs) || push!(options, (vertex_of[j], e, l, α, pairs))
        end
        isempty(options) && continue
        push!(rider_index, r)
        best = 0.0
        useful = 0.0
        for (vj, e, l, α, pairs) in options
            q = length(pick_rider) + 1
            push!(pick_rider, p); push!(pick_vertex, vj)
            push!(pick_early, e); push!(pick_late, l); push!(pick_cost, α)
            push!(pairs_of, Int[])
            for (vk, D, γ, ρ) in pairs
                push!(pair_pick, q); push!(pair_vertex, Int(vk))
                push!(pair_deadline, D); push!(pair_drop_cost, γ); push!(pair_reward, ρ)
                push!(pairs_of[q], length(pair_pick))
                best = max(best, ρ)
                useful = max(useful, D)
            end
        end
        push!(max_reward, best)
        push!(last_useful, useful)
    end
    picks_at = [Int[] for _ in 1:nv]
    drops_at = [Int[] for _ in 1:nv]
    for q in eachindex(pick_vertex)
        push!(picks_at[pick_vertex[q]], q)
    end
    for i in eachindex(pair_vertex)
        push!(drops_at[pair_vertex[i]], i)
    end
    horizon = isempty(last_useful) ? 0.0 : maximum(last_useful)
    return DARPPricingData(s, nv, vertex_station, start_vertex, is_stop, drive, cost, horizon,
        rider_index, max_reward, last_useful, pick_rider, pick_vertex, pick_early, pick_late, pick_cost,
        picks_at, pairs_of, pair_pick, pair_vertex, pair_deadline, pair_drop_cost, pair_reward, drops_at,
        duals.fleet)
end
