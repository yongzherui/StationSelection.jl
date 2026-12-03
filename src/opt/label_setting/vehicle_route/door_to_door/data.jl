# The door-to-door-only instance of a scenario: per rider its pickup options and drop-off stops, their walking costs,
# windows and deadlines, and the prize of every pair; the checks the label relies on. See README.md.

struct DoorToDoorData
    base::DARPPricingData
    reach::Matrix{Float64}                      # shortest drive times between pricing vertices
    dual::Vector{Float64}                       # per rider position: coverage dual π_p
    access_cost::Vector{Float64}                # per option: α_q
    options_of::Vector{UnitRange{Int}}          # per rider: its options (consecutive)
    drop_vertex::Vector{Vector{Int}}            # per rider: its drop-off stops k
    drop_deadline::Vector{Vector{Float64}}      # per rider: D_k
    drop_cost::Vector{Vector{Float64}}          # per rider: γ_k
    drops_here::Vector{Vector{Tuple{Int, Int}}} # per vertex: (rider, position in its drop-off lists)
    pick_late::Vector{Float64}                  # per option: pickup deadline cut to its last useful departure (A4)
    pair_offset::Vector{Int}                    # per option q: its pair with drop-off stop `at` is pair_offset[q] + at
    pair_option::Vector{Int}                    # per pair: its pickup option
    pair_prize::Vector{Float64}                 # per pair: ρ_pjk = π_p - α_q - γ_k (any sign)
    horizon::Float64                            # the last drop-off deadline
end

# The pairs of the instance: every pickup option of a rider with every drop-off stop of it (`at`: the stop's position
# in the rider's drop-off lists), numbered option by option. Not the pricing data's pair list `base.pairs_of`, which
# keeps only the pairs timing allows from the earliest boarding: a route completes a pair only when it reaches the
# drop-off stop by its deadline, which the label checks, and only when the prize is positive.

"""The pair of option `q` (pickup) with its rider's drop-off stop at position `at`."""
@inline _door_pair(dd::DoorToDoorData, q::Integer, at::Integer)::Int32 = @inbounds Int32(dd.pair_offset[q] + at)

"""The walking cost of option `q` (the access cost α_q, σ_p when `q` is the rider's best pickup); `Inf` for none (0)."""
@inline _door_walk_cost(dd::DoorToDoorData, q::Integer)::Float64 = q == 0 ? Inf : @inbounds dd.access_cost[q]

"""The prize of pair `c` (ρ_p when `c` is the rider's best completed pair); `0` for none (0)."""
@inline _door_prize(dd::DoorToDoorData, c::Integer)::Float64 = c == 0 ? 0.0 : @inbounds dd.pair_prize[c]

"""Pair `c` as `(pickup vertex j, drop-off vertex k)`, for reading a label's best completed pair."""
function _door_pair_stops(dd::DoorToDoorData, c::Integer)
    q = dd.pair_option[c]
    return dd.base.pick_vertex[q], dd.drop_vertex[dd.base.pick_rider[q]][c - dd.pair_offset[q]]
end

"""
The door-to-door-only instance of a scenario from the pricing data `base`: per option its access
cost, per rider its drop-off stops with deadlines and egress costs. Checks that every pair's
reward splits into dual, access and egress cost, that a drop-off stop's deadline and cost depend
on the rider and stop only, that no pickup vertex of a rider is one of its drop-off vertices
(assumption (A3)), and that the pair set is the one timing allows. Per option its pickup deadline
is cut to the last departure from its stop that still reaches one of its drop-off stops by the
deadline (assumption (A4), below). And the prize of every pair (computed as `π_p - α_q - γ_k`, the
expression the label's prizes always had).
"""
function _door_to_door_data(base::DARPPricingData, duals::DARPDuals)::DoorToDoorData
    nr = length(base.rider_index)
    nv = base.n_vertices
    nq = length(base.pick_rider)
    reach = _shortest_drive(base)
    dual = [duals.coverage[base.rider_index[p]] for p in 1:nr]
    options_of = Vector{UnitRange{Int}}(undef, nr)
    q = 1
    for p in 1:nr
        q1 = q
        while q <= nq && base.pick_rider[q] == p
            q += 1
        end
        options_of[p] = q1:(q - 1)
    end
    access_cost = copy(base.pick_cost)
    drop_vertex = [Int[] for _ in 1:nr]
    drop_deadline = [Float64[] for _ in 1:nr]
    drop_cost = [Float64[] for _ in 1:nr]
    for p in 1:nr, q in options_of[p], i in base.pairs_of[q]
        k = base.pair_vertex[i]
        γ = base.pair_drop_cost[i]
        abs(base.pair_reward[i] - (dual[p] - access_cost[q] - γ)) <= 1e-7 * max(1.0, abs(dual[p])) ||
            error("door_to_door_only: the reward of pair $i does not split into dual and costs")
        at = findfirst(==(k), drop_vertex[p])
        if at === nothing
            push!(drop_vertex[p], k)
            push!(drop_deadline[p], base.pair_deadline[i])
            push!(drop_cost[p], γ)
        else
            abs(drop_deadline[p][at] - base.pair_deadline[i]) <= 1e-9 ||
                error("door_to_door_only: the drop-off deadline of rider $p at vertex $k depends on the option")
            abs(drop_cost[p][at] - γ) <= 1e-9 * max(1.0, abs(γ)) ||
                error("door_to_door_only: the egress cost of rider $p at vertex $k depends on the option")
        end
    end
    for p in 1:nr, q in options_of[p]
        base.pick_vertex[q] in drop_vertex[p] && throw(ArgumentError(
            "door_to_door_only: station index $(base.vertex_station[base.pick_vertex[q]]) is both a pickup and a " *
            "drop-off station of rider $(base.rider_index[p]); the label assumes (A3): no station is both for one rider"))
    end
    for p in 1:nr, q in options_of[p]
        j = base.pick_vertex[q]
        for (at, k) in enumerate(drop_vertex[p])
            dual[p] - access_cost[q] - drop_cost[p][at] > 1e-12 || continue
            base.pick_early[q] + reach[j, k] <= drop_deadline[p][at] + _DEP_TOL || continue
            any(i -> base.pair_vertex[i] == k, base.pairs_of[q]) ||
                throw(ArgumentError("pricer :door_to_door_only: option $q (vertex $j) reaches drop-off vertex $k " *
                                    "by its deadline but is not a pair of the pricing data (drive times not shortest paths?)"))
        end
    end
    drops_here = [Tuple{Int, Int}[] for _ in 1:nv]
    for p in 1:nr, (at, k) in enumerate(drop_vertex[p])
        push!(drops_here[k], (p, at))
    end
    # (A4) monotone windows (owner 2026-12-02): option q at stop j may board only while some drop-off stop k of a pair
    # of q can still be reached by its deadline, so its deadline is min(l, max_k (D_k - drive(j, k))). No pair a route
    # serves is lost: on visits a < b, arrival_a <= departure_a <= arrival_b - drive(j, k) <= D_k - drive(j, k) (drive
    # times are shortest). And every visit within the cut deadline can still reach the k attaining the maximum, as
    # e + drive(j, k) <= D_k for every pair: a rider who can board there can still be delivered.
    pick_late = Vector{Float64}(undef, nq)
    for q in 1:nq
        j = base.pick_vertex[q]
        last = maximum((base.pair_deadline[i] - reach[j, base.pair_vertex[i]] for i in base.pairs_of[q]); init=-Inf)
        pick_late[q] = min(base.pick_late[q], last)
        base.pick_early[q] <= pick_late[q] + _DEP_TOL ||
            error("door_to_door_only: option $q's window [$(base.pick_early[q]), $(pick_late[q])] is empty after the cut")
    end
    pair_offset = zeros(Int, nq)
    pair_option = Int[]
    pair_prize = Float64[]
    for p in 1:nr, q in options_of[p]
        pair_offset[q] = length(pair_prize)
        for at in eachindex(drop_vertex[p])
            push!(pair_option, q)
            push!(pair_prize, dual[p] - access_cost[q] - drop_cost[p][at])
        end
    end
    length(pair_prize) <= typemax(Int32) || error("door_to_door_only: $(length(pair_prize)) pairs overflow Int32")
    horizon = maximum((maximum(d; init=-Inf) for d in drop_deadline); init=0.0)
    return DoorToDoorData(base, reach, dual, access_cost, options_of, drop_vertex, drop_deadline, drop_cost, drops_here,
                          pick_late, pair_offset, pair_option, pair_prize, horizon)
end
