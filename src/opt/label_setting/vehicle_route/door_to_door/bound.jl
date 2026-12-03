# The door-to-door-only label's optimistic bound: per rider the best prize it could still get if the vehicle drove
# straight for it and driving were free (the lecture notes' bound section). See README.md.

"""
ρ̂^B_p: the best prize rider `p` (state `r`) can still get from its best pickup, the vehicle at `v` at `arrival` driving
straight to one of its drop-off stops by the deadline; ρ_p if none pays more (or it has no best pickup).
"""
function _door_prize_via_best_pickup(dd::DoorToDoorData, p::Int, r::DoorRider, v::Int, arrival::Float64)::Float64
    best = _door_prize(dd, r.best_pair)
    r.best_pickup == 0 && return best
    @inbounds for (at, k) in enumerate(dd.drop_vertex[p])
        arrival + dd.reach[v, k] <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        ρ = dd.pair_prize[_door_pair(dd, r.best_pickup, at)]
        ρ > best && (best = ρ)
    end
    return best
end

"""
The best prize rider `p` can still get from a fresh pickup, the vehicle at `v` at `arrival` driving straight to one of
its stops (`d_ii = 0`: it may be `v` itself) by the pickup deadline, leaving after the walk arrival, then straight to a
drop-off stop by the deadline; `at_least` if none pays more. With `at_least` = ρ̂^B_p it is ρ̂_p.
"""
function _door_prize_via_fresh_pickup(dd::DoorToDoorData, p::Int, v::Int, arrival::Float64, at_least::Float64)::Float64
    base = dd.base
    best = at_least
    @inbounds for q in dd.options_of[p]
        j = base.pick_vertex[q]
        tj = arrival + dd.reach[v, j]
        _door_can_board(dd, q, tj) || continue
        dd.dual[p] - dd.access_cost[q] > best + 1e-12 || continue    # not even a drop-off with no walk would pay more
        dj = max(tj, base.pick_early[q])
        for (at, k) in enumerate(dd.drop_vertex[p])
            dj + dd.reach[j, k] <= dd.drop_deadline[p][at] + _DEP_TOL || continue
            ρ = dd.pair_prize[_door_pair(dd, q, at)]
            ρ > best && (best = ρ)
        end
    end
    return best
end

"""
The bound of a label at `v`, arrival `arrival`, riders `riders`: per rider ρ̂_p and ρ̂^B_p, written to `bounds` unless it
is empty; returns U = Σ_p (ρ̂_p - ρ_p), so that the label's lower bound is `cost - U`. A rider whose best completed pair
already has its highest prize (`base.max_reward`) can gain nothing more: ρ̂_p = ρ̂^B_p = ρ_p.
"""
function _door_bounds!(bounds::Vector{DoorRiderBound}, dd::DoorToDoorData, v::Int, arrival::Float64,
                       riders::Vector{DoorRider})::Float64
    fill = !isempty(bounds)
    U = 0.0
    @inbounds for p in eachindex(riders)
        r = riders[p]
        ρ = _door_prize(dd, r.best_pair)
        via_best = ρ
        best = ρ
        if ρ < dd.base.max_reward[p] - 1e-12
            via_best = _door_prize_via_best_pickup(dd, p, r, v, arrival)
            best = _door_prize_via_fresh_pickup(dd, p, v, arrival, via_best)
        end
        fill && (bounds[p] = DoorRiderBound(best, via_best))
        U += best - ρ
    end
    return U
end
