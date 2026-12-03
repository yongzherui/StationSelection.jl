# Door-to-door-only dominance (the lecture notes' dominance section): the capped test (default) and conventional
# dominance. See README.md.

"""
χ_p: the most label `B` can still gain on label `A` through rider `p` (same stop, `A` arriving no later), the larger of
- **catch up**: `B` closes `A`'s lead on `p`, at most up to ρ̂_p(B): `min(ρ̂_p(B), ρ_p(A)) - ρ_p(B)`;
- **overtake**, only when `A`'s best pickup walks more than `B`'s (σ_p(A) > σ_p(B), so also when only `B` has one): `B`
  completes a pair from its own best pickup that `A`, copying `B`'s completion, completes only from a dearer one or not
  at all: `ρ̂^B_p(B) - ρ_p(B)`.
Zero when `B` can gain nothing more on `p` (ρ̂_p(B) = ρ_p(B)); may be negative (`A` trails): the caller charges only a
positive χ_p. The overtake is all of `ρ̂^B_p(B) - ρ_p(B)`, valid but looser than the lecture notes' (2026-12-02, Sec. 6),
which cap it at `ρ_p(A) + σ_p(A) - σ_p(B)`: tightening it is a change of the search (an A/B), not yet made.
"""
@inline function _door_gain_on(dd::DoorToDoorData, A::DoorLabel, B::DoorLabel, p::Int)::Float64
    @inbounds begin
        rA = A.riders[p]
        rB = B.riders[p]
        bB = B.bounds[p]
        ρB = _door_prize(dd, rB.best_pair)
        bB.best > ρB + 1e-12 || return 0.0
        X = min(bB.best, _door_prize(dd, rA.best_pair))                                         # catch up
        if bB.via_best_pickup > X && bB.via_best_pickup > ρB + 1e-12 &&
           _door_walk_cost(dd, rA.best_pickup) > _door_walk_cost(dd, rB.best_pickup) + 1e-12   # overtake
            X = bB.via_best_pickup
        end
        return X - ρB                                                                           # X = ρ_p(B) + χ_p
    end
end

"""
Does `A` dominate `B` (same stop)? `A` arrives no later and `Σ_p max(χ_p, 0) <= c̄(B) - c̄(A)`: `A`, waiting until `B`'s
arrival and copying any completion of `B`, ends no dearer. Conventional dominance is the case χ ≡ 0.
"""
function _door_dominates(dd::DoorToDoorData, A::DoorLabel, B::DoorLabel)::Bool
    A.arrival <= B.arrival + _DEP_TOL || return false
    slack = B.cost - A.cost + _DEP_TOL
    slack >= 0 || return false
    @inbounds for p in eachindex(B.riders)
        χ = _door_gain_on(dd, A, B, p)
        if χ > 0
            slack -= χ
            slack < 0 && return false
        end
    end
    return true
end

"""
Conventional dominance (`compensated_dominance = false`, owner 2026-12-02, for an A/B against the capped test): `A`
dominates `B` (same stop) if it arrives no later, `c̄(A) <= c̄(B)` and, for every rider, `A`'s best completed pair pays
no more (ρ_p(A) <= ρ_p(B)) and its best pickup walks no more (σ_p(A) <= σ_p(B)): the case χ ≡ 0 of `_door_gain_on`.
Then `A`, copying any completion of `B`, completes every pair `B` completes from a best pickup no dearer, from a prize
no higher: it gains at least as much on every rider. Reads no bound.
"""
function _door_dominates_conventional(dd::DoorToDoorData, A::DoorLabel, B::DoorLabel)::Bool
    A.arrival <= B.arrival + _DEP_TOL || return false
    A.cost <= B.cost + _DEP_TOL || return false
    @inbounds for p in eachindex(B.riders)
        rA = A.riders[p]
        rB = B.riders[p]
        _door_prize(dd, rA.best_pair) <= _door_prize(dd, rB.best_pair) + 1e-12 || return false
        _door_walk_cost(dd, rA.best_pickup) <= _door_walk_cost(dd, rB.best_pickup) + 1e-12 || return false
    end
    return true
end
