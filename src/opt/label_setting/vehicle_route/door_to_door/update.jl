# The door-to-door-only label's state update: the best pickup on leaving a stop, the best completed pair on arriving at
# one (the lecture notes' equations (2) and (3)). See README.md.

"""
Does option `q`'s stop offer its rider a possible prize on a visit arriving at `arrival`? The rider can board there:
the visit arrives by the option's pickup deadline, cut to its last useful departure by (A4) (`DoorToDoorData.pick_late`),
and leaves after the rider's walk arrival, which the departures of `_door_expand!` see to. Under (A4) a rider who can
board can still be delivered, so nothing else is asked (the plain minimum, owner 2026-12-02; until then the stop also
had to pay more than the best completed pair: A/B `studies/darpvcc_departures/record_ab.jl`).
"""
@inline _door_can_board(dd::DoorToDoorData, q::Int, arrival::Float64)::Bool =
    @inbounds arrival <= dd.pick_late[q] + _DEP_TOL

"""Does option `q` walk less than rider state `r`'s best pickup (by more than 1e-12; true when `r` has none)?"""
@inline _door_walks_less(dd::DoorToDoorData, q::Int, r::DoorRider)::Bool =
    @inbounds dd.access_cost[q] < _door_walk_cost(dd, r.best_pickup) - 1e-12

"""
Could option `q` become its rider's best pickup on a visit arriving at `arrival`, given the riders' states `riders`:
the stop offers the rider a possible prize and walks less than its best pickup?
"""
@inline _door_improves_pickup(dd::DoorToDoorData, q::Int, arrival::Float64, riders::Vector{DoorRider})::Bool =
    @inbounds _door_can_board(dd, q, arrival) && _door_walks_less(dd, q, riders[dd.base.pick_rider[q]])

"""
Leaving a stop with option `q`'s rider able to board (equation (2)): `q` becomes the rider's best pickup if it walks
less than the current one. Returns whether it did.
"""
@inline function _door_take_best_pickup!(riders::Vector{DoorRider}, dd::DoorToDoorData, q::Int)::Bool
    @inbounds begin
        p = dd.base.pick_rider[q]
        r = riders[p]
        _door_walks_less(dd, q, r) || return false
        riders[p] = DoorRider(q, r.best_pair)
    end
    return true
end

"""
Reaching drop-off stop `at` of rider `p` (state `r`) at `arrival` (equation (3)): the pair from its best pickup to that
stop if the vehicle is in time and it pays more than the best completed pair (by more than 1e-12); else 0.
"""
@inline function _door_completed_pair(dd::DoorToDoorData, p::Int, r::DoorRider, at::Int, arrival::Float64)::Int32
    @inbounds begin
        r.best_pickup == 0 && return Int32(0)
        arrival <= dd.drop_deadline[p][at] + _DEP_TOL || return Int32(0)
        c = _door_pair(dd, r.best_pickup, at)
        return dd.pair_prize[c] > _door_prize(dd, r.best_pair) + 1e-12 ? c : Int32(0)
    end
end

"""
Arriving at stop `k` at `arrival` (equation (3)): every rider dropped off there completes the pair from its best pickup
if that pays more than its best completed pair. Updates `riders`; returns the prize gained, Σ_p (ρ'_p - ρ_p).
"""
function _door_complete_pairs!(riders::Vector{DoorRider}, dd::DoorToDoorData, k::Int, arrival::Float64)::Float64
    gain = 0.0
    @inbounds for (p, at) in dd.drops_here[k]
        r = riders[p]
        c = _door_completed_pair(dd, p, r, at, arrival)
        c == 0 && continue
        gain += dd.pair_prize[c] - _door_prize(dd, r.best_pair)
        riders[p] = DoorRider(r.best_pickup, c)
    end
    return gain
end
