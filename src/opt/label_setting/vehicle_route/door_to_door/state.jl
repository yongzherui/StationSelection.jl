# The door-to-door-only label: per rider two stations, its best pickup and its best completed pair. See README.md.

"""
What a partial route keeps of rider `p` (the lecture notes' state):
- `best_pickup`, its *best pickup for best possible prize* b_p: among the stops the route has left where `p` could
  board, the one with the least walking cost (an option of `p`; 0: none). Its walking cost is σ_p (`Inf` for none).
- `best_pair`, its *best completed pair* (j_p, k_p): the pair of highest prize the route has completed (a pair of
  `DoorToDoorData`; 0: none). Its prize is ρ_p (0 for none).
Read the costs with `_door_walk_cost(dd, r.best_pickup)` and `_door_prize(dd, r.best_pair)`. Every completed pair
starts at what was the best pickup when the route reached its drop-off stop; σ_p only falls and ρ_p only rises.
"""
struct DoorRider
    best_pickup::Int32
    best_pair::Int32
end

const _DOOR_NOBODY = DoorRider(0, 0)    # a rider the route has not met: no best pickup, no completed pair

"""
The most rider `p` can still be paid from a label (the bound section of the notes): `best` = ρ̂_p, through its best
pickup or a fresh pickup; `via_best_pickup` = ρ̂^B_p, through its best pickup only. ρ_p <= ρ̂^B_p <= ρ̂_p.
"""
struct DoorRiderBound
    best::Float64
    via_best_pickup::Float64
end

const _DOOR_NO_BOUNDS = DoorRiderBound[]    # labels pruned by their bound keep no per-rider bounds

"""
A label: a partial route ending at stop `vertex`, with what dominance and the bound read of it.
`cost` = τ(V) - Σ_p ρ_p, the route's reduced cost without the fleet dual (c̄ = cost - fleet dual).
"""
struct DoorLabel
    vertex::Int                     # the stop the route ends at
    drive::Float64                  # cumulative drive time (the route's no-wait clock, read only by re-timing)
    arrival::Float64                # arrival time at `vertex`
    cost::Float64                   # τ(V) - Σ_p ρ_p
    travel::Float64                 # τ(V), the route's drive cost
    riders::Vector{DoorRider}       # per rider: best pickup, best completed pair
    bounds::Vector{DoorRiderBound}  # per rider: ρ̂_p, ρ̂^B_p (empty for a label pruned by its bound)
    lower_bound::Float64            # cost - U(V), U(V) = Σ_p (ρ̂_p - ρ_p): no completion costs less
    parent::Int                     # the label it extends (0: the start)
end
