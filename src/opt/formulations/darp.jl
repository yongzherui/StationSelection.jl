"""
`DARPFormulation`: station location whose second stage is the offline dial-a-ride problem
(owner 2026-12-01: the evaluator's model, DARPVCC.jl's `RouteCoveringFormulation`, with the
station set free). Model construction lives in `opt/optimize/darp/`, the pricer in
`opt/label_setting/vehicle_route/`.
"""

export DARPFormulation

"""
    DARPFormulation(; drive_time_weight, walk_cost_weight, rejection_penalty, n_vehicles,
                    start_station_id, pickup_deadline_s) <: AbstractFormulation

Build `problem.k` stations (`y`); in every scenario, serve the requests with at most
`n_vehicles` vehicles routed offline on the built stations. With the station set fixed, the
second stage is DARPVCC.jl's `RouteCoveringFormulation` on that set: same columns, same cost,
same rejection, same service guarantees, same meaning of the three weights.

# Second stage (per scenario `s`)
Riders request at their real request times, `request_time - scenario.start_time` seconds
(not all at t = 0 as in Joint LAR). A column `c` is one vehicle's whole movement: it leaves
`start_station_id` at the scenario start and visits candidate stations; each visit picks up a
rider at one of its access stations (within `problem.walking_limit_s` of its origin) or drops
an on-board rider at one of its egress stations (within the limit of its destination). Assumption
(A3) (owner 2026-12-02): no station is both a pickup and a drop-off station of the same rider; a
station within the limit of both ends is a pickup station if walk(o, j) <= walk(j, d) (a tie goes
to pickup), else a drop-off station. Each rider is picked up at most once and every picked-up rider is
dropped. The vehicle may stand still at any time, also loaded; dwell is 0; no return depot.
A column exists only if some timing meets every service guarantee:

- board >= request time + access walk; board <= request time + `pickup_deadline_s`
- door-to-door limit: alight + egress walk <= request time + `problem.door_to_door_limit_ratio`
  x drive(o, d) (finite ratio required)
- **no ride-time limit** (the project standard since 2026-12-01). The door-to-door-only pricer
  this formulation is solved with is exact only when no ride-time limit binds.

`start_station_id` need not be a candidate: vehicles only start there.

# Variables
- `y[j] ∈ {0,1}`: station `j` built (non-candidates, see `candidate_station_mask`, fixed at 0)
- `θ[c] ∈ {0,1}`: route `c` driven
- `u[s,r] ∈ [0,1]`: rider `r` of scenario `s` not served (integral at an optimum once θ is)

# Objective
    min Σ_c cost_c θ_c + rejection_penalty Σ_{s,r} u[s,r]
    cost_c = drive_time_weight x drive_c + walk_cost_weight x Σ_{r ∈ c} pax_r (walk(o_r, j_r) + walk(k_r, d_r))

`drive_c` counts driving seconds only (standing still is free). Joint LAR 100:1 is
`drive_time_weight = 1.0`, `walk_cost_weight = 0.01`, as in DARPVCC.jl.

# Constraints
- station limit: `Σ_j y_j = k`
- coverage `(s, r)`: `Σ_{c ∋ r} θ_c + u[s,r] >= 1`
- fleet `s`: `Σ_{c ∈ s} θ_c <= n_vehicles`
- linking `(s, r, j)`, for every access or egress station `j` of rider `r`:
  `Σ_{c : r boards or alights at j in c} θ_c <= y_j`

The linking rows are disaggregated per rider and station (as Joint LAR's are per demand group
and station). By (A3) each station of a rider is on one side only, and some optimum serves every
rider at most once (covering = partitioning: dropping a rider from a route keeps it feasible and
never costs more), so the row is valid.

Covering (>= 1) keeps the coverage duals >= 0; the linking duals are <= 0 and enter the pricer
as an extra cost per (rider, station), added to that rider's walking cost there.

# Fields (all required; no defaults, so a run states its fleet, depot, deadline and weights)
- `drive_time_weight`, `walk_cost_weight`, `rejection_penalty` (finite, >= 0); the penalty is per rejected request,
  whatever its passengers, walking per passenger (owner 2026-12-03)
- `n_vehicles` (>= 1), `start_station_id` (a station of the data)
- `pickup_deadline_s` (finite, > 0)

# Methods
- `CGSolver`: column generation with the door-to-door-only label (`CGPricingConfig(mode =
  :door_to_door_only)`, the default for this formulation), its beam searches first.
- `DirectMIPSolver`: every route enumerated (`enumerate_darp_route_columns`); tiny instances
  only, the tests' brute-force reference.
"""
struct DARPFormulation <: AbstractFormulation
    drive_time_weight::Float64
    walk_cost_weight::Float64
    rejection_penalty::Float64
    n_vehicles::Int
    start_station_id::Int
    pickup_deadline_s::Float64

    function DARPFormulation(; drive_time_weight::Real, walk_cost_weight::Real, rejection_penalty::Real,
                             n_vehicles::Integer, start_station_id::Integer, pickup_deadline_s::Real)
        for (name, v) in ((:drive_time_weight, drive_time_weight), (:walk_cost_weight, walk_cost_weight),
                          (:rejection_penalty, rejection_penalty))
            isfinite(v) && v >= 0 || throw(ArgumentError("$name must be finite and >= 0, got $v"))
        end
        n_vehicles >= 1 || throw(ArgumentError("n_vehicles must be >= 1, got $n_vehicles"))
        isfinite(pickup_deadline_s) && pickup_deadline_s > 0 ||
            throw(ArgumentError("pickup_deadline_s must be finite and positive, got $pickup_deadline_s"))
        new(Float64(drive_time_weight), Float64(walk_cost_weight), Float64(rejection_penalty),
            Int(n_vehicles), Int(start_station_id), Float64(pickup_deadline_s))
    end
end
