# `label_setting/vehicle_route/`

The column search of the DARP formulations (`AbstractDARPFormulation`) (whole vehicle routes, riders with request times), ported from DARPVCC.jl's
`label_setting/vehicle_route/` on 2026-12-01 (its door-to-door-only pricer; the candidate-departure pricer, needed only
when a ride-time limit binds, was not ported). Shares nothing with `joint_routing_assignment/` (Joint LAR's pricers).

- `pricing_data.jl`: `DARPPricingData`, the real-valued instance of one scenario under given duals (`DARPDuals`:
  coverage `π >= 0`, linking `μ <= 0` per (rider, station), fleet `<= 0`). A rider's reward for the pair `(j, k)` is
  `ρ = π - α_j - γ_k`, with `α_j = walk_cost_weight x pax x walk(o, j) - μ_j` and `γ_k` likewise at the egress: the
  linking duals are a cost per (rider, station), so the label is DARPVCC's unchanged. `darp_column_reduced_cost`.
- `schedule.jl`: the timing oracle (`_darp_schedule_earliest!`; with no ride-time limit the earliest timing is one
  forward pass) and `DARPRouteContext`.
- `search_utils.jl`: heap, shortest drives, metric test, search statistics, harvesting.
- `retime.jl`: exact re-timing of a stop sequence (fast path, else a MIP; one pooled Gurobi environment per
  concurrent MIP, since pricing runs scenarios on several threads), building `DARPRouteColumn`s.
- `enumeration.jl`: `enumerate_darp_route_columns`, the brute-force reference (cheapest route per assignment).
- `pricing.jl`: `DARPPricingSettings`, `DARPPricingResult`, `price_darp_routes`.
- `door_to_door/`: the label (`README.md`): data, types, prune, dominate, extend, search (exact, or the beam search),
  evaluate (the independent oracle), accept (one pricing call).

Tests: `test/opt/test_darp_formulation.jl` (pricer = enumeration under random duals with linking duals; CG LP =
enumerated LP; integer optimum = best fixed set).
