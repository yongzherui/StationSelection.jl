<!-- Ported from DARPVCC.jl (2026-12-01) for the DARP formulations; restructured with it on 2026-12-02. Differences: `DARPPricingData` replaces `ContinuousPricingData` and carries the access and egress costs per option and pair, including the linking duals (-μ) of the station each rider uses; there is no ride-time limit, so the ArgumentError check "R >= D - e" is gone; conventional dominance is an option (`compensated_dominance = false`). -->

# Door-to-door limit only (`pricer = :door_to_door_only`)

Exact pricing (2026-11-30) for problems whose ride-time limit never binds: every pair has `R >= D - e` (a rider boards
at or after its walk arrival `e` and must arrive by its drop-off deadline `D`, so its ride is at most `D - e`);
otherwise an `ArgumentError`. Design: main repo `docs/notes/2026-11-30_darpvcc_constraint_pricers.md`. The algorithm,
its results and their proofs: `VBS-Location-Manuscripts/Paper/proofs/darpvcc_door_to_door_pricer.tex` (write-up) and
`darpvcc_door_to_door_pricer_lecture.tex` (lecture notes); this code uses their names (owner 2026-12-02), and the table
below points from each result to the code.

## The idea

A pair `(j, k)` of rider `p` (pickup stop `j`, drop-off stop `k`) pays the **prize** `ρ_pjk = π_p - α_pj - γ_pk`: its
coverage dual minus its walking costs. The route's reduced cost is `τ(V) - Σ_p ρ_p - fleet dual`, `ρ_p` the best prize
of a pair the route serves for `p`. The vehicle is uncapacitated, so a rider may as well board at every stop where it
can, and under assumption (A3) (owner 2026-12-02: no station is both a pickup and a drop-off station of one rider;
`_door_to_door_data` checks it) boarding again never stops it from being dropped off. So of all the stops where `p`
could board, a route needs to remember one, **two stations per rider** in all:

- its **best pickup for best possible prize** `b_p` (in short, its **best pickup**): among the stops the route has left
  that offered `p` a **possible prize** (`p` can board there: the vehicle arrives by the pickup deadline, cut by (A4),
  and leaves after `p`'s walk arrival), the one with the least walking cost `σ_p`;
- its **best completed pair** `(j_p, k_p)`: the pair of highest prize the route has completed, `ρ_p` its prize.

Leaving a stop, a rider who can board there takes it as its best pickup if it walks less (eq. (2), the plain minimum);
reaching a drop-off stop in time, the rider completes the pair from its best pickup if that pays more (eq. (3)). The
vehicle leaves a stop at its arrival or at the walk arrival of a rider who would take the stop as a cheaper best pickup
(Thm. 2: any other wait only delays it), so every label is a real schedule: no relaxation, no refinement. The search
keeps no boarding times, no drive since a pickup and no drive clock: the candidate-departure label's records and its
clock exist only for the ride-time limit.

**Bound** (Prop. 4): per rider `ρ̂_p`, the best prize it could still get if the vehicle drove straight for it and
driving were free, from its best pickup or a fresh pickup; `ρ̂^B_p` from its best pickup only. No completion of a label
costs less than `cost - Σ_p (ρ̂_p - ρ_p)`.

**Dominance** (Thm. 5; same stop): `A` dominates `B` if it arrives no later and `Σ_p max(χ_p, 0) <= c̄(B) - c̄(A)`,
`χ_p` the most `B` can still gain on `A` through `p`: the larger of the **catch up** `min(ρ̂_p(B), ρ_p(A)) - ρ_p(B)` and,
when `σ_p(A) > σ_p(B)`, the **overtake** `min(ρ̂^B_p(B), ρ_p(A) + σ_p(A) - σ_p(B)) - ρ_p(B)` (the lecture notes' four
sign cases of `σ_p(A) - σ_p(B)` and `ρ_p(A) - ρ_p(B)`, Sec. 6). Conventional dominance is `χ ≡ 0`. Until 2026-12-02 the
overtake was all of `ρ̂^B_p(B) - ρ_p(B)` (valid, looser; owner 2026-12-02: tighten it).
**Conventional dominance** (`CGPricingConfig(compensated_dominance = false)`, owner 2026-12-02, for an A/B): `A` arrives
no later, `c̄(A) <= c̄(B)` and, for every rider, `ρ_p(A) <= ρ_p(B)` and `σ_p(A) <= σ_p(B)`: the case `χ ≡ 0`, reading no
bound. Exact as well (every pair it accepts, the capped test accepts too); the statistics report
`"dominance" => "conventional"`.

**Next-station filter** (Prop. 7, metric drive times only): a move to a stop where no rider completes a pair and none
could take a cheaper best pickup is skipped (the visit can be shortcut).

**Pickup windows (A4)** (owner 2026-12-02, Prop. 1). `_door_to_door_data` cuts each option's pickup deadline to its last
useful departure, `min(l, max_k (D_k - drive(j, k)))` over the option's pairs: no pair a route serves is lost, and a
rider who can board within the cut deadline can still be delivered, so "offers a possible prize" asks nothing more
(until 2026-12-02 the stop also had to pay more than the best completed pair; A/B lab `studies/darpvcc_departures/record_ab.jl`).

No best pickup is ever cleared: clearing one that can no longer pay ("forgetting") changed no decision of the search
and was removed on 2026-12-02 (A/B lab `studies/darpvcc_departures/forget_ab.jl`, lab 140bba6; recover from StationSelection c2d9d0a).

Exactness also needs the pair set to be the one timing allows: every option `q` and drop-off stop `k`, with a positive
prize and `k` reachable by `D_k` from the earliest boarding (shortest drive), must be a pair of the pricing data (true
when drive times are shortest paths); otherwise an `ArgumentError`.

## From the notes to the code

| Notes | Code |
|---|---|
| best pickup `b_p`, its walking cost `σ_p` (`∞`: none) | `DoorRider.best_pickup` (an option, 0: none), `_door_walk_cost` |
| best completed pair `(j_p, k_p)`, its prize `ρ_p` (0: none) | `DoorRider.best_pair` (a pair of `DoorToDoorData`, 0: none), `_door_prize`, `_door_pair_stops` |
| prize `ρ_pjk` | `DoorToDoorData.pair_prize`, `_door_pair(dd, q, at)` |
| a stop offers a possible prize | `_door_can_board` |
| eq. (2): best pickup on leaving | `_door_take_best_pickup!`, in the departures of `_door_expand!` |
| eq. (3): best completed pair on arriving | `_door_complete_pairs!`, `_door_completed_pair` |
| Prop. 1 and (A4): cut pickup windows | `_door_to_door_data` (`pick_late`) |
| Thm. 2: departures at the arrival or a walk arrival | `_door_expand!` |
| Prop. 4: `ρ̂_p`, `ρ̂^B_p`, `U` | `_door_bounds!`, `_door_prize_via_best_pickup`, `_door_prize_via_fresh_pickup`, `DoorRiderBound` |
| Thm. 5: `χ_p` (catch up, overtake), dominance | `_door_gain_on`, `_door_dominates` |
| conventional dominance (`χ ≡ 0`) | `_door_dominates_conventional` |
| Prop. 7: next-station filter | `_door_useful_move` |
| the label `V`: stop `i`, arrival `t`, `c̄(V) + fleet dual` | `DoorLabel` (`vertex`, `arrival`, `cost`) |

## Files, in load order

`data.jl` (the instance: options, drop-off stops, cut windows, the pair table, checks), `state.jl` (`DoorRider`,
`DoorRiderBound`, `DoorLabel`), `update.jl` (eq. (2) and (3)), `bound.jl`, `dominate.jl`, `extend.jl` (departures and
moves), `beam.jl` (the beam search's cells), `search.jl` (exact, or the beam search), `evaluate.jl` (the independent
oracle), `accept.jl` (the pricing call). The search shares the heap, the statistics and the harvest
(`search_utils.jl`) with the other DARP searches. Per rider a label keeps 8 bytes of state and 16 of bound (a label pruned by its bound keeps
its state only, to read its route and riders back).

The restructure of 2026-12-02 (state as two stations per rider, names of the notes) is DARPVCC.jl's, whose A/B (lab
`studies/darpvcc_departures/restructure_ab.jl`) compares every label against the code before; this copy differs from
DARPVCC.jl's only as listed at the top.
