<!-- Ported from DARPVCC.jl (2026-12-01) for DARPFormulation. Differences: `DARPPricingData` replaces `ContinuousPricingData` and carries the access and egress costs per option and pair, including the linking duals (-μ) of the station each rider uses; there is no ride-time limit, so the ArgumentError check "R >= D - e" is gone. -->

# Door-to-door limit only (`pricer = :door_to_door_only`)

2026-11-30). Exact pricing for problems whose ride-time limit never binds: every pair has `R >= D - e` (a rider boards
at or after its walk arrival `e` and must arrive by its drop-off deadline `D`, so its ride is at most `D - e`);
otherwise an `ArgumentError`. Design: main repo `docs/notes/2026-11-30_darpvcc_constraint_pricers.md`.

**What the label keeps.** Every remaining limit is a deadline (be at the pickup stop by `l`; reach the drop-off stop `k`
by `D_k`, which depends on the rider and `k` only) or a walk arrival `e` at the pickup stop. Hence:
- no boarding times, no drive since a pickup, no drive clock: the candidate-departure label's records `c_q`, `β_q` and
  its clock `C` exist only for the ride-time limit (`C` is kept here only to hand the route to re-timing);
- the vehicle leaves a stop at its arrival or at the walk arrival of a rider there; any other wait only delays it, so
  every label is a real schedule: no relaxation, no conflicts on re-timing, no refinement;
- records per RIDER, not per option: a pair pays `ρ = π_p - α_q - γ_k` (dual, access walk cost of the boarding stop,
  egress walk cost of the drop-off stop), so all that matters of where the rider can board is the cheapest access
  cost among the stops visited in time, `α1` at stop `j1`, and the cheapest at another stop, `α2` (a rider cannot
  alight where it boarded): at stop `k` the rider pays `π_p - (k == j1 ? α2 : α1) - γ_k`.

A label: stop, arrival `T`, `g = travel - Σ a`, travel, per rider its credited reward `a_p` and records `(α1_p, j1_p,
α2_p)` (`Inf`, `0`, `Inf`: none); for bounds and dominance `G_p` (the most it can still pay: through its records, or
through a new pickup reachable by its pickup deadline followed by a drop-off reachable by its deadline) and `Grec_p`
(through its records only).

**Dominance** (same stop): `T_A <= T_B` and `g_A + Σ_p φ_p <= g_B`, `φ_p = max(0, max(min(G^B_p, a^A_p), M_p) - a^B_p)`
with `M_p = Grec^B_p` if `A`'s records of `p` do not match `B`'s (`A` pays more access cost at some drop-off stop of
`p`), else no such term. `A` waits until `T_B` and copies `B`'s completion, departures included: the new pickups are
the same, and per rider `B` gains more than `A` only by catching up with `A`'s credit (at most `G^B_p`) or through
records `A` does not match (at most `Grec^B_p`). **Forgetting**: records that no drop-off can still turn into a higher
credit are cleared (arrivals only grow). **Bound**: `g - Σ_p (G_p - a_p)`. **Next-station filter** (metric drive times
only): a move to a stop where nobody can be credited and no record changes is skipped (the visit can be shortcut).

Exactness also needs the pair set to be the one timing allows: every option `q` and drop-off stop `k` other than its
stop, with a positive reward and `k` reachable by `D_k` from the earliest boarding (shortest drive), must be a pair
of the pricing data (true when drive times are shortest paths); otherwise an `ArgumentError`.

Files, in load order: `data.jl` (the door-to-door instance and its checks), `types.jl` (label), `prune.jl` (the bound's per-rider values, forgetting), `dominate.jl`, `extend.jl` (records, departures, moves), `search.jl` (exact, or the beam search), `evaluate.jl` (the independent oracle), `accept.jl` (the pricing call). The search shares the heap and statistics with the candidate-departure search.
