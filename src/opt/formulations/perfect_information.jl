"""
`PerfectInformationFormulation` (owner 2026-12-03; named `OptimalFormulation` until the owner renamed it the same
day): `DARPFormulation` with a station set of its own in every scenario, as if each scenario's requests were known when
its stations are chosen. Solved in `opt/optimize/darp/perfect_information.jl`.
"""

export PerfectInformationFormulation

"""
    PerfectInformationFormulation(; drive_time_weight, walk_cost_weight, rejection_penalty, n_vehicles,
                                  start_station_id, pickup_deadline_s) <: AbstractFormulation
    PerfectInformationFormulation(darp::DARPFormulation)

`DARPFormulation` with one `y` per scenario instead of one shared `y`: every scenario `s` builds
the `problem.k` stations best for it alone. With `Q_s(y)` scenario `s`'s offline DARP on set `y`
(`DARPFormulation`'s recourse, the same objective: drive, walking, rejections),

    Z_PI = Σ_s min_{|y_s| = k} Q_s(y_s).

`DARPFormulation` is this model with `y_s = y` in every scenario, so for every station set `y`,

    Z_PI <= min_y Σ_s Q_s(y) <= Σ_s Q_s(y):

no single set scores below it, and `DARPFormulation`'s optimum minus `Z_PI` is what sharing one
set across the scenarios costs. (Stochastic programming calls `Z_PI` the wait-and-see value
and that difference the expected value of perfect information.)

With `y_s` per scenario the scenarios share nothing, so `run_opt` solves each scenario alone as a
one-scenario `DARPFormulation` with the given solver (its budgets apply per scenario) and adds
the scenarios up; see `PerfectInformationResult`. Fields and their meaning are `DARPFormulation`'s, held
in `darp`.
"""
struct PerfectInformationFormulation <: AbstractFormulation
    darp::DARPFormulation
end

PerfectInformationFormulation(; kwargs...) = PerfectInformationFormulation(DARPFormulation(; kwargs...))
