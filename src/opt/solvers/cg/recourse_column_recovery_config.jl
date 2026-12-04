export RecourseColumnRecovery

"""
    RecourseColumnRecovery(solver::CGSolver; every=1)

`CGSolver(recourse_column_recovery = ...)` (owner 2026-12-03): after a column generation iteration, round the master
LP's first stage to one integer first stage, solve the recourse problem with that first stage fixed to optimality
(its own column generation and integer recovery, `solver`), and add EVERY column that solve generated to the master.
The columns an integer first stage needs are rarely the ones the LP's fractional first stage prices; recourse column
recovery finds them, so the master's integer recovery has a pool that holds a good integer recourse solution. Each
solve is also a feasible solution of the whole problem, an upper bound: the best one is the start of the integer
recovery MIP.

The first stage is a station set (both StationSelection models that support it, Joint LAR and the DARP
formulations): C = the stations at y = 1 in the master LP, then the fractional stations by y (highest first) up to
k stations: one block (owner 2026-12-03: "just do 1 block first"). Joint LAR then repairs the set so that every demand
group keeps a station pair (the model has no unserved slack); the DARP formulations take the set as it is (a rider
without a pair is rejected). The fixed-set solve has no warm start from the master's pool (owner 2026-12-03, deferred).
This was the ExplorationCG arm `hybrid_lp` (main repo `experiments/2026-11-13_exploration_cg`), with one block.

- `solver`: the `CGSolver` of each fixed-first-stage solve; `recover_integer_solution` must be on (its integer
  solution is the fixed solve's value and the recovery's start), and it must not have its own
  `RecourseColumnRecovery` (its default, `true`, is dropped: the fixed-first-stage solve runs without one).
  Its `total_time_limit_sec` is clamped to what is left of the main solve's; its recovery MIP runs under its own
  `config.time_limit_sec`. Joint LAR: its pricer must generate routes of the same model as the main solver's
  (`:exact_no_anticipation` with the same `first_boarding`, `first_stop_walk_limit` and `vehicle_capacity`, or
  neither), else an `ArgumentError` at the start of the solve.
- `every`: recourse column recovery runs after every `every`-th iteration (and after the iteration that ends the
  loop, unless the total budget is spent). A first stage already solved is not solved again.

What recourse column recovery can and cannot do: with exact pricing, the LP optimum is the formulation's, so the added
columns can only bring it sooner; the LP-IP gap closes from the integer side (the recovery MIP over a pool that holds
the columns of integer first stages, started from the best fixed-first-stage solution).
"""
struct RecourseColumnRecovery
    # a `CGSolver` (defined after this struct; checked in the constructor)
    solver::AbstractSolver
    every::Int

    function RecourseColumnRecovery(solver::AbstractSolver; every::Integer=1)
        solver isa CGSolver || throw(ArgumentError(
            "RecourseColumnRecovery: the fixed-first-stage solver must be a CGSolver, got $(nameof(typeof(solver)))"))
        solver.recover_integer_solution || throw(ArgumentError(
            "RecourseColumnRecovery: the fixed-first-stage CGSolver needs recover_integer_solution = true (its " *
            "integer solution is the fixed solve's value and the start of the main integer recovery)"))
        solver.recourse_column_recovery isa RecourseColumnRecovery && throw(ArgumentError(
            "RecourseColumnRecovery: the fixed-first-stage CGSolver must not have its own recourse_column_recovery"))
        every >= 1 || throw(ArgumentError("RecourseColumnRecovery: every must be >= 1, got $every"))
        return new(_cg_with_recourse_column_recovery(solver, nothing), Int(every))
    end
end

export default_recourse_column_recovery

"""
    default_recourse_column_recovery(solver::CGSolver) -> RecourseColumnRecovery

What `CGSolver(recourse_column_recovery = true)` (the default) gives the DARP formulations (owner 2026-12-03: on by
default, "it is very helpful"): the settings of the recourse column recovery A/B (main repo
`experiments/2026-12-03_recourse_column_recovery_ab`). After every 20th iteration (and the last), each fixed-set solve
by `solver`'s column generation (same pricer and budgets per round) with at most 1800 s of it and at most 600 s of
integer recovery (`config.time_limit_sec`; each also at most `solver`'s), silent, without callbacks. Its column
generation counts against `solver`'s `total_time_limit_sec` (clamped to what is left); its integer recovery does not,
so the loop can run past that budget by one fixed-set recovery (<= 600 s): leave room for it in the job's time limit.
"""
function default_recourse_column_recovery(solver)
    solver isa CGSolver || throw(ArgumentError(
        "default_recourse_column_recovery: needs a CGSolver, got $(nameof(typeof(solver)))"))
    c = solver.config
    fixed = CGSolver(;
        config=SolverOptions(silent=true, mip_gap=c.mip_gap,
                             time_limit_sec=min(600.0, something(c.time_limit_sec, Inf)), threads=c.threads,
                             attributes=c.attributes),
        pricing=solver.pricing, max_iterations=solver.max_iterations, reduced_cost_tol=solver.reduced_cost_tol,
        pricing_time_limit_sec=solver.pricing_time_limit_sec,
        certifying_pricing_time_limit_sec=solver.certifying_pricing_time_limit_sec,
        total_time_limit_sec=min(1800.0, solver.total_time_limit_sec),
        parallel_scenario_pricing=solver.parallel_scenario_pricing, recover_integer_solution=true,
        recourse_column_recovery=nothing)
    return RecourseColumnRecovery(fixed; every=20)
end
