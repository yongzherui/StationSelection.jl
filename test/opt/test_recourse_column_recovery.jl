# CGSolver(recourse_column_recovery = RecourseColumnRecovery(...)) (owner 2026-12-03): after each column generation
# iteration, one block of the master LP's y is solved as a fixed station set and every column of that solve goes to the
# master. Checks: the LP optimum is unchanged (recourse column recovery only adds columns), the integer recovery is
# at most the best
# fixed-set value (it is the MIP's start, its columns are in the pool), each fixed-set value is what that set costs on
# its own (DARP: against enumeration; Joint LAR: against a stand-alone fixed-set solve), and the settings that cannot
# work are refused. Uses `darp_test_data`, `DARP_TEST_FORM`, `darp_test_problem`, `darp_cg` and `darp_subsets` from
# test_darp_formulation.jl (include that file first).

@testset "recourse column recovery" begin
    @testset "one block of y" begin
        block = StationSelection._recourse_station_block
        @test block([1.0, 0.0, 0.5, 0.5, 0.0], 2) == [1, 3]               # C = {1}, then the tie by index
        @test block([0.2, 0.9, 0.0, 0.6, 0.3], 2) == [2, 4]               # no station at 1: the two highest
        @test block([1.0, 1.0, 1.0, 0.0], 2) == [1, 2]                    # C has more than k: the first k by index
        @test block([1.0, 0.0, 0.0], 2) == [1]                            # fewer than k above tol
        @test block([1.0 - 1e-9, 0.4, 0.6, 1e-9], 2) == [1, 3]            # tolerances
    end

    @testset "constructor checks" begin
        @test_throws ArgumentError RecourseColumnRecovery(CGSolver())                        # no integer recovery
        @test_throws ArgumentError RecourseColumnRecovery(DirectMIPSolver())
        @test_throws ArgumentError RecourseColumnRecovery(CGSolver(recover_integer_solution=true); every=0)
        inner = CGSolver(recover_integer_solution=true)
        nested = CGSolver(recover_integer_solution=true, recourse_column_recovery=RecourseColumnRecovery(inner))
        @test_throws ArgumentError RecourseColumnRecovery(nested)
        @test CGSolver().recourse_column_recovery === nothing
    end

    @testset "DARP formulation: against enumeration" begin
        data = darp_test_data()
        k = 4
        problem = darp_test_problem(data, k)
        plain = run_opt(problem, DARP_TEST_FORM, darp_cg(recover=true))
        rcr = RecourseColumnRecovery(darp_cg(recover=true))
        res = run_opt(problem, DARP_TEST_FORM, darp_cg(recover=true, recourse_column_recovery=rcr))
        md = res.metadata
        @test md["cg_converged"] && plain.metadata["cg_converged"]
        @test md["cg_recourse_column_recovery"] && md["cg_recourse_column_recovery_every"] == 1
        @test isapprox(md["cg_lp_objective_value"], plain.metadata["cg_lp_objective_value"]; rtol=1e-7, atol=1e-6)
        log = md["cg_recourse_column_recovery_log"]
        @test !isempty(log)
        @test all(r.outcome in ("solved", "repeat", "no_first_stage") for r in log)
        solved = [r for r in log if r.outcome == "solved"]
        @test !isempty(solved)
        @test md["cg_recourse_column_recovery_solves"] == length(unique(r.station_ids for r in solved))
        best = md["cg_recourse_column_recovery_best_value"]
        @test isfinite(best)
        @test best ≈ minimum(r.value for r in solved)
        @test length(md["cg_recourse_column_recovery_best_station_ids"]) == k
        # each fixed set's value: a feasible plan of that set, at or above its enumerated optimum and its own LP
        for r in solved
            @test length(r.station_ids) == k
            exact = darp_station_set_recourse(problem, DARP_TEST_FORM, DirectMIPSolver(), r.station_ids)
            @test r.value >= exact.objective_value - 1e-6
            @test r.lp <= exact.objective_value + 1e-6
            @test r.converged
        end
        # the integer recovery: started from the best fixed set, whose columns are in the pool
        direct = run_opt(problem, DARP_TEST_FORM, DirectMIPSolver())
        @test res.objective_value <= best + 1e-6
        @test res.objective_value >= direct.objective_value - 1e-6
        built = darp_selected_station_ids(res)
        @test length(built) == k
        @test verify_darp_plan(darp_plan(res), problem, DARP_TEST_FORM, built)
        # every = 2: recourse column recovery runs on even iterations and on the last one only
        res2 = run_opt(problem, DARP_TEST_FORM, darp_cg(recover=true,
            recourse_column_recovery=RecourseColumnRecovery(darp_cg(recover=true); every=2)))
        its = [r.iteration for r in res2.metadata["cg_recourse_column_recovery_log"]]
        @test !isempty(its)
        @test all(iseven(i) for i in its[1:end-1])
        @test isapprox(res2.metadata["cg_lp_objective_value"], plain.metadata["cg_lp_objective_value"];
                       rtol=1e-7, atol=1e-6)
    end

    @testset "Joint LAR: against a stand-alone fixed-set solve" begin
        instance = generate_middle_zone_benchmark_instance("balanced", 1, 1, 1)
        data = create_middle_zone_station_selection_data(instance; walking_limit_s=800.0)
        k = 5
        problem = StationSelectionProblem(data, k; walking_limit_s=800.0)
        formulation = AggregateODRouteJointRoutingAssignmentFormulation(pickup_deadline_s=Inf)
        plain = run_opt(problem, formulation, CGSolver(recover_integer_solution=true))
        fixed_solver = CGSolver(recover_integer_solution=true)
        res = run_opt(problem, formulation, CGSolver(recover_integer_solution=true,
            recourse_column_recovery=RecourseColumnRecovery(fixed_solver)))
        md = res.metadata
        @test md["cg_converged"] && plain.metadata["cg_converged"]
        @test isapprox(md["cg_lp_objective_value"], plain.metadata["cg_lp_objective_value"]; rtol=1e-7, atol=1e-6)
        log = md["cg_recourse_column_recovery_log"]
        solved = [r for r in log if r.outcome == "solved"]
        @test !isempty(solved)
        best = md["cg_recourse_column_recovery_best_value"]
        @test isfinite(best)
        @test res.objective_value <= best + 1e-6
        @test res.objective_value >= md["cg_lp_objective_value"] - 1e-6
        @test res.termination_status == SOLVE_OPTIMAL
        # the best set's value is that set's own Joint LAR (same formulation, candidates = the set, k = |set|)
        ids = md["cg_recourse_column_recovery_best_station_ids"]
        @test length(ids) == k
        alone = run_opt(StationSelectionProblem(restrict_candidate_stations(data, ids), k; walking_limit_s=800.0),
                        formulation, fixed_solver)
        @test isapprox(alone.objective_value, best; rtol=1e-6)
        # the repair: every demand group keeps a station pair in the set
        mapping = res.mapping
        y = zeros(length(mapping.array_idx_to_station_id))
        y[1:k] .= 1.0
        set = StationSelection._joint_recourse_repair(collect(1:k), y, mapping, k)
        if set !== nothing
            @test length(set) == k
            @test isempty(StationSelection._joint_recourse_uncovered(Set(set), mapping))
        end
        for r in solved
            S = Set(mapping.station_id_to_array_idx[i] for i in r.station_ids)
            @test isempty(StationSelection._joint_recourse_uncovered(S, mapping))
        end
        # refused: a fixed-set pricer of another route model (M3), and LAR
        m3 = CGSolver(recover_integer_solution=true,
                      pricing=CGPricingConfig(mode=:exact_no_anticipation, first_boarding=:after_last_walker))
        @test_throws ArgumentError run_opt(problem, formulation, CGSolver(recover_integer_solution=true,
            recourse_column_recovery=RecourseColumnRecovery(m3)))
        lar = AggregateODRouteBaseFormulation(pickup_deadline_s=Inf, max_stops=4)
        @test_throws ArgumentError run_opt(problem, lar, CGSolver(recover_integer_solution=true,
            recourse_column_recovery=RecourseColumnRecovery(fixed_solver)))
    end
end
