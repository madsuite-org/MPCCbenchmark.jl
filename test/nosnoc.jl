
@testset "[NOSNOC] Test problem $(JuMP.name(model))" for model in [
    MPCCBenchmark.nosnoc_stewart_anitescu_model(10, MPCCBenchmark.RadauIIA(1)),
]
    JuMP.set_optimizer(model, () -> MathOptComplements.Optimizer(Ipopt.Optimizer()))
    MOI.set(model, MathOptComplements.RelaxationMethod(), ComplementOpt.ScholtesRelaxation(1e-5))
    JuMP.set_silent(model)
    JuMP.optimize!(model)

    @test JuMP.is_solved_and_feasible(model)
end


@testset "[NOSNOC] Soft docking" begin
    N, nfe = 45, 1
    model = MPCCBenchmark.nosnoc_soft_docking_model(N, nfe, MPCCBenchmark.RadauIIA(1))
    @test JuMP.num_variables(model) == 3 * N + 12 * N * nfe
    n_cc = JuMP.num_constraints(model, Vector{JuMP.VariableRef}, MOI.Complements)
    @test n_cc == 3 * N * nfe

    JuMP.set_optimizer(model, () -> MathOptComplements.Optimizer(Ipopt.Optimizer()))
    JuMP.set_attribute(
        model,
        MathOptComplements.DefaultComplementarityReformulation(),
        MathOptComplements.ScholtesRelaxation(1e-10),
    )
    JuMP.set_optimizer_attribute(model, "mu_strategy", "adaptive")
    JuMP.set_optimizer_attribute(model, "bound_relax_factor", 0.0)
    JuMP.set_silent(model)
    JuMP.optimize!(model)
    @test JuMP.is_solved_and_feasible(model)

    # Inside the trigger sphere, the speed and line-of-sight conditions must hold.
    x = JuMP.value.(model[:x])
    n_d = [1.0, 1.0, 0.0] ./ sqrt(2.0)
    for t in axes(x, 2)
        p, v = x[1:3, t], x[4:6, t]
        d = sqrt(sum(abs2, p))
        if d <= 100.0
            @test sqrt(sum(abs2, v)) - 0.1 * d <= 1e-6
            @test d * cos(pi / 4) - p' * n_d <= 1e-6
        end
    end
end
