
using Test
using MPCCBenchmark
using JuMP
using MathOptComplements
using Ipopt
using ExaPowerIO

function import_data(file_name)
    data = ExaPowerIO.parse_matpower(file_name)
    MPCCBenchmark.compute_branch_limits!(data)
    return data
end

function case14_scopf_model()
    contingencies = [1, 6, 9, 18, 19, 21, 22]
    file_name = joinpath(@__DIR__, "case14.m")
    return MPCCBenchmark.scopf_model(
        import_data(file_name),
        contingencies;
    )
end

function case14_pf_model()
    file_name = joinpath(@__DIR__, "case14.m")
    return MPCCBenchmark.powerflow_model(
        import_data(file_name),
    )
end

@testset "[PowerSystems] Test model $(JuMP.name(model))" for model in [
    case14_scopf_model(),
    case14_pf_model(),
]
    JuMP.set_optimizer(model, () -> MathOptComplements.Optimizer(Ipopt.Optimizer()))
    MOI.set(model, MathOptComplements.RelaxationMethod(), ComplementOpt.ScholtesRelaxation(1e-7))
    JuMP.set_optimizer_attribute(model, "mu_strategy", "adaptive")
    JuMP.set_optimizer_attribute(model, "bound_relax_factor", 0.0)
    JuMP.set_silent(model)
    JuMP.optimize!(model)

    @test JuMP.is_solved_and_feasible(model)
end

@testset "[PowerSystems] Manual model $(JuMP.name(model))" for model in [
    case14_scopf_model(),
    case14_pf_model(),
]
    relaxation = MathOptComplements.ScholtesRelaxation(1e-7)
    ind_cc1, ind_cc2 = MPCCBenchmark.reformulate_to_standard_form!(JuMP.backend(model))
    MPCCBenchmark.reformulate_to_nonlinear!(JuMP.backend(model), relaxation)
    JuMP.set_optimizer(model ,Ipopt.Optimizer)
    JuMP.set_optimizer_attribute(model, "mu_strategy", "adaptive")
    JuMP.set_optimizer_attribute(model, "bound_relax_factor", 0.0)
    JuMP.set_silent(model)
    JuMP.optimize!(model)

    @test JuMP.is_solved_and_feasible(model)
end

function curve_value(curve, v)
    knots, values = curve
    v <= first(knots) && return first(values)
    v >= last(knots) && return last(values)
    k = searchsortedlast(knots, v)
    t = (v - knots[k]) / (knots[k+1] - knots[k])
    return (1 - t) * values[k] + t * values[k+1]
end

@testset "[PowerSystems] Volt-var/volt-watt OPF $(id)" for id in [
    "ieee14_mixed",
    "ieee14_watt_limited",
    "ieee14_capability_limited",
]
    # The PGLib plant overlays applied to the MATPOWER case14 shipped with the tests.
    spec = MPCCBenchmark.VVVW_INSTANCES[id]
    data = import_data(joinpath(@__DIR__, "case14.m"))
    model = MPCCBenchmark.vvvw_opf_model(data, spec)
    nknots = sum(length(c[1]) for p in spec.plants for c in (p.vv, p.vw) if !isnothing(c))
    @test MOI.get(model, MOI.NumberOfConstraints{MOI.VectorOfVariables,MOI.Complements}()) == nknots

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
    # The complementarity pairs reproduce the control curves.
    for (k, plant) in enumerate(spec.plants)
        v = JuMP.value(model[:vm][plant.bus])
        @test JuMP.value(model[:qp][k]) ≈ curve_value(plant.vv, v) atol=1e-4
        @test JuMP.value(model[:pp][k]) <= curve_value(plant.vw, v) + 1e-4
    end
end
