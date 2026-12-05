
include("utils.jl")

#=
    PowerFlowBenchmark
=#

struct PowerFlowBenchmark <: AbstractBenchmarkSetting
    path_instances::String
end

include("pf.jl")

get_tag(::PowerFlowBenchmark) = "pscc-pf"

function load_model(instance, bench::PowerFlowBenchmark)
    data = ExaPowerIO.parse_matpower(joinpath(bench.path_instances, instance))
    compute_branch_limits!(data)
    return powerflow_model(data)
end

function get_name(instance, ::PowerFlowBenchmark)
    return instance
end

function get_instances(::PowerFlowBenchmark)
    return [
        "case89pegase.m",
        "case118.m",
        "case_ACTIVSg200.m",
        "case300.m",
        "case_ACTIVSg500.m",
        "case1888rte.m",
        "case1951rte.m",
        "case_ACTIVSg2000.m",
        "case2848rte.m",
        "case2868rte.m",
        "case6468rte.m",
        "case6470rte.m",
        "case6495rte.m",
        "case6515rte.m",
        "case_ACTIVSg10k.m",
        "case_ACTIVSg25k.m",
    ]
end


#=
    SCOPFBenchmark
=#

struct SCOPFBenchmark <: AbstractBenchmarkSetting
    path_instances::String
end

include("scopf.jl")

get_tag(::SCOPFBenchmark) = "pscc-scopf"

function load_model(instance, bench::SCOPFBenchmark)
    N = instance[2]
    data = ExaPowerIO.parse_matpower(joinpath(bench.path_instances, "$(instance[1]).m"))
    compute_branch_limits!(data)
    contingencies = CONTINGENCIES[instance[1]][1:N]
    return scopf_model(data, contingencies)
end

function get_name(instance, ::SCOPFBenchmark)
    return "$(instance[1])_$(instance[2])"
end

function get_instances(::SCOPFBenchmark)
    return [
        ("case118", 10),
        ("case118", 100),
        ("case300", 10),
        ("case300", 50),
        ("case_ACTIVSg200", 10),
        ("case_ACTIVSg200", 50),
        ("case_ACTIVSg200", 100),
        ("case_ACTIVSg500", 10),
        ("case_ACTIVSg500", 50),
        ("case_ACTIVSg500", 100),
        ("case1354pegase", 8),
        ("case1354pegase", 16),
        ("case1354pegase", 32),
        ("case_ACTIVSg2000", 8),
        ("case_ACTIVSg2000", 16),
        ("case2869pegase", 8),
        ("case2869pegase", 16),
    ]
end



#=
    VoltVarWattOPFBenchmark
=#

struct VoltVarWattOPFBenchmark <: AbstractBenchmarkSetting end

include("vvvw_opf.jl")
include("vvvw_instances.jl")

get_tag(::VoltVarWattOPFBenchmark) = "vvvw-opf"

function load_model(instance, ::VoltVarWattOPFBenchmark)
    spec = VVVW_INSTANCES[instance]
    data = ExaPowerIO.parse_matpower(spec.file; library=:pglib)
    return vvvw_opf_model(data, spec; name="VoltVarWatt-ACOPF-$(instance)")
end

function get_name(instance, ::VoltVarWattOPFBenchmark)
    return instance
end

function get_instances(::VoltVarWattOPFBenchmark)
    return [
        "ieee14_mixed",
        "ieee14_watt_limited",
        "ieee14_capability_limited",
        "ieee118_absorption_a85",
        "ieee118_absorption_a98",
        "ieee118_export_r55",
        "ieee118_injection_q90",
        "ieee118_penetration_p85",
        "ieee118_reserve_q80",
        "ieee300_absorption_a85",
        "ieee300_absorption_a98",
        "ieee300_backstop_r100",
        "ieee300_export_r100",
        "ieee300_placement_6_dispersed",
        "ieee300_reserve_q90",
    ]
end
