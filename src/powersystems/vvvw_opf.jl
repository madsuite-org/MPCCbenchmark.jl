#=
    AC-OPF with fixed volt-var and volt-watt inverter controls.
=#

"""
    vvvw_opf_model(data, plants; load_factor=1.0, qmin, qmax, rate_a, scale_obj=1.0)

Implement a single-period AC optimal power flow with inverter-based plants
following fixed piecewise-linear volt-var (VV) and volt-watt (VW) curves.

`data` is an `ExaPowerIO.PowerData`. Each entry of `plants` is a named tuple

    (bus, p_available, smax, qmin, qmax, vv, vw)

where `bus` is the MATPOWER bus number, powers are per unit on the system base,
and `vv`/`vw` are either `nothing` or a `(knots, values)` tuple describing a
continuous piecewise-linear curve with strictly increasing voltage knots and
constant extrapolation outside the first and last knots.

The VV curve prescribes the plant's reactive injection, `q = VV(vm)`, and the
VW curve caps its active injection, `p <= VW(vm)`. Each plant also satisfies
`0 <= p <= p_available`, `qmin <= q <= qmax` and `p^2 + q^2 <= smax^2`.

The curves are encoded exactly with one complementarity pair per knot. For a
knot `v_k` at the plant's bus,

    r_k - s_k = vm - v_k,    0 <= r_k ⟂ s_k >= 0,

so `r_k = max(vm - v_k, 0)`, and a curve with values `y` and slopes `σ`
is `y_1 + Σ_k w_k r_k`, with `w = [σ_1; diff(σ); -σ_end]`.

Conventional generators keep their individual P/Q boxes and polynomial costs.
The reference bus angle is fixed; its voltage magnitude is a decision variable.
`qmin`, `qmax` (one entry per generator) and `rate_a` (one entry per branch)
default to the values in `data`.

# References

The hinge formulation is adapted from BMOPFTools.jl
(https://github.com/frederikgeth/BMOPFTools.jl/pull/383) and was first
contributed as examples in MPCCModels.jl
(https://github.com/madsuite-org/MPCCModels.jl/pull/13).

"""
function vvvw_opf_model(
    data,
    plants;
    load_factor=1.0,
    qmin=[g.qmin for g in data.gen],
    qmax=[g.qmax for g in data.gen],
    rate_a=[b.rate_a for b in data.branch],
    scale_obj=1.0,
    name="VoltVarWatt-ACOPF",
)
    nbus = length(data.bus)
    ngen = length(data.gen)
    narc = length(data.arc)
    nplant = length(plants)

    ref_buses = [k for k in 1:nbus if data.bus[k].type == 3]
    bus_index = Dict(b.bus_i => k for (k, b) in enumerate(data.bus))

    connected_arcs = [Int[] for k in 1:nbus]
    for (k, arc) in enumerate(data.arc)
        push!(connected_arcs[arc.bus], k)
    end
    connected_gens = [Int[] for k in 1:nbus]
    for (k, gen) in enumerate(data.gen)
        push!(connected_gens[gen.bus], k)
    end
    connected_plants = [Int[] for k in 1:nbus]
    plant_bus = zeros(Int, nplant)
    for (k, plant) in enumerate(plants)
        haskey(bus_index, plant.bus) || error("Unknown plant bus $(plant.bus)")
        plant_bus[k] = bus_index[plant.bus]
        push!(connected_plants[plant_bus[k]], k)
    end

    # One hinge pair per (plant, curve, knot).
    hinge_plant = Int[]
    hinge_knot = Float64[]
    vv_hinges = [Int[] for _ in 1:nplant]
    vw_hinges = [Int[] for _ in 1:nplant]
    for (k, plant) in enumerate(plants)
        for (curve, hinges) in ((plant.vv, vv_hinges[k]), (plant.vw, vw_hinges[k]))
            isnothing(curve) && continue
            knots, values = curve
            length(knots) == length(values) >= 2 || error("Invalid curve at plant $k")
            all(diff(knots) .> 0) || error("Curve knots must be strictly increasing")
            for v in knots
                push!(hinge_plant, k)
                push!(hinge_knot, v)
                push!(hinges, length(hinge_knot))
            end
        end
    end
    nhinge = length(hinge_knot)

    # Flat start
    vm0 = [clamp(1.0, b.vmin, b.vmax) for b in data.bus]

    model = JuMP.Model()
    JuMP.set_name(model, name)

    JuMP.@variable(model, va[i in 1:nbus], start=0.0)
    JuMP.@variable(model, data.bus[i].vmin <= vm[i in 1:nbus] <= data.bus[i].vmax, start=vm0[i])
    JuMP.@variable(
        model,
        data.gen[i].pmin <= pg[i in 1:ngen] <= data.gen[i].pmax,
        start=(data.gen[i].pmin + data.gen[i].pmax) / 2,
    )
    JuMP.@variable(model, qmin[i] <= qg[i in 1:ngen] <= qmax[i], start=(qmin[i] + qmax[i]) / 2)
    JuMP.@variable(model, p[i in 1:narc])
    JuMP.@variable(model, q[i in 1:narc])
    # Inverter-based plants
    JuMP.@variable(
        model,
        0.0 <= pp[k in 1:nplant] <= plants[k].p_available,
        start=min(plants[k].p_available, plants[k].smax) / 2,
    )
    JuMP.@variable(
        model,
        plants[k].qmin <= qp[k in 1:nplant] <= plants[k].qmax,
        start=clamp(_curve_value(plants[k].vv, vm0[plant_bus[k]]), plants[k].qmin, plants[k].qmax),
    )
    # Hinges
    JuMP.@variable(model, r[h in 1:nhinge] >= 0.0, start=max(vm0[plant_bus[hinge_plant[h]]] - hinge_knot[h], 0.0))
    JuMP.@variable(model, s[h in 1:nhinge] >= 0.0, start=max(hinge_knot[h] - vm0[plant_bus[hinge_plant[h]]], 0.0))

    JuMP.@objective(
        model,
        Min,
        scale_obj * sum(data.gen[i].c[1]*pg[i]^2 + data.gen[i].c[2]*pg[i] + data.gen[i].c[3] for i in 1:ngen),
    )

    for i in ref_buses
        JuMP.@constraint(model, va[i] == 0)
    end

    # Power balance
    for b in 1:nbus
        JuMP.@constraint(model,
            sum(p[a] for a in connected_arcs[b]; init=0.0) ==
            sum(pg[g] for g in connected_gens[b]; init=0.0)
            + sum(pp[k] for k in connected_plants[b]; init=0.0)
            - load_factor * data.bus[b].pd
            - data.bus[b].gs * vm[b]^2
        )
        JuMP.@constraint(model,
            sum(q[a] for a in connected_arcs[b]; init=0.0) ==
            sum(qg[g] for g in connected_gens[b]; init=0.0)
            + sum(qp[k] for k in connected_plants[b]; init=0.0)
            - load_factor * data.bus[b].qd
            + data.bus[b].bs * vm[b]^2
        )
    end

    # Branch power flow physics and limit constraints
    for (i, l) in enumerate(data.branch)
        p_fr, q_fr = p[l.f_idx], q[l.f_idx]
        p_to, q_to = p[l.t_idx], q[l.t_idx]
        vm_fr, vm_to = vm[l.f_bus], vm[l.t_bus]
        va_fr, va_to = va[l.f_bus], va[l.t_bus]

        JuMP.@constraint(
            model,
            p_fr - l.c5*vm_fr^2
            - l.c3 * (vm_fr * vm_to * cos(va_fr - va_to)) - l.c4 * (vm_fr * vm_to * sin(va_fr - va_to))
            == 0.0
        )
        JuMP.@constraint(
            model,
            q_fr + l.c6*vm_fr^2
            + l.c4 * (vm_fr * vm_to * cos(va_fr - va_to))
            - l.c3 * (vm_fr * vm_to * sin(va_fr - va_to))
            == 0.0
        )
        JuMP.@constraint(
            model,
            p_to - l.c7*vm_to^2
            - l.c1 * (vm_to * vm_fr * cos(va_to - va_fr))
            - l.c2 * (vm_to * vm_fr * sin(va_to - va_fr))
            == 0.0
        )
        JuMP.@constraint(
            model,
            q_to + l.c8*vm_to^2
            + l.c2 * (vm_to * vm_fr * cos(va_to - va_fr))
            - l.c1 * (vm_to * vm_fr * sin(va_to - va_fr))
            == 0.0
        )
        JuMP.@constraint(model, l.angmin <= va_fr - va_to <= l.angmax)
        JuMP.@constraint(model, p_fr^2 + q_fr^2 <= rate_a[i]^2)
        JuMP.@constraint(model, p_to^2 + q_to^2 <= rate_a[i]^2)
    end

    # Plant apparent power capability
    for k in 1:nplant
        JuMP.@constraint(model, pp[k]^2 + qp[k]^2 <= plants[k].smax^2)
    end

    # Exact hinges: r - s = vm - v_k, 0 <= r ⟂ s >= 0
    for h in 1:nhinge
        JuMP.@constraint(model, r[h] - s[h] == vm[plant_bus[hinge_plant[h]]] - hinge_knot[h])
        JuMP.@constraint(model, [r[h], s[h]] in MOI.Complements(2))
    end

    # Volt-var equality and volt-watt cap
    for (k, plant) in enumerate(plants)
        if !isnothing(plant.vv)
            w = _curve_weights(plant.vv)
            JuMP.@constraint(model, qp[k] == plant.vv[2][1] + sum(w[j] * r[vv_hinges[k][j]] for j in eachindex(w)))
        end
        if !isnothing(plant.vw)
            w = _curve_weights(plant.vw)
            JuMP.@constraint(model, pp[k] <= plant.vw[2][1] + sum(w[j] * r[vw_hinges[k][j]] for j in eachindex(w)))
        end
    end

    return model
end

# Changes in slope, including the transitions from and to the constant plateaus.
function _curve_weights(curve)
    knots, values = curve
    slopes = diff(values) ./ diff(knots)
    return [first(slopes); diff(slopes); -last(slopes)]
end

_curve_value(::Nothing, v) = 0.0
function _curve_value(curve, v)
    knots, values = curve
    v <= first(knots) && return first(values)
    v >= last(knots) && return last(values)
    k = searchsortedlast(knots, v)
    t = (v - knots[k]) / (knots[k+1] - knots[k])
    return (1 - t) * values[k] + t * values[k+1]
end

"""
    vvvw_network_limits(data, instance)

Return the generator reactive limits and branch ratings of a `VVVW_INSTANCES`
entry: conventional Q bounds are scaled by `q_support`, the upper bound is then
contracted to `qmin + q_upper_fraction * (qmax - qmin)`, and the ratings of
`export_branches` are scaled by `export_rating`.
"""
function vvvw_network_limits(data, instance)
    qmin = [instance.q_support * g.qmin for g in data.gen]
    qmax = [qmin[i] + instance.q_upper_fraction * (instance.q_support * g.qmax - qmin[i]) for (i, g) in enumerate(data.gen)]
    rate_a = [b.rate_a for b in data.branch]
    for i in instance.export_branches
        rate_a[i] *= instance.export_rating
    end
    return qmin, qmax, rate_a
end

function vvvw_opf_model(data, instance::NamedTuple; kwargs...)
    qmin, qmax, rate_a = vvvw_network_limits(data, instance)
    return vvvw_opf_model(
        data,
        instance.plants;
        load_factor=instance.load_scale,
        qmin=qmin,
        qmax=qmax,
        rate_a=rate_a,
        kwargs...,
    )
end
