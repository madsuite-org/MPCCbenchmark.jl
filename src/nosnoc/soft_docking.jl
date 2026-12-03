# Adapted from the NOMICC 2026 exercises (soft-docking solution, MPCC formulation)
# https://github.com/syscop/nomicc26_exercises/blob/2bfcb07acb935a2bd487e0fc405d5cd737d1eb04/solutions/soft-docking/main.py

"""
    nosnoc_soft_docking_model(N, nfe, rk::RKScheme; kwargs...)

Spacecraft soft-docking optimal control problem with complementarity-based logic.

A spacecraft (double integrator, mass `mass`) approaches a docking site at `p_d`.
Inside the trigger sphere of radius `r_cone` around the site, the speed must satisfy
`‖v‖ ≤ α d` and the spacecraft must stay inside an approach cone of half-angle
`θ_max` aligned with `n_d`, where `d = ‖p - p_d‖`. The implication
`d ≤ r_cone ⟹ (G_speed ≤ 0 and G_los ≤ 0)` is encoded at every stage with

    0 ≤ y       ⟂ r_cone y - (r_cone + ε - d) ≥ 0     (trigger, y = max(H, 0)/r_cone)
    0 ≤ y_speed ⟂ s_speed ≥ 0,   G_speed ≤ s_speed
    0 ≤ y_los   ⟂ s_los   ≥ 0,   G_los   ≤ s_los
    y = y_speed = y_los

The trigger pair is written with an explicit slack `w = r_cone y - H ≥ 0` so that every
complementarity constraint is a pair of variables.

The horizon `T` is split into `N` control intervals with piecewise-constant thrust, and each
interval into `nfe` finite elements. States and soft-docking constraints are imposed at the
end of every element. The dynamics are linear and are discretized exactly (this is what one
RK4 step gives for a double integrator with constant input), so `rk` is not used. With
`nfe = 1`, `bound_slacks = false` and the other keyword arguments at their defaults, the
model is the reference formulation (`spacecraft_ocp_with_softdocking_mpcc`). The stage cost is averaged over the elements of an
interval, so `nfe > 1` refines the same objective.

`norm_smoothing = δ` replaces the Euclidean norms by `sqrt(‖⋅‖² + δ²)`. The default `δ = 0`
keeps the reference formulation, whose norms are not differentiable at the origin.

`bound_slacks = true` adds the redundant bounds `s_speed ≤ ‖v_max‖` and
`s_los ≤ d_max (1 + cos θ_max)`, the big-M constants of the MINLP formulation, as linear
constraints. They do not cut any feasible trajectory, since `G_speed ≤ ‖v‖ ≤ ‖v_max‖` and
`G_los ≤ d (1 + cos θ_max)`. Without them, the slacks are undetermined at the stages outside
the trigger region (`y = 0`), and interior-point methods drive them to very large values,
which stalls the convergence of the dual infeasibility. Set `bound_slacks = false` for the
reference formulation, where the slacks are unbounded.

"""
function nosnoc_soft_docking_model(
    N,
    nfe,
    rk::RKScheme;
    T=150.0,
    mass=1500.0,
    p_d=[0.0, 0.0, 0.0],
    p_0=[1000.0, 1000.0, 500.0],
    v_0=[50.0, 10.0, -5.0],
    max_force=5000.0,
    max_position=[2000.0, 2000.0, 2000.0],
    min_position=[-10.0, -10.0, -10.0],
    max_velocity=[500.0, 500.0, 500.0],
    epsilon=1e-2,
    Q_position=Matrix(1.0I, 3, 3),
    rho_control=1e-1,
    r_cone=100.0,
    alpha=0.1,
    theta_max=deg2rad(45.0),
    orientation=[1.0, 1.0, 0.0],
    use_terminal_constraint=false,
    norm_smoothing=0.0,
    bound_slacks=true,
)
    nh = N * nfe      # total number of finite elements
    h = T / nh        # length of a finite element
    n_d = orientation ./ norm(orientation)
    x_0 = [p_0; v_0]
    x_min = [min_position; -max_velocity]
    x_max = [max_position; max_velocity]
    ctrl(t) = div(t - 1, nfe) + 1   # control interval of finite element t
    δ2 = norm_smoothing^2

    model = Model()
    JuMP.set_name(model, "NOSNOC-SOFT-DOCKING")

    @variable(model, -max_force <= u[i=1:3, j=1:N] <= max_force, start=0.0)
    @variable(model, x_min[i] <= x[i=1:6, t=1:nh] <= x_max[i], start=x_0[i])
    # Auxiliary variables (y, y_speed, s_speed, y_los, s_los)
    @variable(model, A[1:5, 1:nh] >= 0.0, start=1.0)
    # Slack of the trigger condition: w = r_cone y - H
    d_0 = sqrt(sum((p_0 .- p_d).^2) + δ2)
    @variable(model, w[1:nh] >= 0.0, start=max(r_cone - (r_cone + epsilon - d_0), 0.0))

    # Exact discretization of p' = v, v' = u / mass
    xp(t, i) = t == 1 ? x_0[i] : x[i, t-1]
    @constraint(model, [i=1:3, t=1:nh], x[i, t] == xp(t, i) + h * xp(t, i+3) + h^2 / (2 * mass) * u[i, ctrl(t)])
    @constraint(model, [i=1:3, t=1:nh], x[i+3, t] == xp(t, i+3) + h / mass * u[i, ctrl(t)])

    # Relative position, distance to the docking site and speed
    @expression(model, q[i=1:3, t=1:nh], x[i, t] - p_d[i])
    @expression(model, dist[t=1:nh], sqrt(sum(q[i, t]^2 for i in 1:3) + δ2))
    @expression(model, speed[t=1:nh], sqrt(sum(x[i, t]^2 for i in 4:6) + δ2))

    # Trigger: 0 <= y ⟂ r_cone y - H >= 0, with H = r_cone + ε - d
    @constraint(model, [t=1:nh], w[t] == r_cone * A[1, t] - (r_cone + epsilon - dist[t]))
    @constraint(model, [t=1:nh], [w[t], A[1, t]] in MOI.Complements(2))
    # Relaxed consequences: G_speed <= s_speed, G_los <= s_los
    @constraint(model, [t=1:nh], speed[t] - alpha * dist[t] - A[3, t] <= 0.0)
    @constraint(model, [t=1:nh], dist[t] * cos(theta_max) - sum(q[i, t] * n_d[i] for i in 1:3) - A[5, t] <= 0.0)
    # Slacks vanish when the trigger is active
    @constraint(model, [t=1:nh], [A[2, t], A[3, t]] in MOI.Complements(2))
    @constraint(model, [t=1:nh], [A[4, t], A[5, t]] in MOI.Complements(2))
    @constraint(model, [t=1:nh], A[2, t] == A[4, t])
    @constraint(model, [t=1:nh], A[1, t] == A[2, t])
    # Redundant upper bounds on the slacks (the big-M constants of the MINLP formulation).
    # Written as linear constraints: a variable upper bound on the second member of a pair
    # would turn it into a mixed complementarity constraint.
    if bound_slacks
        M_speed = norm(max_velocity) + norm_smoothing
        d_max = norm(max.(abs.(min_position .- p_d), abs.(max_position .- p_d))) + norm_smoothing
        M_los = d_max * (1 + cos(theta_max))
        @constraint(model, [t=1:nh], A[3, t] <= M_speed)
        @constraint(model, [t=1:nh], A[5, t] <= M_los)
    end

    # Objective
    stage_cost = sum(
        sum(Q_position[i, j] * q[i, t] * q[j, t] for i in 1:3, j in 1:3) +
        rho_control * sum(u[i, ctrl(t)]^2 for i in 1:3)
        for t in 1:nh
    ) / nfe
    if use_terminal_constraint
        @constraint(model, [i=1:3], x[i, nh] == p_d[i] + epsilon * orientation[i])
        @constraint(model, [i=4:6], x[i, nh] == 0.0)
        @objective(model, Min, stage_cost / T)
    else
        @objective(
            model,
            Min,
            stage_cost / T +
            1e1 * sum(q[i, nh]^2 for i in 1:3) +
            1e2 * sum(x[i, nh]^2 for i in 4:6),
        )
    end

    return model
end
