# roots.jl
# Model-agnostic numerics: scalar root finding on a grid (with NaN where a
# function is undefined) and a finite-difference Jacobian.

"""
    finite_difference_jacobian(rhs!, u, p; h = 1e-7)

Jacobian of the in-place vector field `rhs!(du, u, p)` at `u`, by central
differences with step `h`.
"""
function finite_difference_jacobian(rhs!, u, p; h = 1e-7)
    n = length(u)
    J = zeros(n, n)
    u_plus, u_minus = copy(u), copy(u)
    f_plus, f_minus = similar(u), similar(u)
    for j in 1:n
        u_plus[j] += h; u_minus[j] -= h
        rhs!(f_plus, u_plus, p); rhs!(f_minus, u_minus, p)
        J[:, j] .= (f_plus .- f_minus) ./ 2h
        u_plus[j] = u[j]; u_minus[j] = u[j]
    end
    return J
end

"""
    scalar_roots(f, grid; bisect_steps = 100)

All roots of the scalar function `f` found as sign changes on `grid`, each
refined by bisection. `f` may return NaN where it is undefined (e.g. where a
solution branch ends at a fold): a root between the last finite point and
that edge is found too.
"""
function scalar_roots(f, grid; bisect_steps = 100)
    values = [f(x) for x in grid]
    roots = Float64[]
    for i in 1:length(grid)-1
        a, b, fa, fb = grid[i], grid[i+1], values[i], values[i+1]
        isnan(fa) && isnan(fb) && continue
        if isnan(fa) || isnan(fb)
            # the branch ends (a fold) inside this interval: a root can sit
            # between the finite end and the edge, so compare signs there
            x_finite, f_finite, x_nan = isnan(fa) ? (b, fb, a) : (a, fa, b)
            x_edge = last_finite_point(f, x_finite, x_nan)
            f_edge = f(x_edge)
            (isnan(f_edge) || f_edge == 0 || sign(f_edge) == sign(f_finite)) && continue
            lo, hi, f_lo = x_finite < x_edge ? (x_finite, x_edge, f_finite) : (x_edge, x_finite, f_edge)
            push!(roots, bisect_sign_change(f, lo, hi, f_lo, bisect_steps))
            continue
        end
        sign(fa) == sign(fb) && continue
        push!(roots, bisect_sign_change(f, a, b, fa, bisect_steps))
    end
    return roots
end

"Bisection for a sign change of `f` in [a, b], given `fa = f(a)`. Returns the midpoint of the final bracket."
function bisect_sign_change(f, a, b, fa, steps)
    for _ in 1:steps
        mid = (a + b) / 2
        f_mid = f(mid)
        isnan(f_mid) && break
        if sign(f_mid) == sign(fa)
            a, fa = mid, f_mid
        else
            b = mid
        end
    end
    return (a + b) / 2
end

"Last point where `f` is finite between `x_finite` (finite) and `x_nan` (NaN), by bisection."
function last_finite_point(f, x_finite, x_nan; steps = 60)
    for _ in 1:steps
        mid = (x_finite + x_nan) / 2
        isnan(f(mid)) ? (x_nan = mid) : (x_finite = mid)
    end
    return x_finite
end
