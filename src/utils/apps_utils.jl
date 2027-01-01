function free_response_1dof end
function forced_response_1dof end
function free_response_2dof end
function forced_response_2dof end
function newmark_2dof end
function measurement_app end
function ema_app end
function oma_app end

# Computations of the apps, without any dependency on GLMakie so that they can be tested automatically. They are not exported.

"""
    chain_stiffness(m1, m2, f1, f2)

Stiffness matrix of a 2-DOF system, in which the mass 1 is attached to the ground and the mass 2 to the mass 1

**Inputs**
* `m1`, `m2`: Masses of the degrees of freedom
* `f1`, `f2`: Uncoupled natural frequencies, i.e. those of each mass on its own spring (in Hz)

**Output**
* `K`: Stiffness matrix

Note: This function is not intended to be used directly
"""
function chain_stiffness(m1, m2, f1, f2)
    k1 = m1*(2π*f1)^2
    k2 = m2*(2π*f2)^2

    return [k1 + k2 -k2; -k2 k2]
end

chain_mass(m1, m2) = [m1 0.; 0. m2]

# Natural frequencies of the 2-DOF system (in Hz)
coupled_frequencies(m1, m2, f1, f2) = eigenmode(chain_stiffness(m1, m2, f1, f2), chain_mass(m1, m2))[1]/2π

"""
    free_displacement_1dof(m, f0, ξ, x0, v0, t)

Free response of a 1-DOF system

Note: This function is not intended to be used directly
"""
free_displacement_1dof(m, f0, ξ, x0, v0, t) = solve(SdofFreeTimeProblem(Sdof(m, f0, ξ), [x0, v0], t)).u

"""
    forced_displacement_1dof(m, f0, ξ, A, f, x0, v0, t, type_exc)

Response of a 1-DOF system to a harmonic force or base motion of amplitude `A` and frequency `f`

Note: This function is not intended to be used directly
"""
forced_displacement_1dof(m, f0, ξ, A, f, x0, v0, t, type_exc) = solve(SdofHarmonicTimeProblem(Sdof(m, f0, ξ), [x0, v0], t, A, f, type_exc)).u

"""
    transfer_1dof(m, f0, ξ, freq, type_exc)

Transfer function (external force) or transmissibility (base motion) of a 1-DOF system

Note: This function is not intended to be used directly
"""
transfer_1dof(m, f0, ξ, freq, type_exc) = solve(SdofFRFProblem(Sdof(m, f0, ξ), freq, type_exc = type_exc)).u

"""
    free_displacement_2dof(m1, m2, f1, f2, ξ, x0, v0, t)

Free response of a 2-DOF system, where `ξ` is the damping ratio of the two modes

Note: This function is not intended to be used directly
"""
free_displacement_2dof(m1, m2, f1, f2, ξ, x0, v0, t) = solve(FreeModalTimeProblem(chain_stiffness(m1, m2, f1, f2), chain_mass(m1, m2), ξ, (x0, v0), t)).u

"""
    forced_displacement_2dof(m1, m2, f1, f2, ξ, F, f, x0, v0, t)

Response of a 2-DOF system to harmonic forces of amplitudes `F` and frequency `f`

Note: This function is not intended to be used directly
"""
forced_displacement_2dof(m1, m2, f1, f2, ξ, F, f, x0, v0, t) = solve(HarmonicModalTimeProblem(chain_stiffness(m1, m2, f1, f2), chain_mass(m1, m2), ξ, F, f, (x0, v0), t)).u

# Amplitudes of the forces when only the mass k is excited
force_vector(A, k) = k == 1 ? [A, 0.] : [0., A]

"""
    transfer_2dof(m1, m2, f1, f2, ξ, freq)

Transfer function matrix of a 2-DOF system - size (2, 2, nf)

Note: This function is not intended to be used directly
"""
function transfer_2dof(m1, m2, f1, f2, ξ, freq)
    ωn, Φn = eigenmode(chain_stiffness(m1, m2, f1, f2), chain_mass(m1, m2))

    return solve(ModalFRFProblem(ωn, ξ, freq, Φn, Φn), progress = false).u
end

"""
    newmark_comparison(m1, m2, f1, f2, ξ, F, f, x0, v0, T, γ, β, Δt)

Response of a 2-DOF system computed with the Newmark method, and analytical solution at the same times

**Outputs**
* `t`: Time vector, from 0 to `T` with a step `Δt`
* `x`: Response computed with the Newmark method
* `xref`: Analytical solution

Note: This function is not intended to be used directly
"""
function newmark_comparison(m1, m2, f1, f2, ξ, F, f, x0, v0, T, γ, β, Δt)
    K = chain_stiffness(m1, m2, f1, f2)
    M = chain_mass(m1, m2)
    ωn, Φn = eigenmode(K, M)
    C = modal_damping_matrix(M, ωn, ξ, Φn)

    t = 0.:Δt:T
    prob = DirectTimeProblem(K, M, C, F*cos.(2π*f*t)', (x0, v0), t)
    x = solve(prob, Newmark(γ0 = γ, β0 = β), progress = false).u

    return t, x, forced_displacement_2dof(m1, m2, f1, f2, ξ, F, f, x0, v0, t)
end

"""
    newmark_critical_step(fmax, ξ, γ, β)

Critical time step of the Newmark method, for a system whose highest natural frequency is `fmax` (in Hz)

It is equal to `Inf` if the scheme is unconditionally stable, and to `NaN` if it is unstable (γ < 1/2).

**Reference**

[1] T. J. R. Hughes. "The finite element method: Linear static and dynamic finite element analysis". Dover Publications, 2000.

Note: This function is not intended to be used directly
"""
function newmark_critical_step(fmax, ξ, γ, β)
    γ < 0.5 && return NaN
    β ≥ γ/2 && return Inf

    a = γ/2 - β
    b = ξ*(γ - 0.5)

    return (b + sqrt(a + b^2))/(2π*fmax*a)
end

"""
    newmark_stability(γ, β)

Description of the stability of the Newmark method

Note: This function is not intended to be used directly
"""
function newmark_stability(γ, β)
    γ < 0.5 && return "Unstable"
    β < γ/2 && return "Conditional stability"

    return β < (γ + 0.5)^2/4 ? "Unconditionally stable, real roots" : "Unconditionally stable, complex roots"
end

# Relative difference between two responses
relative_difference(x, xref) = norm(x - xref)/max(norm(xref), 1e-12)

# Phase in the range ]-2π, 0]
function negative_phase(z)
    isfinite(z) || return NaN
    ϕ = angle(z)

    return ϕ > 1e-9 ? ϕ - 2π : ϕ
end

"""
    padded_limits(x; padding = 0.05, min_padding = 1e-3)

Limits of an axis on which `x` is plotted, with a margin on both sides. The values that are not finite are ignored.

Note: This function is not intended to be used directly
"""
function padded_limits(x; padding = 0.05, min_padding = 1e-3)
    values = filter(isfinite, x)
    isempty(values) && return (-1., 1.)

    xmin, xmax = extrema(values)
    δ = max(padding*(xmax - xmin), min_padding)

    return (xmin - δ, xmax + δ)
end

"""
    dB_limits(x; range = 150.)

Limits of an axis on which the levels `x` are plotted, rounded to multiples of 10 dB. The values lower than the maximum by more than `range`, or that are not finite, are ignored.

Note: This function is not intended to be used directly
"""
function dB_limits(x; range = 150.)
    values = filter(isfinite, x)
    isempty(values) && return (-10., 10.)

    xmin, xmax = extrema(values)
    lower, upper = 10floor(max(xmin, xmax - range)/10), 10ceil(xmax/10)

    return upper > lower ? (lower, upper) : (lower - 10, upper + 10)
end

"""
    decades(x)

Exponents (kmin, kmax) of the powers of 10 that bound the strictly positive values of `x`

Note: This function is not intended to be used directly
"""
function decades(x)
    values = filter(v -> isfinite(v) && v > 0, x)
    isempty(values) && return (-1, 1)

    xmin, xmax = extrema(values)
    kmin, kmax = floor(Int, log10(xmin)), ceil(Int, log10(xmax))

    return kmax > kmin ? (kmin, kmax) : (kmin - 1, kmax + 1)
end
