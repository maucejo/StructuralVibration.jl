"""
    ContinuousStateSpace(Ac, Bc)

Continuous-time state-space model

**Fields**
* `Ac`: Continuous-time state matrix A
* `Bc`: Continuous-time input matrix B
"""
@show_data struct ContinuousStateSpace{T <: Real}
    Ac::Matrix{T}
    Bc::Matrix{T}
end

"""
    DiscreteStateSpace(Ad, Bd, Bdp)

Discrete-time state-space model

**Fields**
* `Ad`: Discrete-time state matrix A
* `Bd`: Discrete-time input matrix B
* `Bdp`: Discrete-time input matrix Bp, applied to the input at the next time step (only for `FOH()`, `RK4()` and Newmark-family schemes; zero otherwise)

**Note**

The discrete-time state equation is z[k+1] = Ad*z[k] + Bd*u[k] + Bdp*u[k+1]

The state vector is z = [x; ẋ] for a model obtained with `c2d`, and z = [x; ẋ; ẍ] for a model obtained with a Newmark-family scheme (see `ss_model` and `ss_modal_model`), where x is the displacement vector (replaced by the modal coordinate vector q for a modal model)
"""
@show_data struct DiscreteStateSpace{T <: Real}
    Ad::Matrix{T}
    Bd::Matrix{T}
    Bdp::Matrix{T}

    DiscreteStateSpace(Ad::Matrix{T}, Bd::Matrix{T}, Bdp::Matrix{T} = zero(Bd)) where T = new{T}(Ad, Bd, Bdp)
end

"""
    Discretization

Abstract type of the methods used to convert a continuous-time state-space model into a discrete-time one (see `c2d`)
"""
abstract type Discretization end

"""
    ZOH()

Zero-order Hold discretization method: the input is assumed constant over each time step (default)
"""
struct ZOH <: Discretization end

"""
    FOH()

First-order Hold discretization method: the input is assumed to vary linearly over each time step
"""
struct FOH <: Discretization end

"""
    BLH()

Band-limited Hold discretization method
"""
struct BLH <: Discretization end

"""
    c2d(css::ContinuousStateSpace, h, alg = ZOH())

Converts a continuous-time state-space model to a discrete-time state-space model.

**Inputs**
* `css`: Continuous-time state-space model
* `h`: Sampling time.
* `alg`: Discretization method
    * `ZOH()`: Zero-order Hold method (default)
    * `FOH()`: First-order Hold method
    * `BLH()`: Band-limited Hold method
    * `RK4()`: 4th order Runge-Kutta method

**Output**
* `DiscreteStateSpace`: Discrete-time state-space model
    * `Ad`: Discrete-time state-space matrix A
    * `Bd`: Discrete-time state-space matrix B
    * `Bdp`: Discrete-time state-space matrix Bp (only for `FOH()` and `RK4()`; zero otherwise)

**Note**

For `ZOH()` and `FOH()`, the matrices are extracted from the exponential of an augmented matrix [1]. `Ac` is not inverted, so that structures with rigid-body modes (e.g. free-free structures) can be discretized.

**Reference**

[1] C. F. Van Loan. "Computing integrals involving the matrix exponential". IEEE Transactions on Automatic Control, 23(3), 395-404, 1978.
"""
c2d(css::ContinuousStateSpace, h) = c2d(css, h, ZOH())

function c2d(css::ContinuousStateSpace, h, ::ZOH)
    (; Ac, Bc) = css
    nx, nu = size(Bc)

    # exp([Ac*h Bc*h; 0 0]) = [Ad Bd; 0 I]
    E = zeros(eltype(Ac), nx + nu, nx + nu)
    E[1:nx, 1:nx] .= Ac*h
    E[1:nx, nx+1:end] .= Bc*h
    E = exp(E)

    return DiscreteStateSpace(E[1:nx, 1:nx], E[1:nx, nx+1:end])
end

function c2d(css::ContinuousStateSpace, h, ::FOH)
    (; Ac, Bc) = css
    nx, nu = size(Bc)

    # exp([Ac*h Bc*h 0; 0 0 I; 0 0 0]) = [Ad Bf+Bg Bg; 0 I I; 0 0 I]
    E = zeros(eltype(Ac), nx + 2nu, nx + 2nu)
    E[1:nx, 1:nx] .= Ac*h
    E[1:nx, nx+1:nx+nu] .= Bc*h
    E[nx+1:nx+nu, nx+nu+1:end] .= Matrix(I, nu, nu)
    E = exp(E)
    Bg = E[1:nx, nx+nu+1:end]

    return DiscreteStateSpace(E[1:nx, 1:nx], E[1:nx, nx+1:nx+nu] .- Bg, Bg)
end

function c2d(css::ContinuousStateSpace, h, ::BLH)
    (; Ac, Bc) = css
    Ad = exp(Ac*h)
    Bd = Ad*Bc*h

    return DiscreteStateSpace(Ad, Bd)
end

function c2d(css::ContinuousStateSpace, h, ::RK4)
    (; Ac, Bc) = css
    Ad = (24(I + Ac*h) + 12(Ac*h)^2 + 4(Ac*h)^3 + (Ac*h)^4)/24
    Bf = h*(12I + 8Ac*h + 3(Ac*h)^2 + (Ac*h)^3)*Bc/24
    Bg = h*(12I + 4Ac*h + (Ac*h)^2)*Bc/24

    return DiscreteStateSpace(Ad, Bf, Bg)
end

"""
    ss_model(K, M, C)
    ss_model(K, M, C, h, alg::NewmarkFamily)

Generates a state-space model from the mass, damping, and stiffness matrices

**Inputs**
* `K`: Stiffness matrix
* `M`: Mass matrix
* `C`: Damping matrix
* `h`: Time step (discrete-time model only)
* `alg::NewmarkFamily`: Time integration scheme of the Newmark family (discrete-time model only) - `GeneralizedAlpha()`, `HHT()`, `WBZ()`, `Newmark()`, `MidPoint()`, `FoxGoodwin()`, `LinearAcceleration()`

**Output**
* `css`: ContinuousStateSpace, if `h` and `alg` are not given
* `dss`: DiscreteStateSpace, if `h` and `alg` are given

**Note**

The discrete-time model is obtained by writing the time integration scheme in state-space form (see Aucejo et al., MSSP 118, 2019). Its state vector is z = [x; ẋ; ẍ], where x is the displacement vector, and its state equation is z[k+1] = Ad*z[k] + Bd*u[k] + Bdp*u[k+1], where u[k] is the external force vector at time step k.
"""
function ss_model(K, M, C)

    # The state-space matrices are dense
    K, M, C = to_dense(K), to_dense(M), to_dense(C)

    n = size(K, 1)
    Ac = [zeros(n, n) I; -M\K -M\C]
    Bc = [zeros(n, n); M\I]

    return ContinuousStateSpace(Ac, Bc)
end

ss_model(K, M, C, h, alg::NewmarkFamily) = newmark_dss(K, M, C, Matrix{eltype(K)}(I, size(K)), h, alg)

"""
    ss_modal_model(ωn, ξn, ϕn)
    ss_modal_model(ωn, ξn, ϕn, h, alg::NewmarkFamily)

Generates a state-space model from the modal parameters

**Inputs**
* `ωn`: Natural angular frequencies
* `ξn`: Damping ratios
* `ϕn`: Mass-normalized mode shapes
* `h`: Time step (discrete-time model only)
* `alg::NewmarkFamily`: Time integration scheme of the Newmark family (discrete-time model only)
    * `GeneralizedAlpha()`
    * `HHT()`
    * `WBZ()`
    * `Newmark()`
    * `MidPoint()`
    * `FoxGoodwin()`
    * `LinearAcceleration()`

**Output**
* `css`: ContinuousStateSpace, if `h` and `alg` are not given
* `dss`: DiscreteStateSpace, if `h` and `alg` are given

**Note**

The state vector is expressed in modal coordinates q: z = [q; q̇] for the continuous-time model and z = [q; q̇; q̈] for the discrete-time model (see `ss_model`). The input is the external force vector expressed on the physical degrees of freedom (one entry per row of `ϕn`).
"""
function ss_modal_model(ωn, ξn, ϕn)

    m, n = size(ϕn)
    Ac = [zeros(n, n) I; -Diagonal(ωn.^2) -Diagonal(2ξn.*ωn)]
    Bc = [zeros(n, m); ϕn']

    return ContinuousStateSpace(Ac, Bc)
end

ss_modal_model(ωn, ξn, ϕn, h, alg::NewmarkFamily) = newmark_dss(Diagonal(ωn.^2), Diagonal(ones(eltype(ωn), length(ωn))), Diagonal(2ξn.*ωn), ϕn', h, alg)

"""
    newmark_dss(K, M, C, S, h, alg::NewmarkFamily)

Computes the discrete-time state-space model associated to a time integration scheme of the Newmark family

**Inputs**
* `K`: Stiffness matrix
* `M`: Mass matrix
* `C`: Damping matrix
* `S`: Input matrix of the second-order model (M ẍ + C ẋ + K x = S u)
* `h`: Time step
* `alg::NewmarkFamily`: Time integration scheme

**Output**
* `dss`: DiscreteStateSpace with z = [x; ẋ; ẍ]

**Note**

The scheme is written in terms of the acceleration, as in `solve(::DirectTimeProblem, ::NewmarkFamily)`. This formulation is algebraically equivalent to that of Aucejo et al. (MSSP 118, 2019) but does not divide by β, so that it remains valid for explicit schemes (β = 0).
"""
function newmark_dss(K, M, C, S, h, alg::NewmarkFamily)
    (; αf, αm, γ0, β0) = alg

    # Newmark scheme parameters
    γ = γ0 + αf - αm
    β = β0*(1. + αf - αm)^2

    a1 = (1. - γ)*h
    a2 = (0.5 - β)*h^2
    a3 = γ*h
    a4 = β*h^2

    # Effective mass matrix - factorized once
    Meff = (1. - αm)*M + (1. - αf)*a3*C + (1. - αf)*a4*K
    Meff_fact = factorize(Meff)

    # Acceleration at the next time step
    Ka = -(Meff_fact\K)
    Ca = -(Meff_fact\(C + (1. - αf)*h*K))
    Ma = -(Meff_fact\(αm*M + (1. - αf)*(a1*C + a2*K)))
    La = Meff_fact\S

    # Velocity at the next time step
    Kv = a3*Ka
    Cv = I + a3*Ca
    Mv = a1*I + a3*Ma

    # Displacement at the next time step
    Kd = I + a4*Ka
    Cd = h*I + a4*Ca
    Md = a2*I + a4*Ma

    # Conversion to a dense matrix for sparse system matrices
    Ad = Matrix([Kd Cd Md;
                 Kv Cv Mv;
                 Ka Ca Ma])
    Lf = [a4*La; a3*La; La]

    return DiscreteStateSpace(Ad, αf*Lf, (1. - αf)*Lf)
end

"""
    eigenmode(Ac, n)

Computes the eigen of a continuous-time state-space model

**Inputs**
* `Ac`: Continuous-time state-space matrix
* `n`: Number of mode pairs to keep in the modal basis (default: size(Ac, 1) ÷ 2)

*Note: `n` is the number of mode pairs to keep in the basis*

**Outputs**
* `λ`: Eigenvalues
* `Ψ`: Eigenvectors
"""
function eigenmode(Ac, n::Int = size(Ac, 1) ÷ 2)

    # For mechanical systems with real-valued state-space matrices, the eigenvalues and eigenvectors come in complex conjugate pairs. To ensure type stability, we determine the appropriate type for the eigenvalues and eigenvectors based on whether `Ac` is real or complex.
    t = if isreal(Ac)
        Complex{eltype(Ac)}
    else
        eltype(Ac)
    end

    # Compute eigenmodes and ensure type stability
    res = eigen(Ac)
    λ, Ψ = t.(res.values), t.(res.vectors)
    sort_idx = sortperm(abs.(λ))

    return λ[sort_idx][1:2n], Ψ[:, sort_idx][:, 1:2n]
end

"""
    modal_parameters(λ)

Computes the natural angular frequencies and damping ratios from the complex eigenvalues

**Input**
* `λ`: Complex eigenvalues

**Outputs**
* `ωn`: Natural angular frequencies
* `ξn`: Damping ratios
"""
function modal_parameters(λ)
    λn = λ[2:2:end]
    ωn = abs.(λn)
    ξn = -real(λn)./ωn

    return ωn, ξn
end
