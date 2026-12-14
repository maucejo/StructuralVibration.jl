"""
    StateSpaceProblem(css::ContinuousStateSpace, u0::Vector{Float64}, h::Float64, F::Matrix{Float64})

Structure containing data for the state-space model

**Constructor**
* `css`: Continuous-time state space model
* `u0`: Initial conditions
* `F`: External force matrix
* `t`: Time vector

**Fields**
* `css`: ContinuousStateSpace
* `F`: External force matrix
* `u0`: Initial conditions
* `h`: Time step
"""
@show_data struct StateSpaceTimeProblem{Tf <: AbstractMatrix, Tu <: AbstractVector, T <: Real}
    css::ContinuousStateSpace
    F::Tf
    u0::Tu
    h::T

    function StateSpaceTimeProblem(css, F::Tf, u0::Tu, t::AbstractRange) where {Tf, Tu}

        h = step(t)
        return new{Tf, Tu, typeof(h)}(css, F, u0, h)
    end
end

"""
    StateSpaceTimeSolution(u, du, ddu)

Structure containing the solution of the state-space model

**Fields**
* `u`: Displacement matrix or vector
* `du`: Velocity matrix or vector
* `ddu`: Acceleration matrix or vector
"""
@show_data struct StateSpaceTimeSolution{T <: Real}
    u::Matrix{T}
    du::Matrix{T}
    ddu::Matrix{T}
end

"""
    StateSpaceFRFProblem(css::ContinuousStateSpace, freq, So, Se)

Structure containing the data feeding the direct solver for calculating an FRF

**Fields**
* `css`: Continuous-time state space model
* `freq`: Frequencies of interest (a scalar is accepted for a single frequency)
* `So`: Selection matrix for observation points
* `Se`: Selection matrix for excitation points

**Note**
It is assumed that the output equation is of the form y = So*x
"""
@show_data struct StateSpaceFRFProblem{Tf <: AbstractVector{<:Real}, Tso <: AbstractMatrix, Tse <: AbstractMatrix}
    css::ContinuousStateSpace
    freq::Tf
    So::Tso
    Se::Tse

    function StateSpaceFRFProblem(css, freq::Union{Real, AbstractVector{<:Real}}, So::Tso = I(Int(size(css.Ac, 1)/2)), Se::Tse = I(size(css.Bc, 2))) where {Tso, Tse}
        freqv = _freq_vector(freq)
        return new{typeof(freqv), Tso, Tse}(css, freqv, So, Se)
    end
end

"""
    StateSpaceModalFRFProblem(css::ContinuousStateSpace, freq, So, Se, n)

Structure containing the data feeding the direct solver for calculating an FRF

**Fields**
* `css`: Continuous-time state space model
* `freq`: Frequencies of interest (a scalar is accepted for a single frequency)
* `So`: Selection matrix for observation points
* `Se`: Selection matrix for excitation points
* `n`: Number of mode pairs to keep in the modal basis (default = size(css.Ac, 2) ÷ 2)
"""
@show_data struct StateSpaceModalFRFProblem{Tf <: AbstractVector{<:Real}, Tso <: AbstractMatrix, Tse <: AbstractMatrix}
    css::ContinuousStateSpace
    freq::Tf
    So::Tso
    Se::Tse
    n::Int

    function StateSpaceModalFRFProblem(css, freq::Union{Real, AbstractVector{<:Real}}, So::Tso = I(Int(size(css.Ac, 1)/2)), Se::Tse = I(size(css.Bc, 2)), n = size(css.Ac, 2) ÷ 2) where {Tso, Tse}
        freq = _freq_vector(freq)
        Tf = typeof(freq)

        n > 0 || throw(ArgumentError("n must be greater than 0"))

        return new{Tf, Tso, Tse}(css, freq, So, Se, n)
    end
end

"""
    StateSpaceFRFSolution(u)

Structure containing the solution of the state-space model

**Field**
* `u`: FRF matrix
"""
@show_data struct StateSpaceFRFSolution{T <: Complex}
    u::Array{T, 3}
end

"""
    StateSpaceFreqProblem(css::ContinuousStateSpace, F, freq, So)

Structure containing the data feeding the modal solver for calculating the frequency response

**Fields**
* `css`: Continuous-time state space model
* `F`: External force matrix (a vector is accepted for a single frequency)
* `freq`: Frequencies of interest (a scalar is accepted for a single frequency)
* `So`: Selection matrix for observation points
"""
@show_data struct StateSpaceFreqProblem{TF <: AbstractMatrix, Tf <: AbstractVector{<:Real}, Ts <: AbstractMatrix}
    css::ContinuousStateSpace
    F::TF
    freq::Tf
    So::Ts

    function StateSpaceFreqProblem(css, F::AbstractVecOrMat, freq::Union{Real, AbstractVector{<:Real}}, So::Ts = I(Int(size(css.Ac, 1)/2))) where Ts
        freqv = _freq_vector(freq)
        Fm = _force_matrix(F)
        return new{typeof(Fm), typeof(freqv), Ts}(css, Fm, freqv, So)
    end
end

"""
    StateSpaceModalFreqProblem(css::ContinuousStateSpace, F, freq, So, n)

Structure containing the data feeding the modal solver for calculating the frequency response

**Fields**
* `css`: Continuous-time state space model
* `F`: External force matrix (a vector is accepted for a single frequency)
* `freq`: Frequencies of interest (a scalar is accepted for a single frequency)
* `So`: Selection matrix for observation points
* `n`: Number of mode pairs to keep in the modal basis (default = size(css.Ac, 2) ÷ 2)
"""
@show_data struct StateSpaceModalFreqProblem{TF <: AbstractMatrix, Tf <: AbstractVector{<:Real}, Ts <: AbstractMatrix}
    css::ContinuousStateSpace
    F::TF
    freq::Tf
    So::Ts
    n::Int

    function StateSpaceModalFreqProblem(css, F::AbstractVecOrMat, freq::Union{Real, AbstractVector{<:Real}}, So::Ts = I(Int(size(css.Ac, 1)/2)), n = size(css.Ac, 2) ÷ 2) where Ts
        freq = _freq_vector(freq)
        F = _force_matrix(F)
        Tf = typeof(freq)
        TF = typeof(F)

        n > 0 || throw(ArgumentError("n must be greater than 0"))

        return new{TF, Tf, Ts}(css, F, freq, So, n)
    end
end

"""
    StateSpaceFreqSolution(u)

Structure containing the solution of the state-space model

**Field**
* `u`: Frequency response matrix
"""
@show_data struct StateSpaceFreqSolution{T <: Complex}
    u::Matrix{T}
end

"""
    solve(prob::StateSpaceTimeProblem, alg::Discretization = ZOH(); progress = true)

Solves a time problem using the discrete-time state-space model obtained with `c2d`

**Inputs**
* `prob`: Time problem
* `alg::Discretization`: Discretization method
    * `ZOH()`: Zero-order Hold method (default)
    * `FOH()`: First-order Hold method
    * `BLH()`: Band-limited Hold method
* `progress`: Show progress bar (default = true)

**Output**
* `StateSpaceSolution`: Solution of the state-space model

**Note**

To use a 4th order Runge-Kutta scheme, call `solve(prob, RK4())`.
"""
function solve(prob::StateSpaceTimeProblem, alg::Discretization = ZOH(); progress = true)

    (; css, F, u0, h) = prob
    dss = c2d(css, h, alg)

    nx = size(css.Ac, 1)
    nt = size(F, 2)
    m = nx ÷ 2
    x = similar(F, nx, nt)
    A = similar(F, m, nt)

    x[:, 1] .= u0[:]
    A[:, 1] .= css.Bc[m+1:end, :]*F[:, 1] .+ css.Ac[m+1:end, :]*x[:, 1]

    p = Progress(nt, desc = "State Space Time Problem - $(nameof(typeof(alg)))...", showspeed = true)
    @views @inbounds for k in 1:nt-1
        progress ? next!(p) : nothing

        ss_step!(x[:, k+1], dss, alg, x[:, k], F[:, k], F[:, k+1])

        A[:, k+1] .= css.Bc[m+1:end, :]*F[:, k+1] .+ css.Ac[m+1:end, :]*x[:, k+1]
    end

    return StateSpaceTimeSolution(x[1:m, :], x[m+1:end, :], A)
end

"""
    ss_step!(xnext, dss, alg::Discretization, x, Fk, Fnext)

Compute in place the state at the next time step from the discrete-time state equation
* `ZOH`, `BLH`: x[k+1] = Ad*x[k] + Bd*F[k]
* `FOH`: x[k+1] = Ad*x[k] + Bd*F[k] + Bdp*F[k+1]
"""
ss_step!(xnext, dss, ::Union{ZOH, BLH}, x, Fk, _) =xnext .= dss.Ad*x .+ dss.Bd*Fk

ss_step!(xnext, dss, ::FOH, x, Fk, Fnext) = xnext .= dss.Ad*x .+ dss.Bd*Fk .+ dss.Bdp*Fnext


"""
    solve(prob::StateSpaceTimeProblem, alg::RK4; progress = true)

Solves a time problem by integrating the continuous-time state equation with a 4th order Runge-Kutta scheme

**Inputs**
* `prob`: Time problem
* `alg`: Time integration algorithm - `RK4()`
* `progress`: Show progress bar (default = true)

**Output**
* `StateSpaceSolution`: Solution of the state-space model
"""
function solve(prob::StateSpaceTimeProblem, alg::RK4; progress = true)
    (; css, u0, F, h) = prob
    (; Ac, Bc) = css

    nx = size(css.Ac, 1)
    nt = size(F, 2)
    m = nx ÷ 2
    x = similar(F, nx, nt)
    A = similar(F, m, nt)

    # Intermediate vectors
    k1 = similar(F, nx)
    k2 = similar(k1)
    k3 = similar(k1)
    k4 = similar(k1)
    Fn_2 = similar(F, m)

    x[:, 1] .= u0[:]

    p = Progress(nt, desc = "State Space Time Problem - RK4...", showspeed = true)
    @views @inbounds for k in 1:nt-1
        progress ? next!(p) : nothing

        Fn_2 .= (F[:, k] .+ F[:, k+1])/2

        k1 .= Ac*x[:, k] .+ Bc*F[:, k]
        k2 .= Ac*(x[:, k] .+ h*k1/2) .+ Bc*Fn_2
        k3 .= Ac*(x[:, k] .+ h*k2/2) .+ Bc*Fn_2
        k4 .= Ac*(x[:, k] .+ h*k3) .+ Bc*F[:, k+1]

        @. x[:, k+1] = x[:, k] + h*(k1 + 2k2 + 2k3 + k4)/6
        A[:, k+1] .= css.Bc[m+1:end, :]*F[:, k+1] .+ css.Ac[m+1:end, :]*x[:, k+1]
    end

    return StateSpaceTimeSolution(x[1:m, :], x[m+1:end, :], A)
end

"""
    solve(prob::StateSpaceFRFProblem; quantity = Displacement(), progress = true)
    solve(prob::StateSpaceModalFRFProblem; quantity = Displacement(), progress = true)

Computes the FRF matrix by direct or modal method

**Inputs**
* `prob`: Structure containing the problem data
* `quantity::ResponseQuantity`: Type of FRF to compute
    * `Displacement()`: Admittance (default)
    * `Velocity()`: Mobility
    * `Acceleration()`: Accelerance
* `progress`: Show progress bar (default = true)

**Output**
* `sol`: FRFSolution structure
    * `u`: FRF matrix
"""
function solve(prob::StateSpaceFRFProblem; quantity::ResponseQuantity = Displacement(), progress = true)

    # Initialisation
    (; css, freq, So, Se) = prob

    # For type stability
    Ac = similar(freq, size(css.Ac))
    Bc = similar(freq, size(css.Bc))
    Ac .= css.Ac
    Bc .= css.Bc

    no = size(So, 1)
    ne = size(Se, 1)
    nstate, nu = size(Bc)
    ns = nstate ÷ 2
    nf = length(freq)

    FRF = similar(Ac, Complex{eltype(Ac)}, no, ne, nf)
    M = similar(Ac, Complex{eltype(Ac)}, nstate, nu)

    # Observation operator of the response quantity
    obs = ss_direct_observation(quantity, So, Ac, Bc, ns)

    ωf = 2π*freq
    p = Progress(nf, desc = "State Space FRF Problem - Direct method...", showspeed = true)
    for (f, ω) in enumerate(ωf)
        progress ? next!(p) : nothing

        M .= (1im*ω*I - Ac)\Bc

        FRF[:, :, f] .= obs(M, Se')
    end

    return StateSpaceFRFSolution(FRF)
end

"""
    solve(prob::StateSpaceFRFProblem; quantity = Displacement(), progress = true)
    solve(prob::StateSpaceModalFRFProblem; quantity = Displacement(), progress = true)

Computes the FRF matrix by direct or modal method

**Inputs**
* `prob`: Structure containing the problem data
* `quantity::ResponseQuantity`: Type of FRF to compute
    * `Displacement()`: Admittance (default)
    * `Velocity()`: Mobility
    * `Acceleration()`: Accelerance
* `progress`: Show progress bar (default = true)

**Output**
* `sol`: FRFSolution structure
    * `u`: FRF matrix
"""
function solve(prob::StateSpaceModalFRFProblem; quantity::ResponseQuantity = Displacement(), progress = true)

    # Initialisation
    (; css, freq, So, Se, n) = prob

    # For type stability
    Ac = similar(freq, size(css.Ac))
    Bc = similar(freq, size(css.Bc))
    Ac .= css.Ac
    Bc .= css.Bc

    no = size(So, 1)
    ne = size(Se, 1)
    nstate, nu = size(Bc)
    ns = nstate ÷ 2
    nf = length(freq)

    # Compute modal information
    λ, Ψ = eigenmode(Ac, n)

    B = similar(Ψ, 2n, nu)
    B .= Ψ\Bc

    Be = B*Se'

    # Observation operator of the response quantity
    obs = ss_modal_frf_observation(quantity, So, Se, Ψ, Ac, Bc, ns)

    # Signature for solving type instability
    FRF = similar(λ, no, ne, nf)
    M = Diagonal(similar(λ, 2n))
    indm = diagind(M)

    ωf = 2π*freq
    p = Progress(nf, desc = "State Space FRF Problem - Modal approach...", showspeed = true)
    for (f, ω) in enumerate(ωf)
        progress ? next!(p) : nothing

        @. M[indm] = 1/(1im*ω - λ)

        FRF[:, :, f] .= obs(M, Be)
    end

    return StateSpaceFRFSolution(FRF)
end

"""
    solve(prob::StateSpaceFreqProblem; quantity = Displacement(), progress = true)
    solve(prob::StateSpaceModalFreqProblem; quantity = Displacement(), progress = true)

Computes the frequency response by direct or modal method

**Inputs**
* `prob`: Structure containing the problem data
* `quantity::ResponseQuantity`: Type of response to compute
    * `Displacement()`: Displacement (default)
    * `Velocity()`: Velocity
    * `Acceleration()`: Acceleration
* `progress`: Show progress bar

**Output**
`sol`: Solution of the problem
    * `u`: Response spectrum matrix
"""
function solve(prob::StateSpaceFreqProblem; quantity::ResponseQuantity = Displacement(), progress = true)
    # Initialisation
    (; css, freq, F, So) = prob

    # For type stability
    Ac = similar(freq, size(css.Ac))
    Bc = similar(freq, size(css.Bc))
    Ac .= css.Ac
    Bc .= css.Bc

    no = size(So, 1)
    nstate, nu = size(Bc)
    ns = nstate ÷ 2
    nf = length(freq)

    y = similar(Ac, Complex{eltype(Ac)}, no, nf)
    M = similar(Ac, Complex{eltype(Ac)}, nstate, nu)

    # Observation operator of the response quantity
    obs = ss_direct_observation(quantity, So, Ac, Bc, ns)

    ωf = 2π*freq
    p = Progress(nf, desc = "State Space Frequency Problem - Direct method...", showspeed = true)
    for (f, (ω, Fe)) in enumerate(zip(ωf, eachcol(F)))
        progress ? next!(p) : nothing

        M .= (1im*ω*I - Ac)\Bc

        y[:, f] .= obs(M, Fe)
    end

    return StateSpaceFreqSolution(y)
end

"""
    solve(prob::StateSpaceFreqProblem; quantity = Displacement(), progress = true)
    solve(prob::StateSpaceModalFreqProblem; quantity = Displacement(), progress = true)

Computes the frequency response by direct or modal method

**Inputs**
* `prob`: Structure containing the problem data
* `quantity::ResponseQuantity`: Type of response to compute
    * `Displacement()`: Displacement (default)
    * `Velocity()`: Velocity
    * `Acceleration()`: Acceleration
* `progress`: Show progress bar

**Output**
`sol`: Solution of the problem
    * `u`: Response spectrum matrix
"""
function solve(prob::StateSpaceModalFreqProblem; quantity::ResponseQuantity = Displacement(), progress = true)
    # Initialisation
    (; css, F, freq, So, n) = prob

    # For type stability
    Ac = similar(freq, size(css.Ac))
    Bc = similar(freq, size(css.Bc))
    Ac .= css.Ac
    Bc .= css.Bc

    no = size(So, 1)
    nstate, nu = size(Bc)
    ns = nstate ÷ 2
    nf = length(freq)

    # Compute modal information
    λ, Ψ = eigenmode(Ac, n)

    B = similar(Ψ, 2n, nu)
    B .= Ψ\Bc

    # Observation operator of the response quantity
    obs = ss_modal_freq_observation(quantity, So, Ψ, Ac, Bc, ns)

    y = similar(λ, no, nf)
    M = Diagonal(similar(λ, 2n))
    indm = diagind(M)

    ωf = 2π*freq
    p = Progress(nf, desc = "State Space Frequency Problem - Modal approach...", showspeed = true)
    for (f, (ω, Fe)) in enumerate(zip(ωf, eachcol(F)))
        progress ? next!(p) : nothing

        @. M[indm] = 1/(1im*ω - λ)

        y[:, f] .= obs(M, B, Fe)
    end

    return StateSpaceFreqSolution(y)
end

## Observation operators of the response quantity
"""
    ss_direct_observation(quantity::ResponseQuantity, So, Ac, Bc, ns)

Build the observation operator `(M, R) -> y` of the direct state-space frequency solvers, where `M = (iωI - Ac)⁻¹Bc` and `R` is the excitation (`Se'` or the force vector)
* `Displacement()`: y = So*M[1:ns, :]*R
* `Velocity()`: y = So*M[ns+1:end, :]*R
* `Acceleration()`: y = (C*M + D)*R, with C = So*Ac[ns+1:end, :] and D = So*Bc[ns+1:end, :]
"""
ss_direct_observation(::Displacement, So, Ac, Bc, ns) = (M, R) -> So*M[1:ns, :]*R

ss_direct_observation(::Velocity, So, Ac, Bc, ns) = (M, R) -> So*M[ns+1:end, :]*R

function ss_direct_observation(::Acceleration, So, Ac, Bc, ns)
    C = So*Ac[ns+1:end, :]
    D = So*Bc[ns+1:end, :]

    return (M, R) -> (C*M .+ D)*R
end

# Observation of the modal states for the displacement and the velocity
ss_modal_output(::Displacement, So, Ψ, ns) = So*Ψ[1:ns, :]
ss_modal_output(::Velocity, So, Ψ, ns) = So*Ψ[ns+1:end, :]

"""
    ss_modal_frf_observation(quantity::ResponseQuantity, So, Se, Ψ, Ac, Bc, ns)

Build the observation operator `(M, Be) -> H` of the modal state-space FRF solver, where `M` is the diagonal matrix of the modal transfer functions and `Be = B*Se'`
"""
function ss_modal_frf_observation(quantity::Union{Displacement, Velocity}, So, Se, Ψ, Ac, Bc, ns)
    Ψo = ss_modal_output(quantity, So, Ψ, ns)

    return (M, Be) -> Ψo*M*Be
end

function ss_modal_frf_observation(::Acceleration, So, Se, Ψ, Ac, Bc, ns)
    C = So*Ac[ns+1:end, :]*Ψ
    D = So*Bc[ns+1:end, :]*Se'

    return (M, Be) -> C*M*Be .+ D
end

"""
    ss_modal_freq_observation(quantity::ResponseQuantity, So, Ψ, Ac, Bc, ns)

Build the observation operator `(M, B, Fe) -> y` of the modal state-space frequency solver, where `M` is the diagonal matrix of the modal transfer functions, `B = Ψ⁻¹Bc` and `Fe` the force vector
"""
function ss_modal_freq_observation(quantity::Union{Displacement, Velocity}, So, Ψ, Ac, Bc, ns)
    Ψo = ss_modal_output(quantity, So, Ψ, ns)

    return (M, B, Fe) -> Ψo*M*B*Fe
end

function ss_modal_freq_observation(::Acceleration, So, Ψ, Ac, Bc, ns)
    C = So*Ac[ns+1:end, :]*Ψ
    D = So*Bc[ns+1:end, :]

    return (M, B, Fe) -> (C*M*B .+ D)*Fe
end
