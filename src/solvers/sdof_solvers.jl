"""
    ExcitationType

Abstract type of the excitations of a single degree of freedom (Sdof) system
"""
abstract type ExcitationType end

"""
    ExternalForce()

External force applied to the mass of a Sdof system (default)
"""
struct ExternalForce <: ExcitationType end

"""
    BaseMotion()

Imposed displacement of the base of a Sdof system
"""
struct BaseMotion <: ExcitationType end

Base.broadcastable(e::ExcitationType) = Ref(e)

# Uninitialized array of floating-point numbers, including when `x` contains integers
float_similar(x, dims...) = similar(x, float(eltype(x)), dims...)

"""
    SdofFreeTimeProblem(sdof, u0, t)

Structure containing the data of a time problem for a sdof system

**Fields**
* `sdof::Sdof`: Sdof structure
* `u0::AbstractVector`: Initial conditions
    * `x0`: Initial displacement [m]
    * `v0`: Initial velocity [m/s]
* `t::AbstractRange`: Time points at which to evaluate the response
"""
@show_data struct SdofFreeTimeProblem{Tu <: AbstractVector, Tt <: AbstractRange}
    sdof::Sdof
    u0::Tu
    t::Tt

    SdofFreeTimeProblem(sdof, u0::Tu, t::Tt) where {Tu, Tt} = new{Tu, Tt}(sdof, u0, t)
end

"""
    SdofHarmonicTimeProblem(sdof, u0, t, F, ω, type_exc)

Structure containing the data of a time problem for a sdof system subject to a harmonic excitation

**Constructor parameters**
* `sdof::Sdof`: Sdof structure
* `F`: Amplitude of the force excitation [N] or base motion [m]
* `f`: Frequency of the excitation [Hz]
* `u0::AbstractVector`: Initial conditions
    * `x0`: Initial displacement [m]
    * `v0`: Initial velocity [m/s]
* `t::AbstractRange`: Time points at which to evaluate the response
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion

**Fields**
* `sdof::Sdof`: Sdof structure
* `F`: Amplitude of the force excitation [N] or base motion [m]
* `ω`: Frequency of the excitation [rad/s]
* `u0::AbstractVector`: Initial conditions
    * `x0`: Initial displacement [m]
    * `v0`: Initial velocity [m/s]
* `t::AbstractRange`: Time points at which to evaluate the response
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion
"""
@show_data struct SdofHarmonicTimeProblem{Tu <: AbstractVector, Tt <: AbstractRange, T <: Real}
    sdof::Sdof
    u0::Tu
    t::Tt
    F::T
    ω::T
    type_exc::ExcitationType

    function SdofHarmonicTimeProblem(sdof, u0::Tu, t::Tt, F::Real, f::Real, type_exc::ExcitationType = ExternalForce()) where {Tu, Tt}
        T = float(promote_type(typeof(F), typeof(f)))
        return new{Tu, Tt, T}(sdof, u0, t, F, 2π*f, type_exc)
    end
end

"""
    SdofForcedTimeProblem(sdof, u0, t, F, ω, type_exc)

Structure containing the data of a time problem for a sdof system subject to an arbitrary excitation

**Fields**
* `sdof::Sdof`: Sdof structure
* `F::AbstractVector`: Amplitude of the force excitation [N] or base motion [m]
* `u0::AbstractVector`: Initial conditions
    * `x0`: Initial displacement [m]
    * `v0`: Initial velocity [m/s]
* `t::AbstractRange`: Time points at which to evaluate the response
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion
"""
@show_data struct SdofForcedTimeProblem{Tu <: AbstractVector, Tt <: AbstractRange, Tf <: AbstractVector}
    sdof::Sdof
    u0::Tu
    t::Tt
    F::Tf
    type_exc::ExcitationType

    SdofForcedTimeProblem(sdof, u0::Tu, t::Tt, F::Tf, type_exc::ExcitationType = ExternalForce()) where {Tu, Tt, Tf} = new{Tu, Tt, Tf}(sdof, u0, t, F, type_exc)
end

"""
    SdofTimeSolution(u, du, ddu)

Structure containing the data of the solution of the forced response of a sdof system

**Fields**
* `u::Vector{Real}`: Displacement solution
* `du::Vector{Real}`: Velocity solution
* `ddu::Vector{Real}`: Acceleration solution
"""
@show_data struct SdofTimeSolution{T <: Real}
    u::Vector{T}
    du::Vector{T}
    ddu::Vector{T}
end

"""
    SdofFRFProblem(sdof, freq; type_exc = ExternalForce())

Structure containing the data for computing the FRF a sdof system

**Fields**
* `sdof::Sdof`: Sdof structure
* `freq::Union{Real, AbstractVector}`: Frequencies [Hz] (a scalar is accepted for a single frequency)
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion

**Note**

The type of FRF (admittance, mobility or accelerance) is selected when solving the problem (see `solve(prob::SdofFRFProblem)`)
"""
@show_data struct SdofFRFProblem{Tf <: AbstractVector{<:Real}}
    sdof::Sdof
    freq::Tf
    type_exc::ExcitationType

    function SdofFRFProblem(sdof, freq::Union{Real, AbstractVector{<:Real}}; type_exc::ExcitationType = ExternalForce())
        freqv = _freq_vector(freq)
        return new{typeof(freqv)}(sdof, freqv, type_exc)
    end
end

"""
    SdofFrequencyProblem(sdof, freq, F; type_exc = ExternalForce())

Structure containing the data for computing the frequency response of a sdof system

**Fields**
* `sdof::Sdof`: Sdof structure
* `freq::Union{Real, AbstractVector}`: Frequencies [Hz] (a scalar is accepted for a single frequency)
* `F::Union{Number, AbstractVector}`: Force excitation [N] or base motion [m] (a scalar is accepted for a single frequency)
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion

**Note**

The type of response spectrum (displacement, velocity or acceleration) is selected when solving the problem (see `solve(prob::SdofFrequencyProblem)`)
"""
@show_data struct SdofFrequencyProblem{Tf <: AbstractVector{<:Real}, TF <: AbstractVector}
    sdof::Sdof
    freq::Tf
    F::TF
    type_exc::ExcitationType

    function SdofFrequencyProblem(sdof, freq::Union{Real, AbstractVector{<:Real}}, F::Union{Number, AbstractVector}; type_exc::ExcitationType = ExternalForce())
        freqv = _freq_vector(freq)
        Fv = F isa Number ? [F] : F
        return new{typeof(freqv), typeof(Fv)}(sdof, freqv, Fv, type_exc)
    end
end

"""
    SdofFrequencySolution(u)

Structure containing the data of the solution of a frequency problem for a sdof system

**Field**
* `u::Vector{Complex}`: Solution of the frequency problem
   * Response spectrum (displacement, velocity, acceleration) [m, m/s, m/s²]
   * Or Frequency response function (FRF) (Admittance, Mobility, Accelerance) [m/N, m.s/N, m.s²/N]
"""
@show_data struct SdofFrequencySolution{T <: Complex}
    u::Vector{T}
end

"""
    solve(prob::SdofFreeTimeProblem)

Compute the free response of a single degree of freedom (Sdof) system.

**Input**
* `prob`: Structure containing the parameters of the Sdof problem

**Output**
* `sol`: The response of the system at the given time points
    * `u`: Displacement solution
    * `du`: Velocity solution
    * `ddu`: Acceleration solution
"""
function solve(prob::SdofFreeTimeProblem)
    (; sdof, u0, t) = prob
    (; ω0, ξ) = sdof
    x0, v0 = u0

    cache = (
        xh = float_similar(t),
        vh = float_similar(t),
        ah = float_similar(t)
    )

    free_response_sdof!(cache, ω0, ξ, x0, v0, t)

    return SdofTimeSolution(cache.xh, cache.vh, cache.ah)
end

"""
    free_response_sdof!(cache, ω0, ξ, x0, v0, t)

Compute the free response of a single degree of freedom (Sdof) system.

**Inputs**
* `cache`: Cache for the solution
    * `xh`: Displacement
    * `vh`: Velocity
    * `ah`: Acceleration
* `ω0`: Natural angular frequency [rad/s]
* `ξ`: Damping ratio
* `x0`: Initial displacement [m]
* `v0`: Initial velocity [m/s]
* `t`: Time vector
"""
function free_response_sdof!(cache, ω0, ξ, x0, v0, t)
    if ω0 == 0.
        @. cache.xh = x0 + v0*t
        cache.vh .= v0
        cache.ah .= zero(eltype(cache.ah))
    elseif ξ < 1.
        Ω0 = ω0*√(1 - ξ^2)
        A = x0
        B = (v0 + ξ*ω0*x0)/Ω0

        @. cache.xh = (A*cos(Ω0*t) + B*sin(Ω0*t))*exp(-ξ*ω0*t)
        @. cache.vh = Ω0*(-A*sin(Ω0*t) + B*cos(Ω0*t))*exp(-ξ*ω0*t) - ξ*ω0*cache.xh
        @. cache.ah = -2ξ*ω0*cache.vh - ω0^2*cache.xh

    elseif ξ == 1.
        A = x0
        B = v0 + ω0*x0

        @. cache.xh = (A + B*t)*exp(-ω0*t)
        @. cache.vh = B*exp(-ω0*t) - ω0*cache.xh
        @. cache.ah = -2ω0*cache.vh - ω0^2*cache.xh
    else
        β = ω0*√(ξ^2 - 1)
        A = x0
        B = (v0 + ξ*ω0*x0)/β

        @. cache.xh = A*damped_cosh(ω0, ξ, t) + B*damped_sinh(ω0, ξ, t)
        @. cache.vh = β*(A*damped_sinh(ω0, ξ, t) + B*damped_cosh(ω0, ξ, t)) - ξ*ω0*cache.xh
        @. cache.ah = -2ξ*ω0*cache.vh - ω0^2*cache.xh
    end
end

"""
    damped_cosh(ω0, ξ, t)
    damped_sinh(ω0, ξ, t)

Compute `exp(-ξ*ω0*t)*cosh(β*t)` and `exp(-ξ*ω0*t)*sinh(β*t)`, where `β = ω0*√(ξ^2 - 1)` and `ξ > 1`, without the overflow of the hyperbolic functions at large times
"""
damped_cosh(ω0, ξ, t) = exp(slow_pole(ω0, ξ)*t)*(1 + exp(-2ω0*√(ξ^2 - 1)*t))/2
damped_sinh(ω0, ξ, t) = -exp(slow_pole(ω0, ξ)*t)*expm1(-2ω0*√(ξ^2 - 1)*t)/2

# Pole -ξ*ω0 + β of an overdamped system, written to avoid the subtraction of two close numbers
slow_pole(ω0, ξ) = -ω0/(ξ + √(ξ^2 - 1))

"""
    solve(prob::SdofHarmonicTimeProblem)

Computes the forced response of a single degree of freedom (Sdof) system due to an harmonic external force or base motion

**Inputs**
* `prob`: Structure containing the parameters of the Sdof harmonic problem

**Output**
* `sol`: The response of the system at the given time points
    * `u`: Displacement solution
    * `du`: Velocity solution
    * `ddu`: Acceleration solution
"""
function solve(prob::SdofHarmonicTimeProblem)
    (; sdof, u0, t, F, ω, type_exc) = prob
    (; m, ω0, ξ) = sdof
    x0, v0 = u0

    cache = (
        x = float_similar(t),
        v = float_similar(t),
        a = float_similar(t),
        xh = float_similar(t),
        vh = float_similar(t),
        ah = float_similar(t)
    )

    harmonic_response_sdof!(cache, F, ω, x0, v0, m, ω0, ξ, t, type_exc)

    return SdofTimeSolution(cache.x, cache.v, cache.a)
end

"""
    harmonic_response_sdof!(cache, xh, vh, ah, F, ω, x0, v0, m, ω0, ξ, t, type_exc)

Compute the forced response of a single degree of freedom (Sdof) system due to an harmonic external force or base motion

**Inputs**
* `cache`: Cache for the solution
    * `x`: Displacement
    * `v`: Velocity
    * `a`: Acceleration
    * `xh`: Displacement - Homogeneous solution (cache)
    * `vh`: Velocity - Homogeneous solution (cache)
    * `ah`: Acceleration - Homogeneous solution (cache)
* `F`: Amplitude of the force excitation [N] or base motion [m]
* `ω`: Frequency of the excitation [rad/s]
* `x0`: Initial displacement [m]
* `v0`: Initial velocity [m/s]
* `m`: Mass [kg]
* `ω0`: Natural angular frequency [rad/s]
* `ξ`: Damping ratio
* `t::AbtractRange`: Time vector
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion
"""
function harmonic_response_sdof!(cache, F, ω, x0, v0, m, ω0, ξ, t, type_exc::ExcitationType)
    if ξ == 0. && ω0 == ω
        # Variation parameters
        ρ0 = resonance_factor(type_exc, m, ω)*F/2ω
        A = x0
        B = v0/ω
        @. cache.x = A*cos(ω*t) + B*sin(ω*t) + ρ0*t*sin(ω*t)
        @. cache.v = -A*ω*sin(ω*t) + B*ω*cos(ω*t) + ρ0*(sin(ω*t) + ω*t*cos(ω*t))
        @. cache.a = -A*ω^2*cos(ω*t) - B*ω^2*sin(ω*t) + ρ0*(2ω*cos(ω*t) - ω^2*t*sin(ω*t))
    else
        X = sdof_response(type_exc, F, m, ω0, ξ, ω)

        ρ0 = abs.(X)
        ϕ = angle.(X)

        # The homogeneous solution is the free response due to the initial conditions, minus those of the steady-state response
        free_response_sdof!(cache, ω0, ξ, x0 - ρ0*cos(ϕ), v0 + ρ0*ω*sin(ϕ), t)

        @. cache.x = cache.xh + ρ0*cos(ω*t + ϕ)
        @. cache.v = cache.vh - ρ0*ω*sin(ω*t + ϕ)
        @. cache.a = cache.ah - ρ0*ω^2*cos(ω*t + ϕ)
    end
end

"""
    DuhamelMethod

Abstract type of the methods used to compute the Duhamel's integral (see `solve(prob::SdofForcedTimeProblem)` and `solve(prob::ForcedModalTimeProblem)`)
"""
abstract type DuhamelMethod end

"""
    FiltDuhamel()

Computation of the Duhamel's integral by filtering the excitation with the Z-transform of the impulse response (default)
"""
struct FiltDuhamel <: DuhamelMethod end

"""
    InterpDuhamel()

Computation of the Duhamel's integral by cubic spline interpolation of the excitation and of the impulse response, followed by a Gauss-Legendre quadrature
"""
struct InterpDuhamel <: DuhamelMethod end

"""
    ConvDuhamel()

Computation of the Duhamel's integral as the discrete convolution product of the excitation and the impulse response
"""
struct ConvDuhamel <: DuhamelMethod end

"""
    solve(prob::SdofForcedTimeProblem, alg = FiltDuhamel())

Computes the forced response of a single degree of freedom (Sdof) system due to an arbitrary external force or base motion

**Inputs**
* `prob`: Structure containing the parameters of the Sdof forced problem
* `alg::DuhamelMethod`: Method to compute the Duhamel's integral
    * `FiltDuhamel()`: Filtering using the Z-transform of the impulse response (default)
    * `InterpDuhamel()`: Interpolation + Gaussian quadrature
    * `ConvDuhamel()`: Convolution product

**Output**
* `sol`: The response of the system at the given time points
    * `u`: Displacement solution
    * `du`: Velocity solution
    * `ddu`: Acceleration solution
"""
function solve(prob::SdofForcedTimeProblem, alg::DuhamelMethod = FiltDuhamel())

    (; sdof, u0, t, F, type_exc) = prob
    (; m, ω0, ξ) = sdof
    x0, v0 = u0

    # Cache for the free response
    cache_h = (
        xh = float_similar(t),
        vh = float_similar(t),
        ah = float_similar(t),
    )

    # Cache for the particular solution
    cache_p = (
        xp = float_similar(t),
        vp = float_similar(t),
        ap = float_similar(t),
        h = float_similar(t),
        num = float_similar(t, 3),
        denom = float_similar(t, 3)
    )

    free_response_sdof!(cache_h, ω0, ξ, x0, v0, t)

    forced_response_sdof!(cache_p, F, m, ω0, ξ, t, type_exc, alg)

    x = cache_h.xh .+ cache_p.xp
    v = cache_h.vh .+ cache_p.vp
    a = cache_h.ah .+ cache_p.ap

    return SdofTimeSolution(x, v, a)
end

"""
    forced_response_sdof!(cache, F, m, ω0, ξ, t, type_exc, alg)

Compute the forced response of a single degree of freedom (Sdof) system due to an arbitrary external force or base motion

**Inputs**
* `cache`: Cache for the solution
    * `xp`: Displacement
    * `vp`: Velocity
    * `ap`: Acceleration
    * `h`: Impulse response
    * `num`: Numerator of the transfer function in z-domain
    * `denom`: Denominator of the transfer function in z-domain
* `F`: Amplitude of the force excitation [N] or base motion [m]
* `m`: Mass [kg]
* `ω0`: Natural angular frequency [rad/s]
* `ξ`: Damping ratio
* `t`: Time vector
* `type_exc::ExcitationType`: Type of excitation
    * `ExternalForce()`: External force (default)
    * `BaseMotion()`: Base motion
* `alg::DuhamelMethod`: Method to compute the Duhamel's integral
"""
function forced_response_sdof!(cache, F, m, ω0, ξ, t, type_exc::ExcitationType, alg::DuhamelMethod)
    # Impulse response (or its Z-transform)
    duhamel_kernel!(cache, alg, m, ω0, ξ, t)

    # Equivalent force (the input vector is not modified)
    Fe = equivalent_force(type_exc, F, m, ω0, ξ, t)

    # Duhamel's integral
    duhamel!(cache, alg, Fe, t)

    cache.vp .= gradient(cache.xp, t)
    cache.ap .= gradient(cache.vp, t)
end

"""
    duhamel_kernel!(cache, alg::DuhamelMethod, m, ω0, ξ, t)

Compute in place the kernel of the Duhamel's integral
* `FiltDuhamel`: coefficients `cache.num` and `cache.denom` of the Z-transform of the impulse response
* `InterpDuhamel` and `ConvDuhamel`: impulse response `cache.h` at the time points `t`
"""
function duhamel_kernel!(cache, ::FiltDuhamel, m, ω0, ξ, t)
    Δt = t[2] - t[1]
    if ω0 == 0.
        cache.num .= [0., Δt/m, 0.]
        cache.denom .= [1., -2., 1.]
    elseif ξ < 1.
        Ω0 = ω0*√(1 - ξ^2)
        α = exp(-ξ*ω0*Δt)
        β = Ω0*Δt
        # Transfer function in the z-domain
        cache.num .= [0., α*sin(β)/m/Ω0, 0.]
        cache.denom .= [1., -2*α*cos(β), α^2]
    elseif ξ == 1.
        α = exp(-ω0*Δt)
        cache.num .= [0., α*Δt/m, 0.]
        cache.denom .= [1., -2*α, α^2]
    else
        β = ω0*√(ξ^2 - 1)
        cache.num .= [0., damped_sinh(ω0, ξ, Δt)/m/β, 0.]
        cache.denom .= [1., -2*damped_cosh(ω0, ξ, Δt), exp(-2ξ*ω0*Δt)]
    end
end

function duhamel_kernel!(cache, ::Union{InterpDuhamel, ConvDuhamel}, m, ω0, ξ, t)
    if ω0 == 0.
        @. cache.h = t/m
    elseif ξ < 1.
        Ω0 = ω0*√(1 - ξ^2)
        @. cache.h = exp(-ξ*ω0*t)*sin(Ω0*t)/m/Ω0
    elseif ξ == 1.
        @. cache.h = t*exp(-ω0*t)/m
    else
        β = ω0*√(ξ^2 - 1)
        @. cache.h = damped_sinh(ω0, ξ, t)/m/β
    end
end

"""
    duhamel!(cache, alg::DuhamelMethod, Fe, t)

Compute in place the Duhamel's integral `cache.xp` of the equivalent force `Fe`, from the kernel computed by `duhamel_kernel!`
"""
duhamel!(cache, ::FiltDuhamel, Fe, t) = cache.xp .= (t[2] - t[1])*filt(cache.num, cache.denom, trapezoidal_force(Fe))

duhamel!(cache, ::InterpDuhamel, Fe, t) = cache.xp .= duhamel_integral(Fe, cache.h, t)

duhamel!(cache, ::ConvDuhamel, Fe, t) = cache.xp .= (t[2] - t[1])*conv(trapezoidal_force(Fe), cache.h)[1:length(Fe)]

# The discrete convolution is a rectangle rule, of order 1 if the force is not zero at the initial time. Dividing the first value by two leads to the trapezoidal rule, of order 2 (the last term is always zero, since h(0) = 0).
function trapezoidal_force(Fe)
    Ft = float.(Fe)
    Ft[begin] /= 2

    return Ft
end

"""
    duhamel_integral(F, h, t)

Compute the Duhamel's integral

**Inputs**
* `F`: Force excitation
* `h`: Impulse response
* `t`: Time vector

**Output**
* `x`: Solution of the Duhamel's integral
"""
function duhamel_integral(F, h, t)
    # Interpolation
    fc = CubicSpline(collect(F), t)
    hc = CubicSpline(collect(h), t)

    # Gauss-Legendre quadrature
    nodes, weights = gausslegendre(500)

    # Initialization
    x = float_similar(t)
    scaled_nodes = similar(nodes)
    scaled_weights = similar(nodes)
    for (i, ti) in enumerate(t)
        @. scaled_nodes = (nodes + 1)*ti/2
        @. scaled_weights = weights*ti/2
        x[i] = sum(fc(τ) * hc(ti - τ) * w for (τ, w) in zip(scaled_nodes, scaled_weights))
    end

    return x
end

"""
    solve(prob::SdofFRFProblem; quantity = Displacement())

Compute the FRF of a single degree of freedom (Sdof) system

**Inputs**
* `prob`: Structure containing the parameters of the Sdof FRF problem
* `quantity::ResponseQuantity`: Type of FRF to compute
    * `Displacement()`: Admittance (default)
    * `Velocity()`: Mobility
    * `Acceleration()`: Accelerance

**Output**
* `sol`: Solution of the FRF problem
    * `u`: FRF of the system
"""
function solve(prob::SdofFRFProblem; quantity::ResponseQuantity = Displacement())
    (; sdof, freq, type_exc) = prob
    (; m, ω0, ξ) = sdof
    ω = 2π*freq

    x = similar(ω, Complex{eltype(ω)})
    @. x = sdof_response(type_exc, 1, m, ω0, ξ, ω)

    @. x *= quantity_factor(quantity, ω)

    return SdofFrequencySolution(x)
end

"""
    solve(prob::SdofFrequencyProblem; quantity = Displacement())

Compute the frequency response of a single degree of freedom (Sdof) system

**Inputs**
* `prob`: Structure containing the parameters of the Sdof frequency problem
* `quantity::ResponseQuantity`: Type of response spectrum to compute
    * `Displacement()`: Displacement spectrum (default)
    * `Velocity()`: Velocity spectrum
    * `Acceleration()`: Acceleration spectrum

**Output**
* `sol`: Solution of the problem
    * `u`: Response spectrum of the system
"""
function solve(prob::SdofFrequencyProblem; quantity::ResponseQuantity = Displacement())
    (; sdof, freq, F, type_exc) = prob
    (; m, ω0, ξ) = sdof
    ω = 2π*freq

    x = similar(ω, Complex{promote_type(eltype(ω), real(eltype(F)))})
    @. x = sdof_response(type_exc, F, m, ω0, ξ, ω)

    @. x *= quantity_factor(quantity, ω)

    return SdofFrequencySolution(x)
end

"""
    sdof_response(type_exc, F, m, ω0, ξ, ω)

Complex amplitude of the steady-state displacement of a Sdof system excited at the angular frequency `ω` by a force (`ExternalForce()`) or a base motion (`BaseMotion()`) of complex amplitude `F`
"""
sdof_response(::ExternalForce, F, m, ω0, ξ, ω) = F/m/(ω0^2 - ω^2 + 2im*ξ*ω0*ω)
sdof_response(::BaseMotion, F, m, ω0, ξ, ω) = F*(ω0^2 + 2im*ξ*ω0*ω)/(ω0^2 - ω^2 + 2im*ξ*ω0*ω)

"""
    resonance_factor(type_exc, m, ω)

Factor of the secular term of the harmonic response of an undamped Sdof system excited at its natural frequency
"""
resonance_factor(::ExternalForce, m, ω) = 1/m
resonance_factor(::BaseMotion, m, ω) = ω^2

"""
    equivalent_force(type_exc, F, m, ω0, ξ, t)

Force applied to the mass of a Sdof system for an external force (`F` itself) or a base motion `F` (`k*F + c*dF/dt`)
"""
equivalent_force(::ExternalForce, F, m, ω0, ξ, t) = F

function equivalent_force(::BaseMotion, F, m, ω0, ξ, t)
    k, c = ω0^2*m, 2ξ*ω0*m
    return k*F .+ c*gradient(collect(F), t)
end

"""
    impulse_response(sdof, t)

Compute the impulse response of a single degree of freedom (Sdof) system

**Inputs**
* `sdof`: Sdof structure
* `t`: Time points at which to evaluate the response

**Output**
* `h`: Impulse response
"""
function impulse_response(sdof, t)
    (; m, ω0, ξ) = sdof

    cache = (
        xh = float_similar(t),
        vh = float_similar(t),
        ah = float_similar(t)
    )

    free_response_sdof!(cache, ω0, ξ, zero(ξ), 1/m, t)

    return cache.xh
end

"""
    SRSalg

Abstract type of the algorithms used to compute the Shock Response Spectrum (see `srs`)
"""
abstract type SRSalg end

"""
    BasicSRS()

Basic algorithm for computing the SRS: the response of each Sdof oscillator is obtained by convolution with its impulse response
"""
struct BasicSRS <: SRSalg end

"""
    RecursiveIntSRS()

Recursive integration algorithm for computing the SRS (exact Nigam-Jennings recursion)
"""
struct RecursiveIntSRS <: SRSalg end

"""
    RecursiveFiltSRS()

Recursive filtering algorithm for computing the SRS
"""
struct RecursiveFiltSRS <: SRSalg end

"""
    SmallwoodSRS()

Smallwood algorithm for computing the SRS (default)
"""
struct SmallwoodSRS <: SRSalg end

"""
    srs(base_acc::ArbitraryExc, freq, t, ξ = 0.05, alg = SmallwoodSRS();
        type_srs = (instance = :primary, amplitude = :abs))
    srs(base_acc::ArbitraryExc, freq, t, alg::SRSalg; type_srs)

Compute the Shock Response Spectrum (SRS)

**Inputs**
* `base_acc::ArbitraryExc`: Base acceleration type - see `excitation` function for details
* `freq`: Vector of frequencies [Hz]
* `t`: Time points at which to evaluate the response
* `ξ`: Damping ratio (default = 0.05)
* `alg::SRSalg`: Algorithm to compute the SRS
    * `BasicSRS()`: Basic algorithm
    * `RecursiveIntSRS()`: Recursive integration algorithm
    * `RecursiveFiltSRS()`: Recursive filtering algorithm
    * `SmallwoodSRS()`: Smallwood algorithm (default)
* `type_srs`: Type of SRS
    * `instance`: Instance of the SRS
        * `:primary`: Primary instance (default)
        * `:secondary`: Secondary instance
    * `amplitude`: Amplitude used of the computing SRS
        * `:abs`: Maximum absolute amplitude (default)
        * `:pos`: Maximum positive amplitude
        * `:neg`: Maximum negative amplitude

**Output**
* `srs`: Vector of the SRS values

*Note*
* Primary instance - response of the system during the application of the base acceleration
* Secondary instance - response of the system after the application of the base acceleration
"""
srs(base_acc::ArbitraryExc, freq, t, alg::SRSalg; type_srs = (instance = :primary, amplitude = :abs)) = srs(base_acc, freq, t, 0.05, alg; type_srs)

function srs(base_acc::ArbitraryExc, freq, t, ξ = 0.05, alg::SRSalg = SmallwoodSRS(); type_srs = (instance = :primary, amplitude = :abs))

    # Some checks
    type_instance = get(type_srs, :instance, :primary)
    type_amplitude = get(type_srs, :amplitude, :abs)

    type_instance in (:primary, :secondary) || throw(ArgumentError("type_srs.instance must be :primary or :secondary"))
    type_amplitude in (:abs, :pos, :neg) || throw(ArgumentError("type_srs.amplitude must be :abs, :pos or :neg"))

    # Inner function to compute the required amplitude
    amplitude = let
        if type_amplitude == :abs
            x ->  maximum(abs, x)
        elseif type_amplitude == :pos
            x -> maximum(x)
        else
            x -> abs(minimum(x))
        end
    end

    (; tstart, duration) = base_acc
    t_primary = tstart + duration

    pos_primary = argmin(@. abs(t - t_primary)^2)

    acc = excitation(base_acc, t)

    srs = float_similar(freq)
    x = float_similar(t)
    for (f, f0) in enumerate(freq)
        x .= srs_response(alg, f0, ξ, acc, t)

        if type_instance == :primary
            srs[f] = amplitude(x[1:pos_primary])
        else
            srs[f] = amplitude(x[pos_primary + 1:end])
        end
    end

    return srs
end

function srs_response(::BasicSRS, f0, ξ, acc, t)
    ω0 = 2π*f0
    sdof = Sdof(1., f0, ξ)

    prob = SdofForcedTimeProblem(sdof, [0., 0.], t, -acc)
    (; u, du) = solve(prob, ConvDuhamel())

    return -2ξ*ω0*du - ω0^2*u
end

function srs_response(::RecursiveIntSRS, f0, ξ, acc, t)
    # Time step
    h = t[2] - t[1]
    nt = length(t)

    if ξ ≥ 1.
        error("Damping ratio must be less than 1")
    end

    # Constants
    ω0 = 2π*f0
    Ω0 = ω0*√(1 - ξ^2)
    r = ξ/√(1 - ξ^2)

    # Pre-compute integration constants
    eh = exp(-ξ*ω0*h)
    s = sin(Ω0*h)
    c = cos(Ω0*h)

    # Exact recursive integration of z'' + 2ξω0 z' + ω0² z = -acc(t) for a piecewise linear acceleration (Nigam & Jennings, 1969)
    # [z; dz]_{k+1} = A [z; dz]_k + B [acc_k; acc_{k+1}]
    a11 = eh*(r*s + c)
    a12 = eh*s/Ω0
    a21 = -ω0*eh*s/√(1 - ξ^2)
    a22 = eh*(c - r*s)

    t1 = (2ξ^2 - 1)/(ω0^2*h)
    t2 = 2ξ/(ω0^3*h)
    b11 = eh*((t1 + ξ/ω0)*s/Ω0 + (t2 + 1/ω0^2)*c) - t2
    b12 = -eh*(t1*s/Ω0 + t2*c) - 1/ω0^2 + t2
    b21 = eh*((t1 + ξ/ω0)*(c - r*s) - (t2 + 1/ω0^2)*(Ω0*s + ξ*ω0*c)) + 1/(ω0^2*h)
    b22 = -eh*(t1*(c - r*s) - t2*(Ω0*s + ξ*ω0*c)) - 1/(ω0^2*h)

    # Absolute acceleration response
    x = float_similar(t)

    # Initial conditions - Relative displacement and velocity
    z = 0.
    dz = 0.
    x[1] = 0.
    for k in 1:nt - 1
        z, dz = a11*z + a12*dz + b11*acc[k] + b12*acc[k+1],
                a21*z + a22*dz + b21*acc[k] + b22*acc[k+1]

        x[k+1] = -2ξ*ω0*dz - ω0^2*z
    end

    return x
end

function srs_response(::RecursiveFiltSRS, f0, ξ, acc, t)
    # Time step
    h = t[2] - t[1]

    if ξ ≥ 1.
        error("Damping ratio must be less than 1")
    end

    # Constants
    ω0 = 2π*f0
    Ω0 = ω0*√(1 - ξ^2)

    # Pre-compute integration constants
    eh = exp(-ξ*ω0*h)
    eCos = eh*cos(Ω0*h)
    eSin = eh*sin(Ω0*h)

    # filter coefficients
    b = float_similar(t, 3)
    a = similar(b)

    b[1] = 2ξ*ω0*h
    b[2] = ω0*h*(ω0*(1. -2ξ^2)*eSin/Ω0 - 2ξ*eCos)
    b[3] = 0.

    a[1] = 1.
    a[2] = -2eCos
    a[3] = exp(-2ξ*ω0*h)

    return filt(b, a, acc)
end

function srs_response(::SmallwoodSRS, f0, ξ, acc, t)
    # Time step
    h = t[2] - t[1]

    if ξ ≥ 1.
        error("Damping ratio must be less than 1")
    end

    # Constants
    ω0 = 2π*f0
    Ω0 = ω0*√(1 - ξ^2)

    # Pre-compute integration constants
    eh = exp(-ξ*ω0*h)
    eCos = eh*cos(Ω0*h)
    eSin = eh*sin(Ω0*h)

    # filter coefficients
    b = float_similar(t, 3)
    a = similar(b)

    b[1] = 1 - eSin/Ω0/h
    b[2] = 2(eSin/Ω0/h - eCos)
    b[3] = exp(-2ξ*ω0*h) - eSin/Ω0/h

    a[1] = 1.
    a[2] = -2eCos
    a[3] = exp(-2ξ*ω0*h)

    return filt(b, a, acc)
end