abstract type OneDStructure end
abstract type WaveEquation <: OneDStructure end

"""
    Bar(L, S, E, ρ)

Structure containing the data of a homogeneous and isotropic longitudinal bar

**Constructor parameters**
* `L`: Length [m]
* `S`: Cross-section area [m²]
* `E`: Young's modulus [Pa]
* `ρ`: Mass density [kg/m³]

**Fields**
* `L`: Length [m]
* `m`: Line mass [kg/m]
* `D`: Stiffness coefficient [Pa]
"""
@show_data struct Bar{T <: Real} <: WaveEquation
    L::T
    m::T
    D::T

    Bar(L::T, S::T, E::T, ρ::T) where T = new{T}(L, ρ*S, E*S)
end

"""
    Rod(L, I, J, G, ρ)

Structure containing the data of a homogeneous and isotropic torsional bar

**Constructor parameters**
* L: Length [m]
* I: Second-moment of area [m⁴]
* J: Torsion constant [m⁴]
* G: Shear modulus [Pa]
* ρ: Mass density [kg/m³]

**Fields**
* `L`: Length [m]
* `m`: Line mass [kg/m]
* `D`: Stiffness coefficient [Pa]
"""
@show_data struct Rod{T <:Real} <: WaveEquation
    L::T
    m::T
    D::T

    Rod(L::T, I::T, J::T, G::T, ρ::T) where T = new{T}(L, ρ*I, G*J)
end

"""
    Strings(L, S, D, ρ)

Structure containing the data of a homogeneous and isotropic string

**Constructor parameters**
* `L`: Length [m]
* `S`: Cross-section area [m²]
* `D`: Tension [N]
* `ρ`: Mass density [kg/m³]

**Fields**
* `L`: Length [m]
* `m`: Linear mass density [kg/m]
* `D`: Tension [N]
"""
@show_data struct Strings{T <: Real} <: WaveEquation
    L::T
    m::T
    D::T

    Strings(L::T, S::T, D::T, ρ::T) where T = new{T}(L, ρ*S, D)
end

"""
    Beam(L, S, I, E, ρ)

Structure containing the data of a homogeneous and isotropic bending beam

**Constructor parameters**
* `L`: Length [m]
* `S`: Cross-section area [m²]
* `I`: Second moment of area [m⁴]
* `E`: Young's modulus [Pa]
* `ρ`: Density [kg/m³]

**Fields**
* `L`: Length [m]
* `M`: Linear mass density [kg/m]
* `D`: Bending stiffness [N.m²]
"""
@show_data struct Beam{T <: Real} <: OneDStructure
    L::T
    m::T
    D::T

    Beam(L::T, S::T, I::T, E::T, ρ::T) where T = new{T}(L, ρ*S, E*I)
end

"""
    wave_parameters(model::Bar, freq)
    wave_parameters(model::Rod, freq)
    wave_parameters(model::Strings, freq)
    wave_parameters(model::Beam, freq)

Computes the wave parameters of given model at a given frequency

**Inputs**
* `model`: Structure containing the bar data
* `freq`: Frequency at which the wave parameters are calculated [Hz]

**Outputs**
* `ω`: Angular frequency [rad/s]
* `c`: Wave speed [m/s]
* `k`: Wavenumber [rad/m]
* `λ`: Wavelength [m]
"""
function wave_parameters(model::WaveEquation, freq)
    # Model parameters
    (; m, D) = model

    # Angular frequency
    ω = 2π*freq

    # Wave speed
    c = sqrt(D/m)

    # Wavenumber
    k = ω/c

    # Wavelength
    λ = 2π/k

    return ω, c, k, λ
end

function wave_parameters(model::Beam, freq)
    # Model parameters
    (; m, D) = model

    # Angular frequency
    ω = 2π*freq

    # Wave number
    k = (ω^2*m/D)^(1/4)

    # Wave speed
    c = ω/k

    # Wavelength
    λ = 2π/k

    return ω, c, k, λ
end

"""
    modal_density(model::Bar)
    modal_density(model::Rod)
    modal_density(model::Strings)
    modal_density(model::Beam, freq)

Computes the modal density w.r.t frequency of a given model

**Inputs**
* `model`: Structure containing the bar data
* `freq`: Frequency at which the modal density is calculated [Hz] (only for beams)

**Output**
* `md`: Modal density [modes/Hz]
"""
function modal_density(model::WaveEquation)
    # Import length
    L = model.L

    # Wave speed
    c = wave_parameters(model, 1)[2]

    # Modal density
    md = 2L/c

    return md
end

function modal_density(model::Beam, freq)
    # Import length
    (; L, D, m) = model

    # Modal density
    ω = 2π*freq
    md = L*(m/D)^(1/4)/sqrt(ω)

    return md
end

"""
    modefreq(model::Bar, fmax, bc = :CC)
    modefreq(model::Rod, fmax, bc = :CC)
    modefreq(model::Strings, fmax, bc = :CC)
    modefreq(model::Beam, fmax, bc = :SS)

Computes the natural frequencies of a longitudinal or torsional bar up to fmax

**Inputs**
* `model`: Structure containing the bar data
* `fmax`: Maximum frequency for calculating the mode shapes [Hz]
* `bc`: Boundary conditions
    * For all OneDStructure
        * `:CC`: Clamped - Clamped
        * `:CF`: Clamped - Free
        * `:FF`: Free - Free
    * For beams
        * `:SS`: Simply Supported - Simply Supported
        * `:CS`: Clamped - Simply Supported
        * `:SF`: Simply Supported - Free

**Outputs**
* `ωn`: Natural frequencies calculated up to ωmax = 2π*fmax [Hz]
* `kn`: Vector of modal wavenumbers

**Note**

An `ArgumentError` is thrown if the boundary conditions are not available for the model.
"""
function modefreq(model::OneDStructure, fmax, bc::Symbol = default_bc(model))
    (; L, m, D) = model

    c = sqrt(D/m)
    ωmax = 2π*fmax

    # Tabulated wavenumbers, then asymptotic expression of the n-th wavenumber from n = n0
    k_tab, k_asym, n0 = wavenumbers(model, Val(bc), L)

    kn = Float64[]
    append!(kn, k_tab)
    ωn = Float64[dispersion(model, c, k) for k in kn]

    n = n0
    ki = k_asym(n)
    ωi = dispersion(model, c, ki)
    while ωi ≤ ωmax
        push!(kn, ki)
        push!(ωn, ωi)
        n += 1
        ki = k_asym(n)
        ωi = dispersion(model, c, ki)
    end

    # Tabulated roots may lie above fmax
    fidx = ωn .≤ ωmax

    return ωn[fidx], kn[fidx]
end

# Default boundary conditions
default_bc(::WaveEquation) = :CC
default_bc(::Beam) = :SS

# Dispersion relation
dispersion(::WaveEquation, c, k) = c*k
dispersion(::Beam, c, k) = c*k^2

# Error thrown for boundary conditions not available for a model
bc_error(model, bc) = ArgumentError("Boundary conditions :$bc not available for $(nameof(typeof(model)))")

"""
    wavenumbers(model, ::Val{bc}, L)

Return the modal wavenumbers of a 1D structure of length `L` with boundary conditions `bc`, as a tuple `(k_tab, k_asym, n0)`:
* `k_tab`: tabulated wavenumbers (first roots of the characteristic equation)
* `k_asym`: function giving the n-th wavenumber for `n ≥ n0`
* `n0`: index of the first wavenumber given by `k_asym`
"""
wavenumbers(::WaveEquation, ::Val{:CC}, L) = (Float64[], n -> n*π/L, 1)
wavenumbers(::WaveEquation, ::Val{:CF}, L) = (Float64[], n -> (2n - 1)π/2L, 1)
wavenumbers(::WaveEquation, ::Val{:FF}, L) = ([0.], n -> n*π/L, 1)

wavenumbers(::Beam, ::Val{:SS}, L) = (Float64[], n -> n*π/L, 1)
wavenumbers(::Beam, ::Val{:CC}, L) = ([4.7300, 7.8532, 10.9956]./L, n -> (2n + 1)π/2L, 4)
wavenumbers(::Beam, ::Val{:CS}, L) = ([3.9266, 7.0686, 10.2102]./L, n -> (4n + 1)π/4L, 4)
wavenumbers(::Beam, ::Val{:SF}, L) = ([0., 3.9266, 7.0686, 10.2102]./L, n -> (4n + 1)π/4L, 4)
wavenumbers(::Beam, ::Val{:CF}, L) = ([1.8751, 4.6941, 7.8548, 10.9955]./L, n -> (2n - 1)π/2L, 5)
wavenumbers(::Beam, ::Val{:FF}, L) = ([0., 0., 4.7300, 7.8532, 10.9956]./L, n -> (2n + 1)π/2L, 4)

wavenumbers(model::OneDStructure, ::Val{bc}, L) where bc = throw(bc_error(model, bc))

"""
    modeshape(model::Bar, kn, x, bc = :CC)
    modeshape(model::Rod, kn, x, bc = :CC)
    modeshape(model::Strings, kn, x, bc = :CC)
    modeshape(model::Beam, kn, x, bc = :SS)

Computes the mass-normalized mode shapes of a longitudinal or torsional bar

**Inputs**
* `model`: Structure containing the bar data
* `kn`: Array of modal wavenumbers
* `x`: Coordinates of calculation points of the mode shapes
* `bc`: Boundary conditions
    * For all OneDStructure
        * `:CC`: Clamped - Clamped
        * `:CF`: Clamped - Free
        * `:FF`: Free - Free
    * For beams
        * `:SS`: Simply Supported - Simply Supported
        * `:CS`: Clamped - Simply Supported
        * `:SF`: Simply Supported - Free

**Output**
* `ϕ`: Mass-normalized mode shapes

**Note**

An `ArgumentError` is thrown if the boundary conditions are not available for the model.
"""
function modeshape(model::OneDStructure, kn, x, bc::Symbol = default_bc(model))
    (; L, m) = model

    ϕ = similar(kn, length(x), length(kn))

    return fill_modeshape!(ϕ, model, Val(bc), kn, x, L, m)
end

"""
    fill_modeshape!(ϕ, model, ::Val{bc}, kn, x, L, m)

Compute in place the mass-normalized mode shapes `ϕ` of a 1D structure with boundary conditions `bc`
"""
function fill_modeshape!(ϕ, ::WaveEquation, ::Union{Val{:CC}, Val{:CF}}, kn, x, L, m)
    # Modal mass
    M = m*L/2

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = sin(xi*kn)/sqrt(M)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::WaveEquation, ::Val{:FF}, kn, x, L, m)
    # Modal mass
    n = length(kn)
    Mn = m*L.*ones(n)./2
    Mn[1] *= 2.

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = cos(xi*kn)/sqrt(Mn)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::Beam, ::Val{:SS}, kn, x, L, m)
    # Modal mass
    M = m*L/2.

    for (i, xi) in enumerate(x)
       @. ϕ[i, :] = sin(xi*kn)/sqrt(M)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::Beam, ::Union{Val{:CC}, Val{:CS}}, kn, x, L, m)
    Mn = @. m*(
            -kn*L*cos(2kn*L)
            + kn*L*cosh(2kn*L)
            + cosh(kn*L)^2*sin(2kn*L)
            + 2cos(kn*L)*sinh(kn*L)
            - 2sin(kn*L)*(cosh(kn*L) + 2kn*L*sinh(kn*L))
            - cos(kn*L)^2*sinh(2kn*L)
            )/(2kn*(cos(kn*L) - cosh(kn*L))^2*(sin(kn*L) - sinh(kn*L))^2)

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = ((cosh(xi*kn) - cos(xi*kn))/(cosh(kn*L) - cos(kn*L)) - (sinh(xi*kn) - sin(xi*kn))/(sinh(kn*L) - sin(kn*L)))/sqrt(Mn)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::Beam, ::Val{:CF}, kn, x, L, m)
    # ∫(cosh - cos - σ(sinh - sin))² dx = L at the roots of the characteristic equation
    Mn = @. m*L/(cosh(kn*L) + cos(kn*L))^2

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = ((cosh(xi*kn) - cos(xi*kn))/(cosh(kn*L) + cos(kn*L)) - (sinh(xi*kn) - sin(xi*kn))/(sinh(kn*L) + sin(kn*L)))/sqrt(Mn)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::Beam, ::Val{:SF}, kn, x, L, m)
    Mn = @. m*(
        -3/tan(kn*L)
        + 3/tanh(kn*L)
        + kn*L/sin(kn*L)^2
        - kn*L/sinh(kn*L)^2)/2kn

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = (sin(xi*kn)/sin(kn*L) + sinh(xi*kn)/sinh(kn*L))/sqrt(Mn)
    end

    # Rigid body mode: rotation about the support
    for j in findall(iszero, kn)
        @. ϕ[:, j] = x/sqrt(m*L^3/3)
    end

    return ϕ
end

function fill_modeshape!(ϕ, ::Beam, ::Val{:FF}, kn, x, L, m)
    Mn = @. m*(
            -kn*L*cos(2kn*L)
            + kn*L*cosh(2kn*L)
            + 6cosh(kn*L)*sin(kn*L)
            - 3cosh(kn*L)^2*sin(2kn*L)
            - (6cos(kn*L) + 4kn*L*sin(kn*L))*sinh(kn*L)
            + 3cos(kn*L)^2*sinh(2kn*L)
        )/(2kn*(cos(kn*L) - cosh(kn*L))^2*(sin(kn*L) - sinh(kn*L))^2)

    # Rigid body modes: translation and rotation about the center
    Mn[1] = m*L
    Mn[2] = m*L^3/12

    for (i, xi) in enumerate(x)
        @. ϕ[i, :] = ((cosh(xi*kn) + cos(xi*kn))/(cosh(kn*L) - cos(kn*L)) - (sinh(xi*kn) + sin(xi*kn))/(sinh(kn*L) - sin(kn*L)))/sqrt(Mn)
    end

    ϕ[:, 1] .= 1/sqrt(Mn[1])
    ϕ[:, 2] .= (x .- L/2)/sqrt(Mn[2])

    return ϕ
end

fill_modeshape!(ϕ, model::OneDStructure, ::Val{bc}, kn, x, L, m) where bc = throw(bc_error(model, bc))
