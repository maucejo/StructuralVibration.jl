"""
    ResponseQuantity

Abstract type of the response quantities (displacement, velocity or acceleration) computed by the frequency-domain solvers or described by measured data
"""
abstract type ResponseQuantity end

"""
    Displacement()

Displacement response. For a transfer function, it corresponds to the admittance (receptance).
"""
struct Displacement <: ResponseQuantity end

"""
    Velocity()

Velocity response. For a transfer function, it corresponds to the mobility.
"""
struct Velocity <: ResponseQuantity end

"""
    Acceleration()

Acceleration response. For a transfer function, it corresponds to the accelerance.
"""
struct Acceleration <: ResponseQuantity end

# A response quantity behaves as a scalar in broadcasting
Base.broadcastable(q::ResponseQuantity) = Ref(q)

"""
    quantity_factor(quantity::ResponseQuantity, ω)

Factor relating the response `quantity` to the displacement at the angular frequency `ω` in the frequency domain
* `Displacement()`: 1
* `Velocity()`: iω
* `Acceleration()`: -ω²
"""
quantity_factor(::Displacement, ω) = one(ω)
quantity_factor(::Velocity, ω) = 1im*ω
quantity_factor(::Acceleration, ω) = -ω^2

"""
    psd_factor(quantity::ResponseQuantity, ω)

Factor relating the spectral density of the response `quantity` to that of the displacement at the angular frequency `ω`, i.e. |quantity_factor(quantity, ω)|²
* `Displacement()`: 1
* `Velocity()`: ω²
* `Acceleration()`: ω⁴
"""
psd_factor(::Displacement, ω) = one(ω)
psd_factor(::Velocity, ω) = ω^2
psd_factor(::Acceleration, ω) = ω^4
