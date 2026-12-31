"""
    frf_reconstruction(res, poles, freq; lr, ur, quantity)

Reconstruct a frequency response function (FRF) from its residues and poles.

**Inputs**
- `res::Array{Complex, 3}`: Residues corresponding to each pole
- `poles::Vector{Complex}`: Poles extracted from the FRF
- `freq`: Frequency vector
- `lr::Matrix{Complex, 2}`: Lower residuals (default: zeros)
- `ur::Matrix{Complex, 2}`: Upper residuals (default: zeros)
- `quantity::ResponseQuantity`: Response quantity of the reconstructed FRF
    - `Displacement()`: admittance (default)
    - `Velocity()`: mobility
    - `Acceleration()`: accelerance

**Output**
- `H_rec::Array{Complex, 3}`: Reconstructed FRF

**Note**

At 0 Hz, the contribution of a non-zero lower residual is infinite for the admittance and the mobility, and finite for the accelerance.
"""
function frf_reconstruction(res::Array{T, 3}, poles::Vector{T}, freq; lr = zeros(eltype(res), size(res)[2:end]), ur = zeros(eltype(res), size(res)[2:end]), quantity::ResponseQuantity = Displacement()) where {T <: Complex}

    # Initialization
    ω = 2π*freq
    Res = [res; conj.(res)]
    p = [poles; conj.(poles)]

    nf = length(freq)
    nm, ne = size(res)[2:end]
    H_rec = similar(res, nm, ne, nf)
    for (f, ωf) in enumerate(ω)
        for i in 1:nm
            for j in 1:ne
                H_rec[i, j, f] = sum(Res[:, i, j] ./ (im*ωf .- p)) + ur[i, j]
                H_rec[i, j, f] *= quantity_factor(quantity, ωf)
                H_rec[i, j, f] += lower_residual(quantity, lr[i, j], ωf)
            end
        end
    end

    return H_rec
end

"""
    lower_residual(quantity::ResponseQuantity, lr, ω)

Contribution of the lower residual `lr` to a FRF at the angular frequency `ω`, i.e. -lr/ω² for the admittance

Note: This function is not intended to be used directly
"""
lower_residual(::Displacement, lr, ω) = -inverse_residual(lr, ω^2)
lower_residual(::Velocity, lr, ω) = -1im*inverse_residual(lr, ω)
lower_residual(::Acceleration, lr, ω) = lr

# lr/x, without NaN for x = 0: the contribution of the residual is zero if lr = 0, and infinite otherwise
function inverse_residual(lr, x)
    iszero(lr) && return zero(lr)

    return iszero(x) ? oftype(lr, Inf) : lr/x
end

"""
    compute_residuals(prob, res, poles)

Compute lower and upper residuals of a frequency response function (FRF) given its residues and poles.

**Inputs**
- `prob::EMAProblem`: Structure containing FRF data and frequency vector
- `res::Array{Complex, 3}`: Residues corresponding to each pole
- `poles::Vector{Complex}`: Poles extracted from the FRF

**Outputs**
- `lr::Matrix{Complex, 2}`: Lower residuals
- `ur::Matrix{Complex, 2}`: Upper residuals

**Note**

If the variance of the FRFs is given (see the keyword `varfrf` of `EMAProblem`), each equation is divided by the standard deviation of the FRF, as in `mode_residues`.
"""
function compute_residuals(prob:: EMAProblem, res::Array{T, 3}, poles::Vector{T}) where {T <: Complex}

    # Initialization
    lines = nonzero_lines(prob.freq)
    freq_red = prob.freq[lines]
    frf_red = prob.frf[:, :, lines]

    nm, ne, nf = size(frf_red)
    ω = 2π*freq_red

    # FRF reconstruction
    H_rec = frf_reconstruction(res, poles, freq_red)

    # Residual computation
    Y = permutedims(frf_red .- H_rec, (3, 1, 2))

    # The first column is scaled, for both columns to have similar amplitudes
    R = [(-(ω[1]./ω).^2) ones(nf)]
    Comp = reshape(weighted_lstsq(R, reshape(Y, nf, :), residue_weights(prob, lines)), 2, nm, ne)

    return ω[1]^2*Comp[1, :, :], Comp[2, :, :]
end

"""
    mode2residues(ms, poles, idx_m, idx_e)

Compute the mode residues from mode shapes and poles.

**Inputs**
- `ms::Matrix{Complex, 2}`: Mode shapes matrix
- `poles::Vector{Complex}`: Poles extracted from the FRF
- `idx_m::Vector{Int}`: Indices of measurement locations
- `idx_e::Vector{Int}`: Indices of excitation locations

**Output**
- `res::Array{Complex, 3}`: Residues corresponding to each pole
- `ci::Vector{Complex}`: Scaling constants for each mode

**Note**
The mode shapes are supposed to be real and mass-normalized.
"""
@views function mode2residues(ms, poles, idx_m, idx_e)
    nm = length(idx_m)
    ne = length(idx_e)
    n_modes = length(poles)

    fn, ξn = poles2modal(poles)
    Ωn = @. 2π*fn*√(1 - ξn^2)
    ci = @. 1/(2im*Ωn)

    res = zeros(eltype(poles), n_modes, nm, ne)
    for (j, exc) in enumerate(idx_e)
        for (i, mes) in enumerate(idx_m)
            res[:, i, j] .= ci.*ms[mes, :].*ms[exc, :]
        end
    end

    return res, ci
end