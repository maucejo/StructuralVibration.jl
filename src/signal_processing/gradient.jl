"""
    gradient(f::Vector{Real}, t; method = CubicSpline)
    gradient(f::Matrix{Real}, t; method = CubicSpline, dims = 1)

Compute the gradient of a function `f` at points `t`.

**Inputs**
* `f`: Function values
* `t`: Points at which to evaluate the gradient
* `method`: Interpolation method, given as the constructor `method(f, t)` of an interpolation of DataInterpolations.jl
    - `CubicSpline`: Cubic spline interpolation (default)
    - `LinearInterpolation`: Linear interpolation
    - Any other interpolation of DataInterpolations.jl (e.g. `QuadraticSpline`, `AkimaInterpolation`)
* `dims`: Dimension along which to compute the gradient
    * `1`: Rows (default)
    * `2`: Columns

**Output**
* `df`: Gradient of the vector `f` at points `t`

**Note**

The interpolation constructors are not exported by StructuralVibration.jl. To use another method than the default one, load it from DataInterpolations.jl, e.g. `using DataInterpolations: LinearInterpolation`.
"""
function gradient(f::Vector{T}, t; method = CubicSpline) where {T <: Real}
    itp = method(f, t)

    return DataInterpolations.derivative.(Ref(itp), t)
end

function gradient(f::Matrix{T}, t; method = CubicSpline, dims = 1) where {T <: Real}
    nx, nt = size(f)
    df = zeros(nx, nt)

    if dims == 1
        for i in 1:nx
            df[i, :] = gradient(f[i, :], t, method = method)
        end
    else
        for i in 1:nt
            df[:, i] = gradient(f[:, i], t, method = method)
        end
    end

    return df
end

"""
    curvature(x, y, p; method = CubicSpline)

Compute the curvature of a parametric curve `(x(t), y(t))` at points `t`.

**Inputs**
- `x`: x-coordinates of the curve
- `y`: y-coordinates of the curve
- `p`: Points at which to evaluate the curvature
- `method`: Interpolation method, given as the constructor of an interpolation of DataInterpolations.jl (see `gradient`)
    - `CubicSpline`: Cubic spline interpolation (default)
    - `LinearInterpolation`: Linear interpolation

**Output**
- `curvature`: Curvature of the curve at points `p`
"""
function curvature(x::Vector{T}, y::Vector{T}, p; method = CubicSpline) where {T <: Real}
    dx = gradient(x, p, method = method)
    ddx = gradient(dx, p, method = method)

    dy = gradient(y, p, method = method)
    ddy = gradient(dy, p, method = method)

    return (dx.*ddy - dy.*ddx)./(dx.^2 + dy.^2).^(3/2)
end