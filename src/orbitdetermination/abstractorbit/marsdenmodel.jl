"""
    MarsdenModel{T <: Real}

Marsden et al. (1973) nongravitational accelerations model of an orbit.

# Fields

- `coeffs::NTuple{3, T}`: Yarkovsky effect (A2), solar radiation pressure (A1) and
    normal component (A3) coefficients [au/day²]; non-fitted coefficients take these
    values, while fitted ones start from them.
- `radial::NTuple{5, T}`: radial function constants (see [`Parameters`](@ref)).
- `fitted::NTuple{3, Bool}`: whether each coefficient has been fitted, either in the
    orbit or in any orbit it was computed from.
"""
@auto_hash_equals struct MarsdenModel{T <: Real}
    coeffs::NTuple{3, T}
    radial::NTuple{5, T}
    fitted::NTuple{3, Bool}
end

# Whether each nongravitational coefficient is in `variables`
fittedcoeffs(variables::AbstractVector{Int}) = ntuple(i -> (i + 6) in variables, Val(3))

# Model of an orbit, fitting `variables`, computed from scratch
MarsdenModel(params::Parameters{T}, variables::AbstractVector{Int}) where {T <: Real} =
    MarsdenModel{T}(params.marsden_coeffs, params.marsden_radial, fittedcoeffs(variables))

zero(::Type{MarsdenModel{T}}) where {T <: Real} = MarsdenModel{T}(
    ntuple(_ -> zero(T), Val(3)), ntuple(_ -> zero(T), Val(5)), (false, false, false))
