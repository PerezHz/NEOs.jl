"""
    Taylor1S{N, T <: Real} <: Real

Static version of `Taylor1{T}`: an immutable univariate polynomial of degree `N - 1`
with coefficients of type `T`, stored in an `NTuple`.

# Fields

- `coeffs::NTuple{N, T}`: coefficients; `coeffs[i]` multiplies the `(i-1)`-th power
    of the variable.

# Extended help

Since `Taylor1S <: Real`, `Taylor1{Taylor1S{N, T}}` uses the in-place scalar kernels of
`TaylorSeries`; the arithmetic of `Taylor1S` reproduces the floating point operations
of the corresponding `Taylor1{T}` kernels, in the same order, without heap allocations.
The series kernels of `Taylor1{Taylor1S{N, T}}` that divide by a `Taylor1S` (`div!`,
`sqrt!` and `pow!`) use the reciprocal of its constant term, so they agree with those
of `Taylor1{Taylor1{T}}` up to rounding.
"""
struct Taylor1S{N, T <: Real} <: Real
    coeffs::NTuple{N, T}
    Taylor1S{N, T}(c::NTuple{N, T}) where {N, T <: Real} = new{N, T}(c)
end

# Abbreviations
const TaylorLOV = Union{TaylorN, Taylor1S}

# Outer constructors
Taylor1S(c::Tuple{T, Vararg{T}}) where {T <: Real} = Taylor1S{length(c), T}(c)
Taylor1S{N, T}(c::Tuple) where {N, T <: Real} = Taylor1S{N, T}(NTuple{N, T}(c))
Taylor1S{N, T}(x::Taylor1S{N, T}) where {N, T <: Real} = x
Taylor1S{N, T}(x::Taylor1S{N}) where {N, T <: Real} = Taylor1S{N, T}(map(T, x.coeffs))
Taylor1S{N, T}(x::Real) where {N, T <: Real} =
    Taylor1S{N, T}(ntuple(i -> i == 1 ? T(x) : zero(T), Val(N)))

# Printing, as for a `Taylor1` in TaylorSeries.jl, with `σ` as the default variable
const _TAYLOR1S_VARNAME = Ref("σ")

"""
    set_taylor1s_varname(name::String)

Change the displayed variable of `Taylor1S` objects (default: `"σ"`); the name
cannot include spaces.
"""
function set_taylor1s_varname(name::String)
    _TAYLOR1S_VARNAME[] = string(split(strip(name))[1])
    return _TAYLOR1S_VARNAME[]
end

function TaylorSeries.pretty_print(a::Taylor1S{N, T}) where {N, T <: Real}
    z = zero(a.coeffs[1])
    var = _TAYLOR1S_VARNAME[]
    space = string(" ")
    bigO = TaylorSeries.str_bigO(var, N - 1)
    TaylorSeries._isthinzero(a) && return string(space, z, space, bigO)
    strout::String = space
    ifirst = true
    for i in 0:N-1
        monom::String = TaylorSeries.monom_string(i, var)
        @inbounds c = a.coeffs[i+1]
        TaylorSeries._isthinzero(c) && continue
        cadena = TaylorSeries.numbr2str(c, ifirst)
        strout = string(strout, cadena, monom, space)
        ifirst = false
    end
    return strout * bigO
end

# As for a `Taylor1{Taylor1{T}}`: coefficients of order ≥ 1 between parentheses
function TaylorSeries.pretty_print(a::Taylor1{Taylor1S{N, T}}) where {N, T <: Real}
    z = zero(a[0])
    var = TaylorSeries._params_Taylor1_.var_name[1]
    space = string(" ")
    bigO = TaylorSeries.str_bigO(var, TaylorSeries.order(a))
    TaylorSeries._isthinzero(a) && return string(space, z, space, bigO)
    strout::String = space
    ifirst = true
    for i in eachindex(a)
        monom::String = TaylorSeries.monom_string(i, var)
        @inbounds c = a[i]
        TaylorSeries._isthinzero(c) && continue
        cadena = TaylorSeries.numbr2str(c, ifirst)
        ccad::String = i == 0 ? cadena : ifirst ? string("(", cadena, ")") :
            string(cadena[1:2], "(", cadena[3:end], ")")
        strout = string(strout, ccad, monom, space)
        ifirst = false
    end
    return strout * bigO
end

function Base.show(io::IO, a::Taylor1S)
    TaylorSeries._show_default[end] &&
        return Base.show_default(IOContext(io, :compact => false), a)
    return print(io, TaylorSeries.pretty_print(a))
end

# Basic interface
Base.zero(::Type{Taylor1S{N, T}}) where {N, T <: Real} =
    Taylor1S{N, T}(ntuple(_ -> zero(T), Val(N)))
Base.zero(x::Taylor1S) = zero(typeof(x))
Base.one(::Type{Taylor1S{N, T}}) where {N, T <: Real} = Taylor1S{N, T}(one(T))
Base.one(x::Taylor1S) = one(typeof(x))
Base.iszero(x::Taylor1S) = all(iszero, x.coeffs)
Base.isnan(x::Taylor1S) = any(isnan, x.coeffs)
Base.isinf(x::Taylor1S) = any(isinf, x.coeffs)
Base.isfinite(x::Taylor1S) = all(isfinite, x.coeffs)
Base.float(::Type{Taylor1S{N, T}}) where {N, T <: Real} = Taylor1S{N, float(T)}
Base.float(x::Taylor1S{N, T}) where {N, T <: Real} = Taylor1S{N, float(T)}(x)
Base.isequal(x::Taylor1S, y::Taylor1S) = isequal(x.coeffs, y.coeffs)
Base.hash(x::Taylor1S, h::UInt) = hash(x.coeffs, hash(:Taylor1S, h))

Base.promote_rule(::Type{Taylor1S{N, T}}, ::Type{S}) where {N, T <: Real, S <: Real} =
    Taylor1S{N, promote_type(T, S)}
Base.promote_rule(::Type{Taylor1S{N, T}}, ::Type{Taylor1S{N, S}}) where
    {N, T <: Real, S <: Real} = Taylor1S{N, promote_type(T, S)}

# As for the coefficients of a nested Taylor1, the constant term is a scalar
TaylorSeries.constant_term(x::Taylor1S) = x.coeffs[1]

# Series interface: degree, coefficients (starting from 0) and independent variable
TaylorSeries.order(::Taylor1S{N}) where {N} = N - 1
TaylorSeries.getcoeff(x::Taylor1S, i::Int) = x.coeffs[i+1]

"""
    Taylor1S(T, Val(N))

Return the independent variable (the LOV index offset) as a `Taylor1S{N, T}`.
"""
Taylor1S(::Type{T}, ::Val{N}) where {T <: Real, N} =
    Taylor1S{N, T}(ntuple(i -> i == 2 ? one(T) : zero(T), Val(N)))

# Evaluation at `dx`, as `TaylorSeries.evaluate` for a `Taylor1` (Horner's rule)
function TaylorSeries.evaluate(x::Taylor1S{N}, dx::Number) where {N}
    @inbounds suma = x.coeffs[N] * zero(dx)
    @inbounds for k in N:-1:1
        suma = suma * dx + x.coeffs[k]
    end
    return suma
end

(x::Taylor1S)(dx::Number) = TaylorSeries.evaluate(x, dx)

# Infinity norm as in `TaylorIntegration._norminf` for a Taylor1
function LinearAlgebra.norm(x::Taylor1S{N, T}, p::Real = 2) where {N, T <: Real}
    p == Inf || return norm(x.coeffs, p)
    h = zero(T)
    for c in x.coeffs
        h = max(h, abs(c))
    end
    return h
end

# Index of the first (last) non-zero coefficient, starting from 0; -1 if there is none
function _t1s_findfirst(a::Tuple)
    for i in eachindex(a)
        iszero(a[i]) || return i - 1
    end
    return -1
end

function _t1s_findlast(a::Tuple)
    for i in reverse(eachindex(a))
        iszero(a[i]) || return i - 1
    end
    return -1
end

# Comparisons, with the semantics of `Taylor1`
Base.:(==)(x::Taylor1S, y::Taylor1S) = x.coeffs == y.coeffs
Base.:(==)(x::Taylor1S, b::Real) = (x.coeffs[1] == b) & all(iszero, Base.tail(x.coeffs))
Base.:(==)(b::Real, x::Taylor1S) = x == b
Base.:(==)(x::Taylor1S, b::AbstractFloat) =
    (x.coeffs[1] == b) & all(iszero, Base.tail(x.coeffs))
Base.:(==)(b::AbstractFloat, x::Taylor1S) = x == b

function _t1s_isless(x::Taylor1S, b::Real)
    x0 = x.coeffs[1]
    x0 != b && return isless(x0, b)
    for i in eachindex(x.coeffs)
        d = i == 1 ? x0 - b : x.coeffs[i] - zero(b)
        iszero(d) || return isless(x.coeffs[i], zero(b))
    end
    return isless(x0, b)
end

function _t1s_isless(b::Real, x::Taylor1S)
    x0 = x.coeffs[1]
    x0 != b && return isless(b, x0)
    for i in eachindex(x.coeffs)
        d = i == 1 ? b - x0 : zero(b) - x.coeffs[i]
        iszero(d) || return isless(zero(b), x.coeffs[i])
    end
    return isless(b, x0)
end

for S in (:Real, :AbstractFloat)
    @eval begin
        Base.isless(x::Taylor1S, b::$S) = _t1s_isless(x, b)
        Base.isless(b::$S, x::Taylor1S) = _t1s_isless(b, x)
        Base.:<(x::Taylor1S, b::$S) = _t1s_isless(x, b)
        Base.:<(b::$S, x::Taylor1S) = _t1s_isless(b, x)
    end
end

Base.isless(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real} = isless(x - y, zero(T))
Base.isless(x::Taylor1S{N, T}, y::Taylor1S{N, S}) where {N, T <: Real, S <: Real} =
    isless(promote(x, y)...)
Base.:<(x::Taylor1S{N}, y::Taylor1S{N}) where {N} = isless(x, y)

# Arithmetic. Each method reproduces the floating point operations, in the same
# order, of the analogous in-place `TaylorSeries` kernel for `Taylor1{T}`
Base.:+(x::Taylor1S) = x
Base.:-(x::Taylor1S) = Taylor1S(map(-, x.coeffs))
Base.:+(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real} =
    Taylor1S(map(+, x.coeffs, y.coeffs))
Base.:-(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real} =
    Taylor1S(map(-, x.coeffs, y.coeffs))
Base.:*(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real} = _t1s_mul(x, y)

# Different coefficient types; same types dispatch to the methods above
for f in (:+, :-, :*, :/)
    @eval Base.$f(x::Taylor1S{N, T}, y::Taylor1S{N, S}) where {N, T <: Real, S <: Real} =
        $f(promote(x, y)...)
end

# A scalar only modifies the constant term; the zero added to the other
# coefficients mimics `add!` and `subst!`
Base.:+(x::Taylor1S{N}, b::Real) where {N} =
    Taylor1S(ntuple(i -> x.coeffs[i] + (i == 1 ? b : zero(b)), Val(N)))
Base.:+(b::Real, x::Taylor1S{N}) where {N} =
    Taylor1S(ntuple(i -> (i == 1 ? b : zero(b)) + x.coeffs[i], Val(N)))
Base.:-(x::Taylor1S{N}, b::Real) where {N} =
    Taylor1S(ntuple(i -> x.coeffs[i] - (i == 1 ? b : zero(b)), Val(N)))
Base.:-(b::Real, x::Taylor1S{N}) where {N} =
    Taylor1S(ntuple(i -> (i == 1 ? b : zero(b)) - x.coeffs[i], Val(N)))
Base.:*(x::Taylor1S, b::Real) = Taylor1S(map(c -> c * b, x.coeffs))
Base.:*(b::Real, x::Taylor1S) = Taylor1S(map(c -> c * b, x.coeffs))
Base.:/(x::Taylor1S, b::Real) = Taylor1S(map(c -> c / b, x.coeffs))

# Product: each coefficient is accumulated from zero (`mul!`)
@generated function _t1s_mul(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real}
    exs = Expr[]
    for j in 1:N
        ex = :(zero($T))
        for l in 1:j
            ex = :($ex + x.coeffs[$l] * y.coeffs[$(j - l + 1)])
        end
        push!(exs, ex)
    end
    return :(@inbounds Taylor1S{$N, $T}(($(exs...),)))
end

# Square (`sqr!`)
@generated function _t1s_sqr(x::Taylor1S{N, T}) where {N, T <: Real}
    exs = Expr[:(x.coeffs[1]^2)]
    for k in 1:N-1
        kodd = k % 2
        kend = (k - 2 + kodd) >> 1
        ex = :(zero($T))
        for i in 0:kend
            ex = :($ex + x.coeffs[$(i + 1)] * x.coeffs[$(k - i + 1)])
        end
        ex = :(2 * $ex)
        if kodd == 0
            ex = :($ex + x.coeffs[$((k >> 1) + 1)]^2)
        end
        push!(exs, ex)
    end
    return :(@inbounds Taylor1S{$N, $T}(($(exs...),)))
end

# Division (`div!`)
function Base.:/(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real}
    iszero(x) && !iszero(y) && return zero(x)
    iszero(y.coeffs[1]) && return _t1s_divfact(x, y)
    return _t1s_div(x, y)
end

# Division with a non-zero constant term in the denominator
@generated function _t1s_div(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real}
    q = Symbol[]
    for j in 1:N
        push!(q, Symbol(:q, j))
    end
    body = Expr[:($(q[1]) = x.coeffs[1] / y.coeffs[1])]
    for j in 2:N
        acc = :($(q[1]) * y.coeffs[$j])
        for i in 2:j-1
            acc = :($acc + $(q[i]) * y.coeffs[$(j - i + 1)])
        end
        push!(body, :($(q[j]) = (x.coeffs[$j] - $acc) / y.coeffs[1]))
    end
    return quote
        @inbounds begin
            $(body...)
        end
        return Taylor1S{$N, $T}(($(q...),))
    end
end

# Division with factorization of the leading zeros
function _t1s_divfact(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real}
    a, b, c = x.coeffs, y.coeffs, zero(x).coeffs
    n = N - 1
    anz, bnz = _t1s_findfirst(a), _t1s_findfirst(b)
    ordfact = min(anz ≥ 0 ? anz : n, bnz ≥ 0 ? bnz : n)
    @inbounds for k in 0:n
        if k == 0
            c = Base.setindex(c, a[ordfact+1] / b[ordfact+1], 1)
            continue
        end
        imin = max(0, k + ordfact - n)
        acc = c[imin+1] * b[k+ordfact-imin+1]
        for i in imin+1:k-1
            acc += c[i+1] * b[k+ordfact-i+1]
        end
        acc = k + ordfact ≤ n ? a[k+ordfact+1] - acc : -acc
        c = Base.setindex(c, acc / b[ordfact+1], k+1)
    end
    return Taylor1S{N, T}(c)
end

# Scalar over Taylor1S (`div!` with a scalar numerator)
function Base.:/(b::Real, y::Taylor1S)
    iszero(b) && !iszero(y) && return zero(_t1s_rdiv(b, y))
    return _t1s_rdiv(b, y)
end

@generated function _t1s_rdiv(b::Real, y::Taylor1S{N, T}) where {N, T <: Real}
    q = Symbol[]
    for j in 1:N
        push!(q, Symbol(:q, j))
    end
    body = Expr[:($(q[1]) = b / y.coeffs[1])]
    for j in 2:N
        acc = :($(q[1]) * y.coeffs[$j])
        for i in 2:j-1
            acc = :($acc + $(q[i]) * y.coeffs[$(j - i + 1)])
        end
        push!(body, :($(q[j]) = -$acc / y.coeffs[1]))
    end
    return quote
        @inbounds begin
            $(body...)
        end
        return Taylor1S(($(q...),))
    end
end

Base.inv(x::Taylor1S{N, T}) where {N, T <: Real} = one(T) / x

# Division with a non-zero constant term in the denominator, as `_t1s_div` but with
# one division (the reciprocal of the constant term) instead of N; used by the series
# kernels below
@generated function _t1s_div_lead(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where
        {N, T <: Real}
    q = Symbol[]
    for j in 1:N
        push!(q, Symbol(:q, j))
    end
    body = Expr[:(ρ = inv(y.coeffs[1])), :($(q[1]) = x.coeffs[1] * ρ)]
    for j in 2:N
        acc = :($(q[1]) * y.coeffs[$j])
        for i in 2:j-1
            acc = :($acc + $(q[i]) * y.coeffs[$(j - i + 1)])
        end
        push!(body, :($(q[j]) = (x.coeffs[$j] - $acc) * ρ))
    end
    return quote
        @inbounds begin
            $(body...)
        end
        return Taylor1S{$N, $T}(($(q...),))
    end
end

_t1s_quotient(x::Taylor1S{N, T}, y::Taylor1S{N, T}) where {N, T <: Real} =
    iszero(y.coeffs[1]) ? x / y : _t1s_div_lead(x, y)

# Square root (`sqrt!` with first non-zero coefficient `2k0`)
function _t1s_sqrt(x::Taylor1S{N, T}, k0::Int) where {N, T <: Real}
    a, c = x.coeffs, zero(x).coeffs
    n = N - 1
    @inbounds for k in k0:n
        if k == k0
            c = Base.setindex(c, sqrt(a[2*k0+1]), k+1)
            continue
        end
        kodd = (k - k0) % 2
        kend = (k - k0 - 2 + kodd) >> 1
        imax = min(k0 + kend, n)
        imin = max(k0 + 1, k + k0 - n)
        acc = zero(T)
        if k + k0 ≤ n
            acc = a[k+k0+1]
        end
        if kodd == 0
            acc -= (c[kend+k0+2])^2
        end
        imin ≤ imax && (acc -= 2 * c[imin+1] * c[k+k0-imin+1])
        for i in imin+1:imax
            acc -= 2 * c[i+1] * c[k+k0-i+1]
        end
        c = Base.setindex(c, acc / (2*c[k0+1]), k+1)
    end
    return Taylor1S{N, T}(c)
end

# As `sqrt!` for a nested Taylor1 (first non-zero coefficient detected)
function Base.sqrt(x::Taylor1S)
    l0 = _t1s_findfirst(x.coeffs)
    l0 < 0 && return zero(x)
    isodd(l0) && throw(DomainError(x,
        """First non-vanishing Taylor1S coefficient must correspond
        to an **even power** in order to expand `sqrt` around 0."""))
    return _t1s_sqrt(x, l0 >> 1)
end

# Powers, as `^` and `pow!` for a Taylor1
function Base.:^(x::Taylor1S, n::Integer)
    n == 0 && return one(x)
    n == 1 && return x
    n == 2 && return _t1s_sqr(x)
    return x^float(n)
end

Base.:^(x::Taylor1S, r::Rational) = x^float(r)
Base.:^(x::Taylor1S, r::Real) = _t1s_pow(x, r)
Base.:^(::Taylor1S, ::Taylor1S) = throw(ArgumentError("Taylor1S exponents are not supported"))

function _t1s_pow(x::Taylor1S{N, T}, r::Real) where {N, T <: Real}
    (r == 0) && return one(x)
    (r == 1) && return x
    (r == 2) && return _t1s_sqr(x)
    (r == 0.5) && return _t1s_sqrt(x, 0)
    a, c = x.coeffs, zero(x).coeffs
    order_a = N - 1
    l0 = _t1s_findfirst(a)
    l0 < 0 && return Taylor1S{N, T}(c)
    !isinteger(r*l0) && throw(DomainError(x,
        """The 0-th order Taylor1S coefficient must be non-zero
        to raise the Taylor1S to a non-integer exponent."""))
    lnull = trunc(Int, r*l0)
    lastnz = isinteger(r) && r > 0 ? _t1s_findlast(a) : order_a
    @inbounds a_l0 = a[l0+1]
    @inbounds for k in 0:order_a
        kprime = k - lnull
        (kprime < 0 || lnull > order_a) && continue
        isinteger(r) && r > 0 && (k > r*lastnz) && continue
        if k == lnull
            c = Base.setindex(c, a_l0^float(r), k+1)
            continue
        end
        acc = zero(T)
        if l0 + kprime ≤ order_a
            acc = r * kprime * c[lnull+1] * a[l0+kprime+1]
        end
        ilo = max(1, l0 + kprime - order_a)
        ihi = min(k - lnull - 1, order_a - lnull)
        for i in ilo:ihi
            aaux = r*(kprime-i) - i
            acc += aaux * c[i+lnull+1] * a[l0+kprime-i+1]
        end
        c = Base.setindex(c, acc / (kprime * a_l0), k+1)
    end
    return Taylor1S{N, T}(c)
end

function Base.abs(x::Taylor1S)
    x0 = x.coeffs[1]
    x0 > 0 && return x
    x0 < 0 && return -x
    throw(DomainError(x,
        """The 0th order Taylor1S coefficient must be non-zero
        (abs(x) is not differentiable at x=0)."""))
end

# Elementary functions. Each method reproduces the floating point operations, in the
# same order, of the analogous out-of-place `TaylorSeries` function for `Taylor1{T}`

# Constant Taylor1S coefficients
_t1s_constant(x0::T, ::Val{N}) where {T, N} = ntuple(i -> i == 1 ? x0 : zero(x0), Val(N))

# k-th coefficient (k ≥ 1) of the square of `a`, as in `sqr!`
@inline function _t1s_sqrcoeff(a::Tuple{T, Vararg{T}}, k::Int) where {T}
    kodd = k % 2
    kend = (k - 2 + kodd) >> 1
    acc = zero(T)
    @inbounds for i in 0:kend
        acc += a[i+1] * a[k-i+1]
    end
    acc = 2 * acc
    if kodd == 0
        @inbounds acc += a[(k >> 1)+1]^2
    end
    return acc
end

# k-th coefficient (k ≥ 1) of the square root `c` of a series whose k-th coefficient
# is `ak`, as in `sqrt!` (with a non-zero constant term)
@inline function _t1s_sqrtcoeff(c::NTuple{N, T}, ak::T, k::Int) where {N, T}
    n = N - 1
    kodd = k % 2
    kend = (k - 2 + kodd) >> 1
    imax = min(kend, n)
    imin = max(1, k - n)
    acc = ak
    if kodd == 0
        @inbounds acc -= (c[kend+2])^2
    end
    @inbounds imin ≤ imax && (acc -= 2 * c[imin+1] * c[k-imin+1])
    @inbounds for i in imin+1:imax
        acc -= 2 * c[i+1] * c[k-i+1]
    end
    @inbounds return acc / (2*c[1])
end

# Sine and cosine (`sincos!`)
function Base.sincos(x::Taylor1S{N, T}) where {N, T <: Real}
    s0, c0 = sincos(x.coeffs[1])
    S = typeof(s0)
    a = map(S, x.coeffs)
    s, c = _t1s_constant(s0, Val(N)), _t1s_constant(c0, Val(N))
    @inbounds for k in 1:N-1
        s_acc, c_acc = zero(S), zero(S)
        for i in 1:k
            y = i * a[i+1]
            s_acc += y * c[k-i+1]
            c_acc -= y * s[k-i+1]
        end
        s = Base.setindex(s, s_acc / k, k+1)
        c = Base.setindex(c, c_acc / k, k+1)
    end
    return Taylor1S{N, S}(s), Taylor1S{N, S}(c)
end

Base.sin(x::Taylor1S) = sincos(x)[1]
Base.cos(x::Taylor1S) = sincos(x)[2]

# Hyperbolic sine and cosine (`sinhcosh!`)
function _t1s_sinhcosh(x::Taylor1S{N, T}) where {N, T <: Real}
    s0, c0 = sinh(x.coeffs[1]), cosh(x.coeffs[1])
    S = typeof(s0)
    a = map(S, x.coeffs)
    s, c = _t1s_constant(s0, Val(N)), _t1s_constant(c0, Val(N))
    @inbounds for k in 1:N-1
        s_acc, c_acc = zero(S), zero(S)
        for i in 1:k
            y = i * a[i+1]
            s_acc += y * c[k-i+1]
            c_acc += y * s[k-i+1]
        end
        s = Base.setindex(s, s_acc / k, k+1)
        c = Base.setindex(c, c_acc / k, k+1)
    end
    return Taylor1S{N, S}(s), Taylor1S{N, S}(c)
end

Base.sinh(x::Taylor1S) = _t1s_sinhcosh(x)[1]
Base.cosh(x::Taylor1S) = _t1s_sinhcosh(x)[2]

# Tangent (`tan!`) and hyperbolic tangent (`tanh!`)
for f in (:tan, :tanh)
    @eval function Base.$f(x::Taylor1S{N, T}) where {N, T <: Real}
        aux = $f(x.coeffs[1])
        S = typeof(aux)
        a = map(S, x.coeffs)
        c, c2 = _t1s_constant(aux, Val(N)), _t1s_constant(aux^2, Val(N))
        @inbounds for k in 1:N-1
            acc = zero(S)
            for i in 1:k
                acc += (k-i+1) * a[k-i+2] * c2[i]
            end
            ck = $(f == :tan ? :(acc / k + a[k+1]) : :(a[k+1] - acc / k))
            c = Base.setindex(c, ck, k+1)
            c2 = Base.setindex(c2, _t1s_sqrcoeff(c, k), k+1)
        end
        return Taylor1S{N, S}(c)
    end
end

# Inverse cosine (`acos!`)
function Base.acos(x::Taylor1S{N, T}) where {N, T <: Real}
    a0 = x.coeffs[1]
    a0^2 == one(a0) && throw(DomainError(x,
        """Series expansion of acos(x) diverges at x = ±1."""))
    aux = acos(a0)
    S = typeof(aux)
    a = map(S, x.coeffs)
    c, r = _t1s_constant(aux, Val(N)), _t1s_constant(sqrt(1 - a[1]^2), Val(N))
    @inbounds for k in 1:N-1
        ck = zero(S)
        for i in 1:k-1
            ck += (k-i) * r[i+1] * c[k-i+1]
        end
        # k-th coefficient of the auxiliary series r = sqrt(1 - a^2)
        rk = -_t1s_sqrcoeff(a, k)
        r = Base.setindex(r, _t1s_sqrtcoeff(r, rk, k), k+1)
        c = Base.setindex(c, -(a[k+1] + ck/k) / r[1], k+1)
    end
    return Taylor1S{N, S}(c)
end

# Inverse tangent (`atan!`) and inverse hyperbolic tangent (`atanh!`)
for (f, opr, opc) in ((:atan, :+, :-), (:atanh, :-, :+))
    @eval function Base.$f(x::Taylor1S{N, T}) where {N, T <: Real}
        a0 = x.coeffs[1]
        aux = $f(a0)
        S = typeof(aux)
        a = map(S, x.coeffs)
        c = _t1s_constant(aux, Val(N))
        r = _t1s_constant($opr(1, a[1]^2), Val(N))
        iszero(r[1]) && throw(DomainError(x,
            $("Series expansion of $f(x) diverges at x = " *
              (f == :atan ? "±im." : "±1."))))
        @inbounds for k in 1:N-1
            acc = zero(S)
            for i in 1:k-1
                acc += (k-i) * r[i+1] * c[k-i+1]
            end
            r = Base.setindex(r, _t1s_sqrcoeff(a, k), k+1)
            c = Base.setindex(c, $opc(a[k+1], acc/k) / r[1], k+1)
        end
        return Taylor1S{N, S}(c)
    end
end

# Expand around the larger component, keeping the quadrant of the nominal angle.
function Base.atan(y::Taylor1S{N, T}, x::Taylor1S{N, T}) where {N, T <: Real}
    a = swapaxes(x, y) ? -atan(x / y) : atan(y / x)
    return Taylor1S(Base.setindex(a.coeffs, atan(cte(y), cte(x)), 1))
end

# Half-angle identity for the hyperbolic eccentric anomaly.
Base.asinh(x::Taylor1S) = 2 * atanh(x / (1 + sqrt(1 + x^2)))

# Reduction of the constant term to [0, 2π) (`mod2pi`)
Base.mod2pi(x::Taylor1S{N, T}) where {N, T <: Real} =
    Taylor1S{N, T}(Base.setindex(x.coeffs, mod2pi(x.coeffs[1]), 1))

# Conversions between radians and degrees; the generic `Real` methods of Base
# call `float`, which returns a `Taylor1S`
Base.deg2rad(x::Taylor1S{N, T}) where {N, T <: AbstractFloat} = x * (convert(T, pi) / 180)
Base.deg2rad(x::Taylor1S{N, T}) where {N, T <: Real} = x * (convert(float(T), pi) / 180)
Base.rad2deg(x::Taylor1S{N, T}) where {N, T <: AbstractFloat} = x * (180 / convert(T, pi))
Base.rad2deg(x::Taylor1S{N, T}) where {N, T <: Real} = x * (180 / convert(float(T), pi))

# Series kernels of `Taylor1{Taylor1S{N, T}}`: the recursions of the `Taylor1{T}`
# kernels of TaylorSeries (of `Taylor1{Taylor1{T}}` for `pow!`), with the division by
# the leading Taylor1S done by `_t1s_quotient`, so they agree with the nested Taylor1
# kernels up to rounding

# Power (`pow!`)
function TaylorSeries.pow!(c::Taylor1{Taylor1S{N, T}}, a::Taylor1{Taylor1S{N, T}},
        aux::Taylor1{Taylor1S{N, T}}, r::S, k::Int) where {N, T <: Real, S <: Real}
    (r == 0) && return TaylorSeries.one!(c, a, k)
    (r == 1) && return TaylorSeries.identity!(c, a, k)
    (r == 2) && return TaylorSeries.sqr!(c, a, constant_term(aux), k)
    (r == 0.5) && return TaylorSeries.sqrt!(c, a, aux, k)
    c_coeffs, a_coeffs = c.coeffs, a.coeffs
    @inbounds c_coeffs[k+1] = zero(c_coeffs[k+1])
    l0 = findfirst(a)
    l0 < 0 && return nothing
    !isinteger(r*l0) && throw(DomainError(a,
        """The 0-th order Taylor1 coefficient must be non-zero
        to raise the Taylor1 polynomial to a non-integer exponent."""))
    lnull = trunc(Int, r*l0)
    kprime = k - lnull
    order_a = TaylorSeries.order(a)
    (kprime < 0 || lnull > order_a) && return nothing
    lastnz = isinteger(r) && r > 0 ? findlast(a) : order_a
    isinteger(r) && r > 0 && (k > r*lastnz) && return nothing
    @inbounds a_l0 = a_coeffs[l0+1]
    if k == lnull
        @inbounds c_coeffs[k+1] = a_l0^float(r)
        return nothing
    end
    ilo = max(0, l0 + kprime - order_a)
    ihi = min(k - lnull - 1, order_a - lnull)
    acc = zero(a_l0)
    @inbounds for i in ilo:ihi
        rr = r*(kprime-i) - i
        acc += (c_coeffs[i+lnull+1] * a_coeffs[l0+kprime-i+1]) * rr
    end
    @inbounds c_coeffs[k+1] = _t1s_quotient(acc, a_l0) * inv(kprime)
    return nothing
end

# Out-of-place power with the recursion of `pow!` above, so the non-parsed dynamical
# models (`parse_eqs = false`) reproduce the parsed ones
function Base.:^(a::Taylor1{Taylor1S{N, T}}, r::S) where
        {N, T <: Real, S <: AbstractFloat}
    if iszero(r) || r == 1 || r == 2 || r == 0.5 || findfirst(a) != 0
        return invoke(^, Tuple{Taylor1, Real}, a, r)
    end
    c, aux = zero(a), zero(a)
    for k in eachindex(c)
        TaylorSeries.pow!(c, a, aux, r, k)
    end
    return c
end

# Division (`div!`)
function TaylorSeries.div!(c::Taylor1{Taylor1S{N, T}}, a::Taylor1{Taylor1S{N, T}},
        b::Taylor1{Taylor1S{N, T}}, k::Int) where {N, T <: Real}
    c_coeffs, a_coeffs, b_coeffs = c.coeffs, a.coeffs, b.coeffs
    @inbounds c_coeffs[k+1] = zero(c_coeffs[k+1])
    TS._isthinzero(a) && !TS._isthinzero(b) && return nothing
    ordfact = TS._orderfactorizedterm(a, b)
    if k == 0
        @inbounds c_coeffs[1] = a_coeffs[ordfact+1] / b_coeffs[ordfact+1]
        return nothing
    end
    b_order = TaylorSeries.order(b)
    imin = max(0, k + ordfact - b_order)
    @inbounds acc = c_coeffs[imin+1] * b_coeffs[k+ordfact-imin+1]
    @inbounds for i in imin+1:k-1
        acc += c_coeffs[i+1] * b_coeffs[k+ordfact-i+1]
    end
    @inbounds acc = k + ordfact ≤ b_order ? a_coeffs[k+ordfact+1] - acc : -acc
    @inbounds c_coeffs[k+1] = _t1s_quotient(acc, b_coeffs[ordfact+1])
    return nothing
end

# Division with a scalar numerator
function TaylorSeries.div!(c::Taylor1{Taylor1S{N, T}}, a::Real,
        b::Taylor1{Taylor1S{N, T}}, k::Int) where {N, T <: Real}
    c_coeffs, b_coeffs = c.coeffs, b.coeffs
    @inbounds c_coeffs[k+1] = zero(c_coeffs[k+1])
    TS._isthinzero(a) && !TS._isthinzero(b) && return nothing
    if k == 0
        @inbounds c_coeffs[1] = a / b_coeffs[1]
        return nothing
    end
    @inbounds acc = c_coeffs[1] * b_coeffs[k+1]
    @inbounds for i in 1:k-1
        acc += c_coeffs[i+1] * b_coeffs[k-i+1]
    end
    @inbounds c_coeffs[k+1] = _t1s_quotient(-acc, b_coeffs[1])
    return nothing
end

# Square root (`sqrt!`) with first non-zero coefficient `2k0`
function TaylorSeries.sqrt!(c::Taylor1{Taylor1S{N, T}}, a::Taylor1{Taylor1S{N, T}},
        ::Taylor1{Taylor1S{N, T}}, k::Int, k0::Int = 0) where {N, T <: Real}
    k < k0 && return nothing
    c_coeffs, a_coeffs = c.coeffs, a.coeffs
    if k == k0
        @inbounds c_coeffs[k+1] = sqrt(a_coeffs[2*k0+1])
        return nothing
    end
    order_a = TaylorSeries.order(a)
    kodd = (k - k0) % 2
    kend = (k - k0 - 2 + kodd) >> 1
    imax = min(k0 + kend, order_a)
    imin = max(k0 + 1, k + k0 - order_a)
    @inbounds acc = k + k0 ≤ order_a ? a_coeffs[k+k0+1] : zero(c_coeffs[k+1])
    if kodd == 0
        @inbounds acc -= (c_coeffs[kend+k0+2])^2
    end
    @inbounds imin ≤ imax && (acc -= 2 * c_coeffs[imin+1] * c_coeffs[k+k0-imin+1])
    @inbounds for i in imin+1:imax
        acc -= 2 * c_coeffs[i+1] * c_coeffs[k+k0-i+1]
    end
    @inbounds c_coeffs[k+1] = _t1s_quotient(acc, 2 * c_coeffs[k0+1])
    return nothing
end

# Earth's orientation matrix (only the constant Taylor1S terms are non-zero)
for (t2c, c2t, idx) in (
        (:t2c_jpl_de430!, :c2t_jpl_de430!, 12),
        (:t2c_jpl_de440!, :c2t_jpl_de440!, 5)
    )
    @eval function PE.$t2c(
            M::Array{Taylor1{Taylor1S{N, T}}, 3}, ea::Int, dsj2k::Taylor1{T},
            ::Taylor1{Taylor1S{N, T}}, rotatBuf::RetAlloc{Taylor1{T}}
        ) where {N, T <: Real}
        PE.$c2t(dsj2k, rotatBuf)
        for j in axes(M, 2)
            for i in axes(M, 1)
                for ord in eachindex(M[i, j, ea])
                    M[i, j, ea][ord] = Taylor1S{N, T}(rotatBuf.v2[$idx][j, i][ord])
                end
            end
        end
        return M
    end
end

# Evaluation of a dense `TaylorSolution` at a `Taylor1S` time, which is not covered
# by `TaylorIntegration.TaylorSolutionCallingArgs`
function (sol::TaylorSolution{T, T, 1})(::Val{false}, t::Taylor1S{N, T}) where {N, T <: Real}
    ind::Int, δt::Taylor1S{N, T} = TaylorIntegration.timeindex(sol, t)
    isempty(sol.p) && return sol.x[ind] + zero(δt)
    return (sol.p[ind])(δt)::Taylor1S{N, T}
end

function (sol::TaylorSolution{T, T, 2})(::Val{false}, t::Taylor1S{N, T}) where {N, T <: Real}
    ind::Int, δt::Taylor1S{N, T} = TaylorIntegration.timeindex(sol, t)
    isempty(sol.p) && return view(sol.x, ind, :) .+ zero(δt)
    return view(sol.p, ind, :)(δt)::Vector{Taylor1S{N, T}}
end
