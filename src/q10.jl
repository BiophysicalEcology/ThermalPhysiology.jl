# ── Q10 temperature-correction models ─────────────────────────────────────────
#
# Q10^((T - T_ref)/10 K): a fixed factor per 10 K.

_q10_param(x::Real) = x > 0 ? float(x) :
    throw(ArgumentError("Q10 must be positive (got $x)."))
_q10_param(x::Unitful.Quantity) = throw(ArgumentError("Q10 is a ratio and takes no units (got $x)."))

_per_kelvin_param(x::Unitful.Quantity) = float(ustrip(u"K^-1", x)) * u"K^-1"
_per_kelvin_param(x::Real) = throw(ArgumentError(
    "inactivation slopes must carry units, e.g. `0.3u\"K^-1\"` (got bare value $x)."
))

_q10_factor(Q10, T_ref, T) = Q10^((_to_kelvin(T) - T_ref) / 10.0u"K")

# ── Q10Model ─────────────────────────────────────────────────────────────────

"""
    Q10Model(; Q10, T_ref)

Temperature correction with a constant ``Q_{10}``, the van 't Hoff temperature
coefficient (the factor by which a rate changes over 10 K, typically 2–3), equal
to 1 at `T_ref`:

    temperature_correction(m, T) = Q10^((T - T_ref) / 10 K)

`T_ref` is a Unitful temperature; `Q10` a positive number. No defaults. Example:

    Q10Model(Q10=2.0, T_ref=25.0u"°C")
"""
struct Q10Model{Q<:Real,K<:Unitful.Temperature} <: AbstractQ10Model
    Q10::Q
    T_ref::K
end

temperature_correction(m::Q10Model, T) = _q10_factor(m.Q10, m.T_ref, T)
(m::Q10Model)(T) = temperature_correction(m, T)

Q10Model(; Q10, T_ref) = Q10Model(_q10_param(Q10), _kelvin_param(T_ref))

# ── Q10InactivationModel ──────────────────────────────────────────────────────

"""
    Q10InactivationModel(; Q10, T_ref, T_L, s_L, T_H, s_H, rate_at_reference)

Constant-``Q_{10}`` correction with logistic inactivation at low and high temperatures:

    rate(T) = rate_at_reference * Q10^((T - T_ref)/10 K) /
              ((1 + exp(s_L (T_L - T))) (1 + exp(s_H (T - T_H))))

Each term halves the rate at `T_L` or `T_H`, with slopes `s_L`, `s_H` (per K), so the
factor is below 1 at `T_ref`. `rate_at_reference=nothing` (default) returns the bare
factor. Example (C4 photosynthesis, Collatz et al. 1992):

    Q10InactivationModel(Q10=2.0, T_ref=25.0u"°C", T_L=13.0u"°C", s_L=0.3u"K^-1",
                         T_H=36.0u"°C", s_H=0.3u"K^-1")

References: Collatz, Ball, Grivet & Berry (1991) Agric For Meteorol 54:107;
Collatz, Ribas-Carbo & Berry (1992) Aust J Plant Physiol 19:519.
"""
struct Q10InactivationModel{Q<:Real,K<:Unitful.Temperature,S,R} <: AbstractQ10Model
    Q10::Q
    T_ref::K
    T_L::K
    s_L::S                   # slope of the logistic inactivation terms, per K
    T_H::K
    s_H::S
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::Q10InactivationModel, T)
    Tk = _to_kelvin(T)
    low_inactivation  = 1 + exp(m.s_L * (m.T_L - Tk))     # large at T < T_L
    high_inactivation = 1 + exp(m.s_H * (Tk - m.T_H))     # large at T > T_H
    _apply_rate(m.rate_at_reference, _q10_factor(m.Q10, m.T_ref, Tk) / (low_inactivation * high_inactivation))
end
(m::Q10InactivationModel)(T) = temperature_correction(m, T)

function Q10InactivationModel(; Q10, T_ref, T_L, s_L, T_H, s_H, rate_at_reference=nothing)
    T_ref, T_L, T_H = promote(_kelvin_param(T_ref), _kelvin_param(T_L), _kelvin_param(T_H))
    s_L, s_H = promote(_per_kelvin_param(s_L), _per_kelvin_param(s_H))
    return Q10InactivationModel(_q10_param(Q10), T_ref, T_L, s_L, T_H, s_H, rate_at_reference)
end

"""
    q10_inactivation(; q10, reference_temperature, low_temperature, low_slope,
                       high_temperature, high_slope, rate_at_reference)

Named constructor for [`Q10InactivationModel`](@ref). Example:

    q10_inactivation(q10=2.0, reference_temperature=25.0u"°C",
                     low_temperature=13.0u"°C", low_slope=0.3u"K^-1",
                     high_temperature=36.0u"°C", high_slope=0.3u"K^-1")
"""
q10_inactivation(; q10, reference_temperature, low_temperature, low_slope, high_temperature, high_slope,
        rate_at_reference=nothing) =
    Q10InactivationModel(; Q10=q10, T_ref=reference_temperature, T_L=low_temperature, s_L=low_slope,
        T_H=high_temperature, s_H=high_slope, rate_at_reference)
