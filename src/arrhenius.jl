# ── Arrhenius-family temperature-correction models ────────────────────────────
#
# These models return a dimensionless correction factor (= 1 at T_ref).
# Temperature fields are Quantity(K) of one number type `K` (promoted by the keyword
# constructors), so models can hold ModelParameters values or dual numbers; same-unit
# ratios auto-cancel to bare numbers under Unitful, so Tk must come from _to_kelvin.
# Kooijman (2000 §2.6): calling Arrhenius "mechanistic" for organisms overstates
# the case — T_A is preferred over E_a to avoid false mechanistic connotations.

"""
    temperature_correction(model, T) → Float64 or corrected rate

Return the dimensionless temperature-correction factor at temperature `T` for
an [`AbstractArrheniusModel`](@ref) or [`AbstractQ10Model`](@ref). The factor equals
1.0 at the model's reference temperature `T_ref` (less where inactivation terms act there).

`T` must be a Unitful temperature quantity (e.g. `30.0u"°C"`); bare numbers are rejected.

For models with a `rate_at_reference` field (everything except [`ArrheniusModel`](@ref)):
`rate_at_reference=nothing` (the default) returns the bare dimensionless correction;
supplying an actual rate returns `rate_at_reference * correction` — the corrected rate
at `T`, in whatever units `rate_at_reference` carries.
"""
function temperature_correction end

# Dispatches on R (a struct type parameter) — resolved at compile time, no runtime branch.
_apply_rate(::Nothing, correction) = correction
_apply_rate(rate, correction) = rate * correction

# ── ArrheniusModel ────────────────────────────────────────────────────────────

"""
    ArrheniusModel(; T_A, T_ref)

One-parameter temperature-correction model. Returns a dimensionless correction
factor equal to 1 at `T_ref`.

    temperature_correction(m, T) = exp(T_A/T_ref - T_A/T)

`T_A`, `T_ref` must be given as Unitful temperatures. No defaults — every parameter
is biologically meaningful and must be supplied deliberately. Example:

    ArrheniusModel(T_A=9000.0u"K", T_ref=293.15u"K")

`ArrheniusModel(E_A::Unitful.Energy; T_ref)` is also available, converting an
activation energy (e.g. `0.65u"eV"`) via [`ea_to_ta`](@ref).
"""
struct ArrheniusModel{K<:Unitful.Temperature} <: AbstractArrheniusModel
    T_A::K   # Arrhenius temperature; T_A = E_a / k_B
    T_ref::K # reference temperature; correction = 1 here
end

temperature_correction(m::ArrheniusModel, T) = exp(m.T_A / m.T_ref - m.T_A / _to_kelvin(T))
(m::ArrheniusModel)(T) = temperature_correction(m, T)

ArrheniusModel(E_A::Unitful.Energy; T_ref) = ArrheniusModel(T_A=ea_to_ta(E_A), T_ref=T_ref)
ArrheniusModel(x::Real; kwargs...) = throw(ArgumentError(
    "ArrheniusModel requires a Unitful quantity — a temperature (T_A, e.g. `9000.0u\"K\"`) " *
    "or an energy (E_A, e.g. `0.65u\"eV\"`); got bare value $x."
))

# ── SharpSchoolHighModel ──────────────────────────────────────────────────────

"""
    SharpSchoolHighModel(; T_A, T_ref, T_H, T_AH, rate_at_reference)

Sharpe-Schoolfield model with high-temperature enzyme deactivation.

    rate(T) = rate_at_reference * exp(T_A/T_ref - T_A/T) /
              (1 + exp(T_AH/T_H - T_AH/T))

Formula from Schoolfield, Sharpe & Magnuson (1981). Example:

    SharpSchoolHighModel(T_A=9000.0u"K", T_ref=293.15u"K", T_H=318.15u"K",
                          T_AH=90000.0u"K", rate_at_reference=1.0u"d^-1")
"""
struct SharpSchoolHighModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_H::K     # high-temperature transition
    T_AH::K    # Arrhenius temperature for high deactivation
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolHighModel, T)
    Tk = _to_kelvin(T)
    correction = exp(m.T_A / m.T_ref - m.T_A / Tk) /
        (1 + exp(m.T_AH / m.T_H - m.T_AH / Tk))
    _apply_rate(m.rate_at_reference, correction)
end
(m::SharpSchoolHighModel)(T) = temperature_correction(m, T)

"""
    sharpe_schoolfield_high(; activation, reference_temperature, high_temperature,
                              high_deactivation, rate_at_reference)

Named constructor for [`SharpSchoolHighModel`](@ref). `activation` and
`high_deactivation` each accept either a Unitful temperature (`9000.0u"K"`) or
energy (`0.65u"eV"`, converted via [`ea_to_ta`](@ref)). Example:

    sharpe_schoolfield_high(activation=0.65u"eV", reference_temperature=293.15u"K",
                             high_temperature=318.15u"K", high_deactivation=10.0u"eV",
                             rate_at_reference=1.0u"d^-1")
"""
function sharpe_schoolfield_high(;
    activation,
    reference_temperature,
    high_temperature,
    high_deactivation,
    rate_at_reference=nothing,
)
    SharpSchoolHighModel(
        T_A  = _arrhenius_temperature(activation),
        T_ref = reference_temperature,
        T_H  = high_temperature,
        T_AH = _arrhenius_temperature(high_deactivation),
        rate_at_reference = rate_at_reference,
    )
end

# ── SharpSchoolLowModel ───────────────────────────────────────────────────────

"""
    SharpSchoolLowModel(; T_A, T_ref, T_L, T_AL, rate_at_reference)

Sharpe-Schoolfield model with low-temperature enzyme suppression. Example:

    SharpSchoolLowModel(T_A=9000.0u"K", T_ref=293.15u"K", T_L=273.15u"K",
                         T_AL=50000.0u"K", rate_at_reference=1.0u"d^-1")
"""
struct SharpSchoolLowModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_L::K     # low-temperature transition
    T_AL::K    # Arrhenius temperature for low deactivation
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolLowModel, T)
    Tk = _to_kelvin(T)
    correction = exp(m.T_A / m.T_ref - m.T_A / Tk) /
        (1 + exp(m.T_AL / Tk - m.T_AL / m.T_L))
    _apply_rate(m.rate_at_reference, correction)
end
(m::SharpSchoolLowModel)(T) = temperature_correction(m, T)

"""
    sharpe_schoolfield_low(; activation, reference_temperature, low_temperature,
                             low_deactivation, rate_at_reference)

Named constructor for [`SharpSchoolLowModel`](@ref). `activation` and
`low_deactivation` each accept either a Unitful temperature or energy (see
[`sharpe_schoolfield_high`](@ref)). Example:

    sharpe_schoolfield_low(activation=0.65u"eV", reference_temperature=293.15u"K",
                            low_temperature=277.15u"K", low_deactivation=5.0u"eV",
                            rate_at_reference=1.0u"d^-1")
"""
function sharpe_schoolfield_low(;
    activation,
    reference_temperature,
    low_temperature,
    low_deactivation,
    rate_at_reference=nothing,
)
    SharpSchoolLowModel(
        T_A  = _arrhenius_temperature(activation),
        T_ref = reference_temperature,
        T_L  = low_temperature,
        T_AL = _arrhenius_temperature(low_deactivation),
        rate_at_reference = rate_at_reference,
    )
end

# ── SharpSchoolFullModel ──────────────────────────────────────────────────────

"""
    SharpSchoolFullModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference)

Schoolfield (1981) full model with both low- and high-temperature enzyme deactivation.
`rate_at_reference` is the rate in the **absence** of enzyme inactivation at T_ref
(i.e. assumes T_ref is in the central Arrhenius zone).

    rate(T) = rate_at_reference * (T/T_ref) * exp(T_A/T_ref - T_A/T) /
              (1 + exp(T_AL*(1/T - 1/T_L)) + exp(T_AH*(1/T_H - 1/T)))

The `(T/T_ref)` pre-factor comes from collision-frequency theory and is part of the
original Schoolfield et al. (1981) Eq. (4); it is also present in rTPC's
`sharpeschoolfull_1981.R`. At biological temperatures it accounts for ~5–10% variation.

Low term `exp(T_AL*(1/T - 1/T_L))` is large at T < T_L (cold suppression);
high term `exp(T_AH*(1/T_H - 1/T))` is large at T > T_H (heat denaturation).

For the DEBtool-normalised variant (no T/T_ref, actual rate at T_ref guaranteed),
use [`SharpSchoolDEBModel`](@ref).

References: Schoolfield, Sharpe & Magnuson (1981) J Theor Biol 88:719;
`sharpeschoolfull_1981.R` in rTPC; `ArrFunc5` in Rezende `dynamic.landscape1.R`.

Example:

    SharpSchoolFullModel(T_A=9000.0u"K", T_ref=293.15u"K", T_L=273.15u"K",
                          T_AL=50000.0u"K", T_H=303.15u"K", T_AH=90000.0u"K",
                          rate_at_reference=1.0u"d^-1")
"""
struct SharpSchoolFullModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_L::K
    T_AL::K
    T_H::K
    T_AH::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolFullModel, T)
    Tk = _to_kelvin(T)
    boltzmann    = (Tk / m.T_ref) * exp(m.T_A / m.T_ref - m.T_A / Tk)
    low_term     = exp(m.T_AL / Tk - m.T_AL / m.T_L)    # large at T < T_L (cold suppression)
    high_term    = exp(m.T_AH / m.T_H - m.T_AH / Tk)    # large at T > T_H (heat denaturation)
    inactivation = 1 / (1 + low_term + high_term)
    _apply_rate(m.rate_at_reference, boltzmann * inactivation)
end
(m::SharpSchoolFullModel)(T) = temperature_correction(m, T)

# ── SharpSchoolDEBModel ───────────────────────────────────────────────────────

"""
    SharpSchoolDEBModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference)

DEBtool-normalised Sharpe-Schoolfield model. `rate_at_reference` is the **actual
observed rate** at T_ref — the correction is applied in both numerator and denominator,
so `temperature_correction(m, T_ref) == rate_at_reference` for any T_ref.

    rate(T) = rate_at_reference * exp(T_A/T_ref - T_A/T) *
              (1 + exp(T_AL/T_ref - T_AL/T_L) + exp(T_AH/T_H - T_AH/T_ref)) /
              (1 + exp(T_AL/T   - T_AL/T_L)   + exp(T_AH/T_H - T_AH/T))

Use this variant when fitting to rate data collected at a known reference temperature
or when computing constant temperature equivalents within DEB.

Both terms act at all temperatures. DEBtool's `tempcorr` instead applies the low term
only below `T_ref` and the high term only above: see [`SharpSchoolDEBLowHighModel`](@ref).

Reference: Kooijman (2010) DEB Theory §2.6.

Example:

    SharpSchoolDEBModel(T_A=9000.0u"K", T_ref=293.15u"K", T_L=273.15u"K",
                         T_AL=50000.0u"K", T_H=303.15u"K", T_AH=90000.0u"K",
                         rate_at_reference=1.0u"d^-1")
"""
struct SharpSchoolDEBModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_L::K
    T_AL::K
    T_H::K
    T_AH::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolDEBModel, T)
    Tk = _to_kelvin(T)
    boltzmann    = exp(m.T_A / m.T_ref - m.T_A / Tk)
    low_ref      = exp(m.T_AL / m.T_ref - m.T_AL / m.T_L)
    high_ref     = exp(m.T_AH / m.T_H - m.T_AH / m.T_ref)
    low_T        = exp(m.T_AL / Tk     - m.T_AL / m.T_L)
    high_T       = exp(m.T_AH / m.T_H  - m.T_AH / Tk)
    norm         = (1 + low_ref + high_ref) / (1 + low_T + high_T)
    _apply_rate(m.rate_at_reference, boltzmann * norm)
end
(m::SharpSchoolDEBModel)(T) = temperature_correction(m, T)

"""
    sharpe_schoolfield_deb(; activation, reference_temperature,
                             low_temperature, low_deactivation,
                             high_temperature, high_deactivation,
                             rate_at_reference)

Named constructor for [`SharpSchoolDEBModel`](@ref). `activation`, `low_deactivation`
and `high_deactivation` each accept either a Unitful temperature or energy (see
[`sharpe_schoolfield_high`](@ref)). `rate_at_reference` is the actual observed rate
at `reference_temperature`. Example:

    sharpe_schoolfield_deb(activation=0.65u"eV", reference_temperature=293.15u"K",
                            low_temperature=277.15u"K", low_deactivation=5.0u"eV",
                            high_temperature=318.15u"K", high_deactivation=10.0u"eV",
                            rate_at_reference=1.0u"d^-1")
"""
function sharpe_schoolfield_deb(;
    activation,
    reference_temperature,
    low_temperature,
    low_deactivation,
    high_temperature,
    high_deactivation,
    rate_at_reference=nothing,
)
    SharpSchoolDEBModel(
        T_A  = _arrhenius_temperature(activation),
        T_ref = reference_temperature,
        T_L  = low_temperature,
        T_AL = _arrhenius_temperature(low_deactivation),
        T_H  = high_temperature,
        T_AH = _arrhenius_temperature(high_deactivation),
        rate_at_reference = rate_at_reference,
    )
end

"""
    sharpe_schoolfield(; activation, reference_temperature,
                         low_temperature, low_deactivation,
                         high_temperature, high_deactivation,
                         rate_at_reference)

Named constructor for [`SharpSchoolFullModel`](@ref). `activation`, `low_deactivation`
and `high_deactivation` each accept either a Unitful temperature or energy (see
[`sharpe_schoolfield_high`](@ref)). Example:

    sharpe_schoolfield(activation=0.65u"eV", reference_temperature=293.15u"K",
                        low_temperature=277.15u"K", low_deactivation=5.0u"eV",
                        high_temperature=318.15u"K", high_deactivation=10.0u"eV",
                        rate_at_reference=1.0u"d^-1")
"""
function sharpe_schoolfield(;
    activation,
    reference_temperature,
    low_temperature,
    low_deactivation,
    high_temperature,
    high_deactivation,
    rate_at_reference=nothing,
)
    SharpSchoolFullModel(
        T_A  = _arrhenius_temperature(activation),
        T_ref = reference_temperature,
        T_L  = low_temperature,
        T_AL = _arrhenius_temperature(low_deactivation),
        T_H  = high_temperature,
        T_AH = _arrhenius_temperature(high_deactivation),
        rate_at_reference = rate_at_reference,
    )
end

# ── JohnsonLewinModel ─────────────────────────────────────────────────────────

"""
    JohnsonLewinModel(; T_A, T_ref, T_H, T_AH, rate_at_reference)

Original Johnson-Lewin (1946) enzyme-kinetics model. Equivalent to the
high-deactivation Sharpe-Schoolfield form but historically distinct. Example:

    JohnsonLewinModel(T_A=9000.0u"K", T_ref=293.15u"K", T_H=318.15u"K",
                       T_AH=90000.0u"K", rate_at_reference=1.0u"d^-1")
"""
struct JohnsonLewinModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_H::K
    T_AH::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::JohnsonLewinModel, T)
    Tk = _to_kelvin(T)
    correction = exp(m.T_A / m.T_ref - m.T_A / Tk) /
        (1 + exp(m.T_AH / m.T_H - m.T_AH / Tk))
    _apply_rate(m.rate_at_reference, correction)
end
(m::JohnsonLewinModel)(T) = temperature_correction(m, T)

"""
    johnson_lewin(; activation, reference_temperature, high_temperature,
                    high_deactivation, rate_at_reference)

Named constructor for [`JohnsonLewinModel`](@ref). `activation` and
`high_deactivation` each accept either a Unitful temperature or energy (see
[`sharpe_schoolfield_high`](@ref)). Example:

    johnson_lewin(activation=0.65u"eV", reference_temperature=293.15u"K",
                  high_temperature=318.15u"K", high_deactivation=10.0u"eV",
                  rate_at_reference=1.0u"d^-1")
"""
function johnson_lewin(;
    activation,
    reference_temperature,
    high_temperature,
    high_deactivation,
    rate_at_reference=nothing,
)
    JohnsonLewinModel(
        T_A  = _arrhenius_temperature(activation),
        T_ref = reference_temperature,
        T_H  = high_temperature,
        T_AH = _arrhenius_temperature(high_deactivation),
        rate_at_reference = rate_at_reference,
    )
end

# ── Unitful-accepting keyword constructors ────────────────────────────────────
# Temperature params require units, no defaults. rate_at_reference defaults to
# `nothing` — a mode switch (see temperature_correction docstring), not a stand-in value.

ArrheniusModel(; T_A, T_ref) =
    ArrheniusModel(promote(_kelvin_param(T_A), _kelvin_param(T_ref))...)

SharpSchoolHighModel(; T_A, T_ref, T_H, T_AH, rate_at_reference=nothing) = SharpSchoolHighModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref),
        _kelvin_param(T_H), _kelvin_param(T_AH))..., rate_at_reference,
)

SharpSchoolLowModel(; T_A, T_ref, T_L, T_AL, rate_at_reference=nothing) = SharpSchoolLowModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref),
        _kelvin_param(T_L), _kelvin_param(T_AL))..., rate_at_reference,
)

SharpSchoolFullModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference=nothing) = SharpSchoolFullModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref),
        _kelvin_param(T_L), _kelvin_param(T_AL),
        _kelvin_param(T_H), _kelvin_param(T_AH))..., rate_at_reference,
)

SharpSchoolDEBModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference=nothing) = SharpSchoolDEBModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref),
        _kelvin_param(T_L), _kelvin_param(T_AL),
        _kelvin_param(T_H), _kelvin_param(T_AH))..., rate_at_reference,
)

JohnsonLewinModel(; T_A, T_ref, T_H, T_AH, rate_at_reference=nothing) = JohnsonLewinModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref),
        _kelvin_param(T_H), _kelvin_param(T_AH))..., rate_at_reference,
)

# ── DEBtool tempcorr forms ─────────────────────────────────────────────────────
# DEBtool's `tempcorr` scales the Arrhenius factor by the ratio of the inactivation
# term at T_ref to that at T, applying the low term only at or below T_ref and the
# high term only above it, so the correction is 1 at T_ref.

_low_ratio(T_ref, T_L, T_AL, Tk) = (1 + exp(T_AL / T_ref - T_AL / T_L)) / (1 + exp(T_AL / Tk - T_AL / T_L))
_high_ratio(T_ref, T_H, T_AH, Tk) = (1 + exp(T_AH / T_H - T_AH / T_ref)) / (1 + exp(T_AH / T_H - T_AH / Tk))

"""
    SharpSchoolDEBLowModel(; T_A, T_ref, T_L, T_AL, rate_at_reference)

Arrhenius correction with low-temperature suppression as in DEBtool's `tempcorr`:
below `T_ref` the Arrhenius factor is scaled by

    (1 + exp(T_AL/T_ref - T_AL/T_L)) / (1 + exp(T_AL/T - T_AL/T_L))

and above `T_ref` it is the Arrhenius factor alone. Equal to 1 at `T_ref`. Example:

    SharpSchoolDEBLowModel(T_A=8000.0u"K", T_ref=20.0u"°C", T_L=5.0u"°C", T_AL=20000.0u"K")

Reference: Kooijman (2010) DEB Theory §1.2.2; DEBtool `tempcorr`.
"""
struct SharpSchoolDEBLowModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_L::K
    T_AL::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolDEBLowModel, T)
    Tk = _to_kelvin(T)
    arrhenius = exp(m.T_A / m.T_ref - m.T_A / Tk)
    low = _low_ratio(m.T_ref, m.T_L, m.T_AL, Tk)
    _apply_rate(m.rate_at_reference, arrhenius * ifelse(Tk <= m.T_ref, low, one(low)))
end
(m::SharpSchoolDEBLowModel)(T) = temperature_correction(m, T)

"""
    SharpSchoolDEBHighModel(; T_A, T_ref, T_H, T_AH, rate_at_reference)

Arrhenius correction with high-temperature inactivation as in DEBtool's `tempcorr`:
above `T_ref` the Arrhenius factor is scaled by

    (1 + exp(T_AH/T_H - T_AH/T_ref)) / (1 + exp(T_AH/T_H - T_AH/T))

and at or below `T_ref` it is the Arrhenius factor alone. Equal to 1 at `T_ref`. Example:

    SharpSchoolDEBHighModel(T_A=8000.0u"K", T_ref=20.0u"°C", T_H=33.0u"°C", T_AH=50000.0u"K")

Reference: Kooijman (2010) DEB Theory §1.2.2; DEBtool `tempcorr`.
"""
struct SharpSchoolDEBHighModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_H::K
    T_AH::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolDEBHighModel, T)
    Tk = _to_kelvin(T)
    arrhenius = exp(m.T_A / m.T_ref - m.T_A / Tk)
    high = _high_ratio(m.T_ref, m.T_H, m.T_AH, Tk)
    _apply_rate(m.rate_at_reference, arrhenius * ifelse(Tk > m.T_ref, high, one(high)))
end
(m::SharpSchoolDEBHighModel)(T) = temperature_correction(m, T)

"""
    SharpSchoolDEBLowHighModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference)

Arrhenius correction with low- and high-temperature inactivation as in DEBtool's
`tempcorr`: the low-temperature ratio of [`SharpSchoolDEBLowModel`](@ref) applies at or
below `T_ref`, the high-temperature ratio of [`SharpSchoolDEBHighModel`](@ref) above it.
Equal to 1 at `T_ref`. [`SharpSchoolDEBModel`](@ref) instead applies both terms at all
temperatures. Example:

    SharpSchoolDEBLowHighModel(T_A=8000.0u"K", T_ref=20.0u"°C", T_L=5.0u"°C",
                               T_AL=20000.0u"K", T_H=33.0u"°C", T_AH=50000.0u"K")

Reference: Kooijman (2010) DEB Theory §1.2.2; DEBtool `tempcorr`.
"""
struct SharpSchoolDEBLowHighModel{K<:Unitful.Temperature,R} <: AbstractArrheniusModel
    T_A::K
    T_ref::K
    T_L::K
    T_AL::K
    T_H::K
    T_AH::K
    rate_at_reference::R     # Real, Unitful rate, or nothing for bare correction
end

function temperature_correction(m::SharpSchoolDEBLowHighModel, T)
    Tk = _to_kelvin(T)
    arrhenius = exp(m.T_A / m.T_ref - m.T_A / Tk)
    low = _low_ratio(m.T_ref, m.T_L, m.T_AL, Tk)
    high = _high_ratio(m.T_ref, m.T_H, m.T_AH, Tk)
    _apply_rate(m.rate_at_reference, arrhenius * ifelse(Tk <= m.T_ref, low, high))
end
(m::SharpSchoolDEBLowHighModel)(T) = temperature_correction(m, T)

SharpSchoolDEBLowModel(; T_A, T_ref, T_L, T_AL, rate_at_reference=nothing) = SharpSchoolDEBLowModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref), _kelvin_param(T_L), _kelvin_param(T_AL))...,
    rate_at_reference,
)

SharpSchoolDEBHighModel(; T_A, T_ref, T_H, T_AH, rate_at_reference=nothing) = SharpSchoolDEBHighModel(
    promote(_kelvin_param(T_A), _kelvin_param(T_ref), _kelvin_param(T_H), _kelvin_param(T_AH))...,
    rate_at_reference,
)

SharpSchoolDEBLowHighModel(; T_A, T_ref, T_L, T_AL, T_H, T_AH, rate_at_reference=nothing) =
    SharpSchoolDEBLowHighModel(
        promote(_kelvin_param(T_A), _kelvin_param(T_ref), _kelvin_param(T_L), _kelvin_param(T_AL),
            _kelvin_param(T_H), _kelvin_param(T_AH))...,
        rate_at_reference,
    )

"""
    sharpe_schoolfield_deb_low(; activation, reference_temperature, low_temperature,
                                 low_deactivation, rate_at_reference)

Named constructor for [`SharpSchoolDEBLowModel`](@ref). `activation` and `low_deactivation`
each accept either a Unitful temperature or energy (see [`sharpe_schoolfield_high`](@ref)).
"""
sharpe_schoolfield_deb_low(; activation, reference_temperature, low_temperature, low_deactivation,
        rate_at_reference=nothing) =
    SharpSchoolDEBLowModel(; T_A=_arrhenius_temperature(activation), T_ref=reference_temperature,
        T_L=low_temperature, T_AL=_arrhenius_temperature(low_deactivation), rate_at_reference)

"""
    sharpe_schoolfield_deb_high(; activation, reference_temperature, high_temperature,
                                  high_deactivation, rate_at_reference)

Named constructor for [`SharpSchoolDEBHighModel`](@ref). `activation` and `high_deactivation`
each accept either a Unitful temperature or energy (see [`sharpe_schoolfield_high`](@ref)).
"""
sharpe_schoolfield_deb_high(; activation, reference_temperature, high_temperature, high_deactivation,
        rate_at_reference=nothing) =
    SharpSchoolDEBHighModel(; T_A=_arrhenius_temperature(activation), T_ref=reference_temperature,
        T_H=high_temperature, T_AH=_arrhenius_temperature(high_deactivation), rate_at_reference)

"""
    sharpe_schoolfield_deb_low_high(; activation, reference_temperature,
                                      low_temperature, low_deactivation,
                                      high_temperature, high_deactivation, rate_at_reference)

Named constructor for [`SharpSchoolDEBLowHighModel`](@ref). `activation`,
`low_deactivation` and `high_deactivation` each accept either a Unitful temperature or
energy (see [`sharpe_schoolfield_high`](@ref)).
"""
sharpe_schoolfield_deb_low_high(; activation, reference_temperature, low_temperature, low_deactivation,
        high_temperature, high_deactivation, rate_at_reference=nothing) =
    SharpSchoolDEBLowHighModel(; T_A=_arrhenius_temperature(activation), T_ref=reference_temperature,
        T_L=low_temperature, T_AL=_arrhenius_temperature(low_deactivation),
        T_H=high_temperature, T_AH=_arrhenius_temperature(high_deactivation), rate_at_reference)
