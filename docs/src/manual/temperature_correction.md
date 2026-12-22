# Temperature correction

Temperature-correction models give the factor by which a rate at a reference temperature ``T_{ref}`` is multiplied
to give the rate at temperature ``T``. The Arrhenius family describes the rise of rates with temperature from enzyme
kinetics, with or without the inactivation of enzymes at low and high temperatures (Sharpe and DeMichele 1977,
Schoolfield et al. 1981), and is used to correct rates in Dynamic Energy Budget (DEB) models (Kooijman 2010). The
``Q_{10}`` models (below) use a constant factor per 10 K instead.

```@setup arrhenius
using Main.FigureHelpers
using CairoMakie, ThermalPhysiology, Unitful
```

All temperatures in these models are absolute, in K, and the models are evaluated with
[`temperature_correction`](@ref), or by calling the model. The parameters are the Arrhenius temperature ``T_A``,
the reference temperature ``T_{ref}``, and for inactivation the temperatures ``T_L`` and ``T_H`` at which half the
enzyme is inactive at low and high temperatures, and the Arrhenius temperatures of the inactivation, ``T_{AL}`` and
``T_{AH}``. The Arrhenius temperature is an activation energy ``E_a`` divided by the Boltzmann constant
``k_B``, ``T_A = E_a / k_B``, and the named constructors accept either (see [Units](introduction.md#Units)).

Kooijman (2010) prefers the Arrhenius temperature to the activation energy, as calling the Arrhenius relation
"mechanistic" for whole organisms overstates the case.

## Arrhenius

The simplest model has a single parameter, ``T_A``:

```math
f(T) = \exp\left(\frac{T_A}{T_{ref}} - \frac{T_A}{T}\right)
```

The correction is 1 at ``T_{ref}``, and increases without limit with temperature. [`ArrheniusModel`](@ref) takes
either an Arrhenius temperature or an activation energy:

::: tabs

== Arrhenius temperature

```@example arrhenius
m = ArrheniusModel(T_A = 8000.0u"K", T_ref = 20.0u"°C")
m.([10.0, 20.0, 30.0] .* u"°C")
```

== Activation energy

```@example arrhenius
m = ArrheniusModel(0.65u"eV"; T_ref = 20.0u"°C")
m.([10.0, 20.0, 30.0] .* u"°C")
```

:::

The Arrhenius temperature sets how steeply rates rise, and so the ``Q_{10}``, the factor by which a rate increases
over 10 °C:

```@example arrhenius
temperatures = collect(0.0:0.5:40.0) .* u"°C"
fig, ax = figure_axis("Temperature (°C)", "Correction factor")
for T_A in (4000.0, 8000.0, 12000.0) .* u"K"
    m = ArrheniusModel(; T_A, T_ref = 20.0u"°C")
    lines!(ax, ustrip.(u"°C", temperatures), m.(temperatures); linewidth = 2,
           label = "T_A = $(T_A), Q10 = $(round(m(30.0u"°C") / m(20.0u"°C"); digits = 2))")
end
axislegend(ax; position = :lt)
fig
```

## Inactivation at high and low temperatures

At high temperatures enzymes denature, and at low temperatures they may be inactivated too, so that rates fall away
from the Arrhenius relation at both ends. The Sharpe-Schoolfield models 
(Sharpe and DeMichele 1977, Schoolfield et al. 1981) describe these with extra terms in the denominator:

::: tabs

== High

[`SharpSchoolHighModel`](@ref), built with [`sharpe_schoolfield_high`](@ref), has inactivation at high temperatures:

```math
r(T) = r_{ref} \frac{\exp\left(T_A/T_{ref} - T_A/T\right)}{1 + \exp\left(T_{AH}/T_H - T_{AH}/T\right)}
```

```@example arrhenius
high = sharpe_schoolfield_high(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                               high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV")
high.([20.0, 30.0, 40.0] .* u"°C")
```

== Low

[`SharpSchoolLowModel`](@ref), built with [`sharpe_schoolfield_low`](@ref), has inactivation at low temperatures:

```math
r(T) = r_{ref} \frac{\exp\left(T_A/T_{ref} - T_A/T\right)}{1 + \exp\left(T_{AL}/T - T_{AL}/T_L\right)}
```

```@example arrhenius
low = sharpe_schoolfield_low(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                             low_temperature = 5.0u"°C", low_deactivation = 3.0u"eV")
low.([0.0, 10.0, 20.0] .* u"°C")
```

== Full

[`SharpSchoolFullModel`](@ref), built with [`sharpe_schoolfield`](@ref), is the full model of Schoolfield et al. (1981,
eq. 4) with inactivation at both ends, and the ``T/T_{ref}`` factor from collision theory:

```math
r(T) = r_{ref} \frac{T}{T_{ref}} \frac{\exp\left(T_A/T_{ref} - T_A/T\right)}
       {1 + \exp\left(T_{AL}/T - T_{AL}/T_L\right) + \exp\left(T_{AH}/T_H - T_{AH}/T\right)}
```

Here ``r_{ref}`` is the rate at ``T_{ref}`` in the absence of inactivation, so ``T_{ref}`` should be in the range
where the rate follows the Arrhenius relation.

```@example arrhenius
full = sharpe_schoolfield(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                          low_temperature = 5.0u"°C", low_deactivation = 3.0u"eV",
                          high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV")
full.([0.0, 20.0, 40.0] .* u"°C")
```

== DEB

[`SharpSchoolDEBModel`](@ref), built with [`sharpe_schoolfield_deb`](@ref), is normalised without the
``T/T_{ref}`` factor, so that the rate at ``T_{ref}`` is exactly ``r_{ref}``:

```math
r(T) = r_{ref} \exp\left(\frac{T_A}{T_{ref}} - \frac{T_A}{T}\right)
       \frac{1 + \exp\left(T_{AL}/T_{ref} - T_{AL}/T_L\right) + \exp\left(T_{AH}/T_H - T_{AH}/T_{ref}\right)}
            {1 + \exp\left(T_{AL}/T - T_{AL}/T_L\right) + \exp\left(T_{AH}/T_H - T_{AH}/T\right)}
```

```@example arrhenius
deb = sharpe_schoolfield_deb(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                             low_temperature = 5.0u"°C", low_deactivation = 3.0u"eV",
                             high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV")
deb.([0.0, 20.0, 40.0] .* u"°C")
```

DEBtool's `tempcorr` applies the low-temperature term only at or below ``T_{ref}`` and the high-temperature term only
above it, each as the ratio of its value at ``T_{ref}`` to that at ``T``:

```math
r(T) = r_{ref} \exp\left(\frac{T_A}{T_{ref}} - \frac{T_A}{T}\right) \times
\begin{cases}
\dfrac{1 + \exp\left(T_{AL}/T_{ref} - T_{AL}/T_L\right)}{1 + \exp\left(T_{AL}/T - T_{AL}/T_L\right)} & T \le T_{ref} \\[2ex]
\dfrac{1 + \exp\left(T_{AH}/T_H - T_{AH}/T_{ref}\right)}{1 + \exp\left(T_{AH}/T_H - T_{AH}/T\right)} & T > T_{ref}
\end{cases}
```

This is [`SharpSchoolDEBLowHighModel`](@ref), built with [`sharpe_schoolfield_deb_low_high`](@ref);
[`SharpSchoolDEBLowModel`](@ref) and [`SharpSchoolDEBHighModel`](@ref) have one limit each. Their parameters, as those of all Arrhenius and
``Q_{10}`` models, may be of any number type, so they can be fitted with automatic differentiation.

```@example arrhenius
deb_low_high = sharpe_schoolfield_deb_low_high(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                                               low_temperature = 5.0u"°C", low_deactivation = 3.0u"eV",
                                               high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV")
deb_low_high.([0.0, 20.0, 40.0] .* u"°C")
```

== Johnson-Lewin

[`JohnsonLewinModel`](@ref), built with [`johnson_lewin`](@ref), is the original enzyme kinetics model of Johnson and
Lewin (1946), of the same form as the model with high-temperature inactivation:

```math
r(T) = r_{ref} \frac{\exp\left(T_A/T_{ref} - T_A/T\right)}{1 + \exp\left(T_{AH}/T_H - T_{AH}/T\right)}
```

```@example arrhenius
jl = johnson_lewin(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                   high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV")
jl.([20.0, 30.0, 40.0] .* u"°C")
```

:::

With the same parameters, the models are:

```@example arrhenius
arrhenius = ArrheniusModel(0.65u"eV"; T_ref = 20.0u"°C")
temperatures = collect(-5.0:0.25:45.0) .* u"°C"
fig, ax = figure_axis("Temperature (°C)", "Correction factor"; limits = (nothing, (0, 3)))
for (model, label) in ((arrhenius, "Arrhenius"), (high, "High inactivation"), (low, "Low inactivation"),
                       (full, "Full"), (deb, "DEB"))
    lines!(ax, ustrip.(u"°C", temperatures), model.(temperatures); linewidth = 2, label)
end
axislegend(ax; position = :lt)
fig
```

At ``T_{ref}`` = 20 °C the DEB model is exactly 1, while the full model is a little lower, as there is some
inactivation even at the reference temperature.

## Arrhenius plots

On an Arrhenius plot, the logarithm of the rate against the inverse of the absolute temperature, the Arrhenius model
is a straight line with slope ``-T_A``, and inactivation bends the line down at each end:

```@example arrhenius
temperatures = collect(0.0:0.25:42.0) .* u"°C"
inverse_T = 1000 ./ ustrip.(u"K", temperatures)
fig, ax = figure_axis("1000 / T (1/K)", "ln(correction factor)")
lines!(ax, inverse_T, log.(arrhenius.(temperatures)); linewidth = 2, label = "Arrhenius")
lines!(ax, inverse_T, log.(full.(temperatures)); linewidth = 2, label = "Full")
axislegend(ax; position = :lb)
fig
```

Schoolfield et al. (1981) used the slopes of the three regions of this plot to estimate the parameters, which is how
the fits of these models are started, see [Fitting to data](fitting.md#Sharpe-Schoolfield-models).

## Constant ``Q_{10}``

The temperature coefficient ``Q_{10}`` (van 't Hoff) is the factor by which a rate changes over 10 K. From rates
``R_1`` and ``R_2`` at ``T_1`` and ``T_2``:

```math
Q_{10} = \left(\frac{R_2}{R_1}\right)^{10\,\mathrm{K}/(T_2 - T_1)}
```

It is a general measure of thermal sensitivity, and is about 2–3 for most biological rates.
[`Q10Model`](@ref) holds it constant, so that the rate relative to ``T_{ref}`` is

```math
f(T) = Q_{10}^{(T - T_{ref})/10\,\mathrm{K}}
```

An Arrhenius model has a ``Q_{10}`` that falls as temperature rises. Matched over 25–35 °C, it is lower than the
constant-``Q_{10}`` model at both ends:

```@example arrhenius
q10 = Q10Model(Q10 = 2.0, T_ref = 25.0u"°C")
matched = ArrheniusModel(T_A = log(2) * 298.15 * 308.15 / 10 * u"K", T_ref = 25.0u"°C")
temperatures = [5.0, 25.0, 35.0, 45.0] .* u"°C"
q10.(temperatures), matched.(temperatures)
```

[`Q10InactivationModel`](@ref), built with [`q10_inactivation`](@ref), adds logistic inactivation at low and high
temperatures:

```math
r(T) = r_{ref} \frac{Q_{10}^{(T - T_{ref})/10\,\mathrm{K}}}
       {\left(1 + e^{s_L (T_L - T)}\right)\left(1 + e^{s_H (T - T_H)}\right)}
```

Each term halves the rate at ``T_L`` or ``T_H``, with slopes ``s_L`` and ``s_H``. For example, Collatz et al. (1992)
used ``Q_{10}`` = 2, ``T_L`` = 13 °C, ``T_H`` = 36 °C and slopes of 0.3 K⁻¹ for C4 photosynthesis:

```@example arrhenius
c4 = q10_inactivation(q10 = 2.0, reference_temperature = 25.0u"°C",
                      low_temperature = 13.0u"°C", low_slope = 0.3u"K^-1",
                      high_temperature = 36.0u"°C", high_slope = 0.3u"K^-1")
c4.([10.0, 25.0, 30.0, 40.0] .* u"°C")
```

## Rates

Given a `rate_at_reference`, the models return the corrected rate rather than the correction factor, in the units of
the rate:

```@example arrhenius
ingestion = sharpe_schoolfield_deb(activation = 0.65u"eV", reference_temperature = 20.0u"°C",
                                   low_temperature = 5.0u"°C", low_deactivation = 3.0u"eV",
                                   high_temperature = 35.0u"°C", high_deactivation = 7.0u"eV",
                                   rate_at_reference = 12.0u"J/d")
ingestion(20.0u"°C"), ingestion(30.0u"°C")
```
