# Ecophys release notes

We started keeping track of changes in the `NEWS.md` file after version 0.1.2.

# Ecophys (unreleased)

Documentation of the data types (#7).

- The docstrings of all the models (`C3`, `C3Q`, `C4`, `C4Q`, `simplegb`, `simplegbQ`, `gbAngle`, `gbAngleQ`, `SimpleOptical`, `Organ` and `OrganQ`) list their fields, which are part of the public API, and explain how to read them (dot notation) and modify them (in place for the mutable models, by creating a new object for the immutable ones). We decided not to add access functions for each parameter, as the fields are already accessible and documented.

- The docstrings of all the functions describe the type of the result (`NamedTuple` or number, with or without units). The documentation has an overview of the data types and results of each module.

- `gb` returns a `NamedTuple` with fields `gbh`, `gbw` and `gbc` instead of a `Tuple`. Code that destructures or indexes the result is not affected.

- Models can be created with integers and mixed numerical types, which are converted to a common floating-point type (`Float64` unless all the parameters have a lower precision). For example, `C3(Vcmax25 = 100)`, `gbAngle(ang = 30)` or `C3Q(Vcmax25 = 100u"μmol/m^2/s")` used to throw a `MethodError`, and `simplegb(d = 1)` stored the length as an integer. This applies to `C3`, `C3Q`, `C4`, `C4Q`, `simplegb`, `simplegbQ`, `gbAngle`, `gbAngleQ`, `SimpleOptical` and `OrganQ` (`Organ` already converted its parameters to `Float64`).

- With units, `energybalance` returns the residual of the energy balance in W/m^2, whatever the units of the inputs (it was shown in SI base units, kg s^-3).

- The parameters of `gbAngle` and `gbAngleQ` are documented with the equations that use them (they referred to documentation that did not exist, and the comments of two groups of parameters were swapped). Fix the documented signature of `C4Q` (it was shown as `C4`) and the description of `fpseudo` in `C4` and `C4Q`.

# Ecophys 0.1.5 (2026-12-10)

New feature: photosynthesis and the energy balance can be calculated for a stomatal
conductance supplied by the user (e.g., measured or reduced by water stress), and a
bug fix in the vapour pressure deficit that changes the results of the energy balance.

- Add the keyword argument `gsw` (stomatal conductance to water vapour, mol/m^2/s) to `photosynthesis`, `solve_energy_balance` and `energybalance` (#15, #10). When given, CO2 assimilation is calculated for that conductance rather than with the stomatal conductance model, whose parameters (`gso`, `a1`, `b1`) are then ignored. Each limitation of the C3 and C4 models is solved analytically (a quadratic equation, as CO2 at the site of carboxylation becomes a linear function of A). In `solve_energy_balance`, leaf temperature and transpiration are calculated with the supplied conductance and CO2 assimilation at the resulting leaf temperature, which allows calculating the effect of water stress (as in Supplementary Material S3 of Yin & Struik, 2017). `gsw` must be positive (an `ArgumentError` is thrown otherwise). The stomatal conductance returned by `photosynthesis` is still the conductance to CO2 (`gsw/1.6`). Without `gsw` (the default), results are unchanged.

- Fix the vapour pressure deficit (VPD) that drives transpiration: it was calculated from the saturated vapour pressure at the average of leaf and air temperature times `1 - RH`, rather than as the leaf-to-air deficit, i.e., the difference between the saturated vapour pressure at leaf temperature and the vapour pressure of the air (`RH` at air temperature). This affects `transpiration`, `energybalance` and `solve_energy_balance`. For leaves warmer than the air, the deficit and transpiration increase: with the default parameters and 1000-1500 μmol/m^2/s of PAR, leaves from `solve_energy_balance` (C3 and C4, RH between 0.5 and 0.75) are 0.35-0.55 K cooler, transpiration is 9-21% higher and CO2 assimilation is 1.5-6% lower (these changes include the effect of the leaf-to-air VPD on stomatal conductance, see below). `transpiration` can now be negative (condensation) when the leaf is colder than the dew point of the air.

- The stomatal conductance model in `photosynthesis` now also uses the leaf-to-air VPD, through the new keyword argument `Tair` (air temperature, by default equal to `Tleaf`, which gives the same results as before). `solve_energy_balance` passes the air temperature, so stomatal conductance in the energy balance responds to the leaf-to-air VPD. Negative deficits (leaf colder than the dew point of the air) are treated as zero in the stomatal conductance model.

- Fix the documented signature of `energybalance` (the leaf temperature, the first argument, was missing) and document its result (residual of the energy balance, W/m^2).

# Ecophys 0.1.4 (2026-12-08)

Bug fixes in the boundary layer conductance and the potential growth rate of organs.
Boundary layer conductance changes substantially and so do leaf temperature, transpiration
and CO2 assimilation from the energy balance. The potential growth rate from
`compute_potential_GR` is reduced by a factor of about 3.7 with the default parameters.

The units of thermal time in `OrganQ` change from °C to K d (see below). Strictly
speaking this changes the API of `OrganQ`, since Unitful.jl treats units as part of the
type, but it is a correction of wrong units rather than a change in the model, so we
release it as a patch version (0.1.4) rather than as a breaking release.

- Fix the units of thermal time in `OrganQ`: thermal times (`te`, `tm`, `tb`, `tt`) now have units of temperature × time (default `u"K*d"`, equivalent to °C d) instead of °C. Code such as `OrganQ(tt = 20.0u"°C")` must be changed to `OrganQ(tt = 20.0u"K*d")`. `compute_potential_GR(::OrganQ)` now returns the growth rate per unit of thermal time in g/(K d) (previously labelled as g/d, although the rate was per degree-day) and converts the parameters to K d and g before calculations, so any units of the right dimensions can be used (previously units were stripped without conversion).

- Fix the maximum growth rate in `compute_potential_GR` (beta growth function of Yin et al., 2003). The exponent had the wrong sign (`tm/(tm - te)` instead of `tm/(te - tm)`, eqn 9 of Yin et al., 2003) and the time at which growth begins (`tb`) was ignored. As a result, the integral of the growth rate over the growth period was 3.7-4.9 times larger than `wmax` (for the default parameters, the growth rate at `tt = 20` was 0.0031 instead of 0.00086 g/(°C d)). The growth rate now integrates to `wmax` between `tb` and `te`, with its maximum at `tm`.

- `compute_potential_GR` throws an `ArgumentError` if the parameters do not satisfy `tb ≤ tm < te`.

- Fix the documentation of `Organ` (`tb` is the thermal time at which growth begins, not a base temperature, and `tt` was missing), add documentation for `OrganQ` and fix the units of the carbon fraction in `compute_ASRQ` (g C/g, not %).

- The tests of the Growth module are now run by the test suite (they existed but were not included in `runtests.jl`, #11), and were extended to cover all of the module: the maximum growth rate is checked against Table 2 of Yin et al. (2003), the growth rate against closed-form solutions and the derivative of the beta growth function, and `compute_ASRQ` against the coefficients of each carbon pool.

- Fix boundary layer conductance (`gb`, #19): the weights of laminar and turbulent forced convection were swapped (the turbulent formula was used at low Reynolds numbers and the laminar one at high Reynolds numbers), and the conductance to CO2 was calculated as `gbw * 1.37` instead of `gbw / 1.37`. For typical leaves (e.g., 1 cm and 1 m/s), conductances for heat and water vapour increase by a factor of about 2.7 and conductance for CO2 by a factor of about 1.4. As a result, leaves from `solve_energy_balance` are much closer to air temperature (e.g., for a 1 cm leaf at 1 m/s and 1000 μmol/m^2/s of PAR, from about 5.5-6 K to about 2.2-2.4 K above air temperature), and transpiration and CO2 assimilation change accordingly.

# Ecophys 0.1.3 (2026-12-08)

Bug fixes in the photosynthesis models and the energy balance (no breaking changes to the API).
CO2 assimilation of `C3` and `C4` changes at leaf temperatures other than 25 °C, stomatal
conductance changes under all conditions and leaf temperature from the energy balance
changes slightly.

- Fix default activation energy of Vcmax in `C4` and `C4Q` (`E_Vcmax` was 65.33 J/mol instead of 65.33e3 J/mol, #20).

- Fix default deactivation energy of TPU in `C3` (`D_TPU` was 20.18e3 J/mol instead of 201.8e3 J/mol as in `C3Q`).

- The unitful models (`C3Q` and `C4Q`) now accept the leaf temperature in any temperature unit (e.g., °C) and always return CO2 assimilation in μmol/m^2/s and stomatal conductance in mol/m^2/s, independently of the units used for inputs and parameters.

- `energybalance`, `solve_energy_balance`, `transpiration` and `gb` now accept temperatures with units in any temperature unit (e.g., °C). Leaf temperature returned by `solve_energy_balance` is always in K.

- `solve_energy_balance` searches leaf temperature within ±20 K of air temperature (was ±10 K, which failed under high irradiance) and gains a `verbose` keyword argument (default `false`). Previously the version without units always printed the trace of the root solver.

- Use a ratio of 1.6 between stomatal conductance to water vapour and CO2 everywhere (`energybalance` used 1.56, so the energy balance will change slightly).

- Fix `C4` and `C4Q` returning a wrong CO2 assimilation, or failing with a `DomainError`, under some conditions (mainly high VPD, low boundary layer conductance or high temperature).

- Fix the stomatal conductance returned by `C3`, `C3Q`, `C4` and `C4Q`, which ignored the boundary layer conductance. CO2 assimilation does not change, but stomatal conductance, transpiration and the energy balance do.

- With units, `transpiration` and `solve_energy_balance` now always return transpiration in mol/m^2/s (the units used to depend on the inputs, e.g., mol Pa m^-2 kPa^-1 s^-1).

- Fix units and descriptions in the docstrings of `C3`, `C3Q`, `C4`, `C4Q` and `solve_energy_balance`.

- Update the README (the leaf angle of `gbAngle` is in degrees, add the Growth module and the use of temperatures in °C).

- Add tests that compare the plain and unitful versions of the C3 and C4 models across a wide range of conditions (including leaf temperatures other than 25 °C), check that default parameters agree between both versions and have plausible magnitudes, and check that results do not depend on the units used for inputs and parameters.

- Add tests that check the C3 and C4 models against an independent numerical solution, for default and random parameters across a wide range of conditions.

# Ecophys 0.1.2 (2026-06-17)

Bug fixes and improve test suite (output will change gs when using both C3 adn C4 models, no changes to API).

- Switch to solving for Ci and then calculate gs inside the analytical functions of C3 and C4 photosynthesis instead of solving for gs directly (this was causing wrong values of gs).

- Add a bunch of tests to better verify several properties of response curves of CO2 assimilation and stomatal conductance.