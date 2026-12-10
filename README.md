# Ecophys

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://virtualplantlab.com/stable/Ecophys/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://virtualplantlab.com/dev/Ecophys/)
[![CI](https://github.com/VirtualPlantLab/Ecophys.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/VirtualPlantLab/Ecophys.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/VirtualPlantLab/Ecophys.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/VirtualPlantLab/Ecophys.jl)
[![SciML Code Style](https://img.shields.io/static/v1?label=code%20style&message=SciML&color=9558b2&labelColor=389826)](https://github.com/SciML/SciMLStyle)
[![ColPrac: Contributor's Guide on Collaborative Practices for Community Packages](https://img.shields.io/badge/ColPrac-Contributor's%20Guide-blueviolet)](https://github.com/SciML/ColPrac)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![DOI](https://zenodo.org/badge/614768024.svg)](https://zenodo.org/doi/10.5281/zenodo.10256572)

**This package is still in development**

This package contains modules describing different ecophysiological functions of
plants, including leaf photosynthesis, stomatal conductance, transpiration, the
leaf energy balance and organ growth. They may be used as standalone or as a
component of a plant growth model.

## Installation

To install Ecophys.jl, you can use the following command:

```julia
] add Ecophys
```

Or, if you prefer the development version:

```julia
import Pkg
Pkg.add(url = "https://github.com/VirtualPlantLab/Ecophys.jl.git", rev = "master")
```

## Photosynthesis

The module Photosynthesis contains functions to calculate leaf CO2 assimilation
and stomatal conductance for C3 and C4 species, based on the work by [Yin & Struik (2009, NJAS)](https://www.tandfonline.com/doi/full/10.1016/j.njas.2009.07.001).
To create a model, use the corresponding function (`C3()` or `C4()`) and pass the
parameters as keyword arguments (they all have default values that correspond to Table 2 of the original publication):

```julia
using Ecophys
c3 = C3(Vcmax25 = 140.0)
c4 = C4(Vcmax25 = 140.0)
```

Each parameter is stored in the field with the same name (documented in the
docstrings, e.g., `?C3`). Read it with `c3.Vcmax25` and, since these models are
mutable, modify it in place with `c3.Vcmax25 = 150.0`.
To compute CO2 assimilation and stomatal conductance, use the `photosynthesis()` function,
passing the photosynthesis model and the environmental conditions as inputs (with
defaults):

```julia
A_c3, gs_c3  = photosynthesis(c3, PAR = 100.0)
A_c4, gs_c4  = photosynthesis(c4, PAR = 100.0)
```

It is also possible to work with physical units using the Unitful.jl package. In
such case, the functions `C3Q()` and `C4Q()` should be used to create the model but
now the parameters are stored as `Quantity` objects:

```julia
using Unitful.DefaultSymbols # import symbols for units
c3Q = C3Q(Vcmax25 = 140.0μmol/m^2/s)
c4Q = C4Q(Vcmax25 = 140.0μmol/m^2/s)
```

And the environmental conditions should be passed as `Quantity` objects (defaults
are updated accordingly, see Unitful.jl documentation for details on how to
create `Quantity` objects):

```julia
A_c3, gs_c3  = photosynthesis(c3Q, PAR = 100.0μmol/m^2/s)
A_c4, gs_c4  = photosynthesis(c4Q, PAR = 100.0μmol/m^2/s)
```

Temperatures may be given in any unit (e.g., °C) and the results are always
returned in μmol/m^2/s (CO2 assimilation) and mol/m^2/s (stomatal conductance to
CO2), whatever the units of the inputs:

```julia
A_c3, gs_c3  = photosynthesis(c3Q, PAR = 100.0μmol/m^2/s, Tleaf = 20.0°C)
```

Without units, the leaf temperature must be given in K (e.g., `Tleaf = 293.15`).

### Known stomatal conductance

By default, stomatal conductance is calculated with the stomatal conductance model
that is part of the photosynthesis model. Alternatively, the stomatal conductance to
water vapour may be given with the keyword argument `gsw` (in mol/m^2/s, e.g., when
it was measured or reduced by water stress). CO2 assimilation is then calculated for
that conductance, and the parameters of the stomatal conductance model (`gso`, `a1`
and `b1`) are ignored:

```julia
A_c3, gs_c3  = photosynthesis(c3, PAR = 1500.0, Tleaf = 300.0, gsw = 0.2)
A_c4, gs_c4  = photosynthesis(c4Q, PAR = 1500.0μmol/m^2/s, gsw = 150.0mmol/m^2/s)
```

The stomatal conductance returned is still the conductance to CO2 (i.e., `gsw/1.6`).
`gsw` must be positive.

## Leaf Energy Balance

Ecophys may also compute the leaf energy balance to couple photosynthesis,
transpiration and leaf temperature. In addition to the models of photosynthesis
and stomatal conductance mentioned in the above, additional models of boundary
layer conductance and leaf optical properties are required.

Currently, only a simple model of optical properties is available that defines
the leaf absorptance in PAR and NIR and its emissivity in the thermal domain.
This model is created using the `SimpleOptical()` function (defaults are provided):

```julia
using Ecophys
opt = SimpleOptical(αPAR = 0.80)
```

Two models to compute the boundary layer conductance are available. They differ
in the amount of information used regarding the geometry of the leaf. A simple
model only accounts for the leaf characteristic length and is the most common
approach (as before, a version that supports `Quantity` objects is also available):

```julia
gb_simple = simplegb(d = 0.1)
gb_simpleQ = simplegbQ(d = 0.1m)
```

The second model is more complex as it takes into account the aspect ratio (length/width) of
the leaf as well as its inclination angle (in degrees). It will also distinguish between the
boundary layer conductance of the front and back side of the leaf. This model
relies on unpublished equations fitted to the data reviewed by
[Schuepp (1993, New Phytol)](https://nph.onlinelibrary.wiley.com/doi/10.1111/j.1469-8137.1993.tb03898.x):

```julia
gb_angle = gbAngle(d = 0.1, ang = 45.0, ar = 0.1)
gb_angleQ = gbAngleQ(d = 0.1m, ang = 45.0, ar = 0.1)
```

The leaf energy balance is then computed using `solve_energy_balance()` which
will compute the leaf temperature that closes the energy balance as well as the
corresponding CO2 assimilation and transpiration (returned as a named tuple with
fields `Tleaf`, `A` and `Tr`). As for photosynthesis, the air temperature is given
in K without units, or in any temperature unit with units (leaf temperature is
always returned in K):

```julia
Tleaf, A, Tr = solve_energy_balance(c3; gb = gb_simple, opt = opt, PAR = 100.0, ws = 5.0, Tair = 293.15)
TleafQ, AQ, TrQ = solve_energy_balance(c3Q; gb = gb_angleQ, opt = opt, PAR = 100.0μmol/m^2/s, ws = 5.0m/s, Tair = 20.0°C)
```

The keyword argument `gsw` is also accepted by `solve_energy_balance()`. Leaf
temperature and transpiration are then calculated with the given stomatal
conductance, and CO2 assimilation at the resulting leaf temperature. This allows
calculating the effect of water stress on leaf temperature and photosynthesis (as
in Supplementary Material S3 of Yin & Struik, 2017):

```julia
Tleaf, A, Tr = solve_energy_balance(c3; gb = gb_simple, opt = opt, PAR = 1500.0, ws = 5.0, Tair = 298.15, gsw = 0.05)
```

Use `verbose = true` to print the progress of the algorithm that searches for
the leaf temperature.

## Growth

The module Growth contains functions to calculate the potential growth rate of
an organ as a function of thermal time, using the sigmoid model of
[Yin et al. (2003, Ann Bot)](https://doi.org/10.1093/aob/mcg029), and the
construction costs of new dry matter (assimilate requirement, CO2 production and
carbon content) from its biochemical composition, following
[Penning de Vries & van Laar (1982)](https://edepot.wur.nl/172216). The parameters of an organ are stored with `Organ()` (or `OrganQ()`
with units):

```julia
organ = Organ(tt = 40.0, wmax = 0.1) # Thermal time (°C d) and maximum weight (g)
GR = compute_potential_GR(organ)     # Potential growth rate (g/(°C d))
costs = compute_ASRQ(organ.f)        # Growth costs from the composition of the organ
```

The growth rate is per unit of thermal time, so multiply it by the daily
increase in thermal time to obtain a daily growth rate. With units, thermal time
is expressed in K d (equivalent to °C d, as Unitful.jl does not allow
multiplying °C by a time):

```julia
using Unitful
organQ = OrganQ(tt = 40.0u"K*d", wmax = 0.1u"g")
GRQ = compute_potential_GR(organQ)   # Potential growth rate (g/(K d))
```
