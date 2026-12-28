# Spectrum

Here we will go over the different spectral types and how we use them.

## Types

SpectrumBase are defined as possible subtypes of `AbstractSpectrum`. You can use these directly for construction, or use the catch-all [`spectrum`](@ref) function, which is preferred.

```@docs
SpectrumBase.AbstractSpectrum
SpectrumBase.Spectrum
SpectrumBase.SingleSpectrum
SpectrumBase.EchelleSpectrum
SpectrumBase.IFUSpectrum
SpectrumBase.BinnedSpectrum
```

## Constructors

```@docs
SpectrumBase.spectrum
```


## Basic operations

For more advanced transformations, see [Transformations](@ref)

### Getters
```@docs
SpectrumBase.spectral_axis(::AbstractSpectrum)
SpectrumBase.flux_axis(::AbstractSpectrum)
SpectrumBase.meta(::AbstractSpectrum)
```

### Array interface

| Function                           |
|:-----------------------------------|
| `Base.argmax(::AbstractSpectrum)`  |
| `Base.argmin(::AbstractSpectrum)`  |
| `Base.eltype(::AbstractSpectrum)`  |
| `Base.findmax(::AbstractSpectrum)` |
| `Base.findmin(::AbstractSpectrum)` |
| `Base.iterate(::AbstractSpectrum)` |
| `Base.length(::AbstractSpectrum)`  |
| `Base.maximum(::AbstractSpectrum)` |
| `Base.minimum(::AbstractSpectrum)` |
| `Base.size(::AbstractSpectrum)`    |

### Arithmetic

Scalar and vector arithmetic keep the spectral axis and operate on the flux axis.
Arithmetic between two spectra requires identical spectral axes; otherwise an
`ArgumentError` is thrown. Resample onto a common grid first if the axes differ.

| Function                                            |
|:----------------------------------------------------|
| `+(::AbstractSpectrum, A)`                          |
| `-(::AbstractSpectrum, A)`                          |
| `*(::AbstractSpectrum, A)`                          |
| `/(::AbstractSpectrum, A)`                          |
| `+(::AbstractSpectrum, ::AbstractSpectrum)`          |
| `-(::AbstractSpectrum, ::AbstractSpectrum)`          |
| `*(::AbstractSpectrum, ::AbstractSpectrum)`          |
| `/(::AbstractSpectrum, ::AbstractSpectrum)`          |
| `Base.(==)(::AbstractSpectrum, ::AbstractSpectrum)` |

## Unitful helpers

Loading [Unitful.jl](https://github.com/PainterQubits/Unitful.jl) activates an
extension that lets spectra carry units and adds the following helpers.

```@docs
Unitful.unit
Unitful.ustrip
```

## DynamicQuantities helpers

Loading [DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl)
activates an analogous extension. Since DynamicQuantities has no unit objects,
the `unit` helper is replaced by a `dimension` one.

```@docs
DynamicQuantities.ustrip
DynamicQuantities.dimension
```

## Utilities

```@docs
SpectrumBase.blackbody
```

## Plotting

Plotting is provided by a [Makie.jl](https://docs.makie.org) package extension, loaded with any Makie backend. `plot(spec)` works for every spectrum type, as shown below. Unitful and DynamicQuantities axes keep their units; see the [Quick Start](@ref) for showing them in the axis labels.

A `SingleSpectrum` is drawn as a step plot centered on each flux value (pass `step` to change this). It also works with other point-based plots, such as `lines` and `scatter`:

```@example
using CairoMakie, SpectrumBase

wave = range(1e3, 5e4, length=100)
spec = blackbody(wave, 2000)

plot(spec)
```

Flux uncertainties from [Measurements.jl](https://github.com/JuliaPhysics/Measurements.jl) can be drawn with `errorbars(spec)` or `band(spec)`. A `BinnedSpectrum` gets them at its bin centers, and an `EchelleSpectrum` order by order (`for order in spec`). Makie v0.24 can't draw a `band` with units, so plot `ustrip(spec)` for one:

```@example
using CairoMakie, SpectrumBase, Measurements

wave = range(6540, 6590, length = 40)
flux = @. (1 + 5 * exp(-((wave - 6563) / 5)^2)) ± 0.3
spec = spectrum(wave, flux)

fig, ax, p = band(spec; color = (:gray, 0.3))
plot!(ax, spec)
errorbars!(ax, spec)
fig
```

Each order (column) of an `EchelleSpectrum` gets its own color and legend label:

```@example
using CairoMakie, SpectrumBase

# Three overlapping orders, each with a blaze-shaped falloff toward its edges
pixels = range(0, 1, length = 200)
wave = [4000 + 900 * (order - 1) + 1000 * x for x in pixels, order in 1:3]
flux = @. sin(π * pixels)^2 * (4000 / wave)^2
spec = spectrum(wave, flux)

fig, ax, p = plot(spec)
axislegend(ax)
fig
```

A `BinnedSpectrum` is drawn as a histogram outline over its bin edges, broken across any gaps between bins:

```@example
using CairoMakie, SpectrumBase

# A power law in 0.5 keV bins, with no bins from 5 to 6 keV
lo = [0.5:0.5:4.5; 6.0:0.5:9.5]
spec = spectrum([lo lo .+ 0.5], @. 100 * lo^-1.5)

plot(spec; axis = (xlabel = "Energy (keV)", ylabel = "Flux"))
```

An `IFUSpectrum` is drawn as an image of its flux summed over the spectral axis. Index it for a single slice (`spec[i]`, a matrix) or spaxel (`spec[:, i, j]`, a `SingleSpectrum`):

```@example
using CairoMakie, SpectrumBase

# Continuum plus an emission line, both brightest at the center of a 21×21 field
wave = range(6500, 6600, length = 100)
flux = [exp(-((i - 11)^2 + (j - 11)^2) / 20) * (1 + 5 * exp(-((w - 6563) / 5)^2))
        for w in wave, i in 1:21, j in 1:21]
spec = spectrum(wave, flux)

fig = Figure(size = (800, 350))
plot(fig[1, 1], spec; axis = (aspect = DataAspect(), title = "Summed flux"))
plot(fig[1, 2], spec[:, 11, 11]; axis = (title = "Central spaxel",))
fig
```

## Index

```@index
Pages = ["spectrum.md"]
```
