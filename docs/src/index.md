# SpectrumBase.jl

Utilities for interfacing with astronomical spectra and synthetic spectra libraries.

```@contents
Pages = ["index.md", "spectrum.md", "transforms.md"]
```

## Installation

From the REPL, press `]` to enter Pkg mode

```julia-repl
pkg> add https://github.com/JuliaAstro/SpectrumBase.jl

julia> using SpectrumBase
```

## Quick Start

Here is a quick demo of some of our features.

### Spectrum construction

```@example quickstart
using SpectrumBase, FITSIO, Unitful, UnitfulAstro, CairoMakie, Downloads

#fname = Downloads.download("https://dr14.sdss.org/optical/spectrum/view/data/format=fits/spec=lite?plateid=1323&mjd=52797&fiberid=12", "sdss.fits")
f = FITS(joinpath(pkgdir(SpectrumBase), "docs", "sdss.fits"))

wave = (10 .^ read(f[2], "loglam"))u"angstrom"

flux = (read(f[2], "flux") .* 1e-17)u"erg/s/cm^2/angstrom"

spec = spectrum(wave, flux)

# Makie v0.24 puts units in the tick labels, so we hide them there and add them to
# the axis labels by hand. Makie v0.25 will do this automatically once released.
plot(spec; axis = (
    dim1_conversion = Makie.UnitfulConversion(u"angstrom"; units_in_label = false),
    dim2_conversion = Makie.UnitfulConversion(u"erg/s/cm^2/angstrom"; units_in_label = false),
    xlabel = "Wavelength (Å)",
    ylabel = "Flux density (erg s⁻¹ cm⁻² Å⁻¹)",
))
```

For constructing higher dimensional spectra, e.g., for echelle or IFU spectra, see the docstrings for [`EchelleSpectrum`](@ref) and [`IFUSpectrum`](@ref), respectively.

## Citation

If you found this software or any derivative work useful in your academic work, I ask that you please cite the code.

```
@misc{SpectrumBase.jl,
  author = {Miles Lucas and contributors},
  title  = {SpectrumBase.jl: Utilities for interfacing with astronomical spectra},
  url    = {https://github.com/JuliaAstro/SpectrumBase.jl},
  year   = {2024}
}
```

## Contributing

Please see [Contributing](@ref contrib) for information on contributing and extending SpectrumBase.jl.
