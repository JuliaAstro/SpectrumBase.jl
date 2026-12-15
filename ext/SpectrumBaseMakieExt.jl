module SpectrumBaseMakieExt

using SpectrumBase: SingleSpectrum, EchelleSpectrum, BinnedSpectrum, IFUSpectrum, spectral_axis, flux_axis
using Makie: Makie
using Measurements: Measurements

# TODO(Makie v0.25): widen the Makie compat once DustExtinction.jl (#102) and
# Measurements.jl's Makie extension allow it, then:
# - `band` supports units (`argument_dims`): check `band(spec)` with units and drop the
#   "can't draw a `band` with units" caveats here and in docs/src/spectrum.md.
# - Axes put units in their labels and `UnitfulConversion` loses `units_in_label`: the
#   quick start in docs/src/index.md can drop its `dim*_conversion`s for plain labels.
# - Units are no longer rescaled (e.g. to kÅ), so `UNIT_AXIS` in test/plotting.jl can go.

# Axes are passed through as-is: Makie converts Unitful/DynamicQuantities units, and
# Measurements.jl's Makie extension handles uncertainties in point-based plots.

# `plot(spec)` draws a step plot centered on each flux value, so it lines up with
# `errorbars` and `band`. A recipe is needed to change the `stairs` default.
Makie.@recipe SpectrumStairs begin
    "Step style passed to `stairs`; `:center` treats each value as a pixel center."
    step = :center
    Makie.documented_attributes(Makie.Lines)...
end

Makie.conversion_trait(::Type{<:SpectrumStairs}) = Makie.PointBased()

function Makie.plot!(p::SpectrumStairs)
    Makie.stairs!(p, Makie.shared_attributes(p, Makie.Stairs), p[1])
    return p
end

Makie.plottype(::SingleSpectrum) = SpectrumStairs

# Expanding (rather than converting) runs before Makie's unit conversions, so any
# point-based plot (`stairs`, `lines`, `scatter`, ...) works, even on an axis that
# already has units. `errorbars` and `band` (no conversion trait) get the same axes,
# so Measurements.jl draws the flux uncertainties. Makie v0.24 can't draw a `band`
# with units.
Makie.expand_dimensions(::Union{Makie.PointBased, Makie.NoConversion}, spec::SingleSpectrum) =
    (spectral_axis(spec), flux_axis(spec))

# `plot(spec)` draws one labeled step plot per order (column, as in `spec[i]`).
function Makie.convert_arguments(::Type{<:Makie.Plot{Makie.plot}}, spec::EchelleSpectrum)
    wave, flux = spectral_axis(spec), flux_axis(spec)
    colors = Makie.wong_colors()
    return map(axes(wave, 2)) do i
        Makie.SpecApi.Stairs(wave[:, i], flux[:, i]; step = :center, color = colors[mod1(i, end)], label = "Order $i")
    end
end

# `plot(spec)` draws a histogram outline over the bin edges.
Makie.plottype(::BinnedSpectrum) = Makie.Lines

# Each bin is a flat segment between its edges. Adjacent bins join with a vertical
# step, and a NaN breaks the line across any gap between bins.
function Makie.expand_dimensions(::Makie.PointBased, spec::BinnedSpectrum)
    lo, hi = float.(spectral_axis(spec)[:, 1]), float.(spectral_axis(spec)[:, 2])
    flux = float.(flux_axis(spec))
    x, y = similar(lo, 0), similar(flux, 0)
    for i in eachindex(flux)
        if i > firstindex(flux) && lo[i] != hi[i - 1]
            push!(x, NaN * oneunit(lo[i]))
            push!(y, NaN * oneunit(flux[i]))
        end
        push!(x, lo[i], hi[i])
        push!(y, flux[i], flux[i])
    end
    return x, y
end

# `errorbars` and `band` are placed at the bin centers.
function Makie.expand_dimensions(::Makie.NoConversion, spec::BinnedSpectrum)
    edges = spectral_axis(spec)
    return (edges[:, 1] .+ edges[:, 2]) ./ 2, flux_axis(spec)
end

# `plot(spec)` draws an image of the flux summed over the spectral axis.
Makie.plottype(::IFUSpectrum) = Makie.Heatmap

# Colors take neither units nor uncertainties, so use plain nominal values in each
# value's own units.
_number(x) = (v = Measurements.value(x); convert(Float64, v / oneunit(v)))

function Makie.expand_dimensions(trait::Union{Makie.CellGrid, Makie.VertexGrid}, spec::IFUSpectrum)
    image = dropdims(sum(_number.(flux_axis(spec)); dims = 1); dims = 1)
    return Makie.expand_dimensions(trait, image)
end

end # module
