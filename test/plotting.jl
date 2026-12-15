using Makie: Makie

# A plot's point coordinates, after Makie's unit conversions.
_xy(p) = (first.(p[1][]), last.(p[1][]))

# Fix the axis units so the expected values don't depend on Makie's unit choice.
const Å, FLAM = u"angstrom", u"erg/s/cm^2/angstrom"
const UNIT_AXIS = (dim1_conversion = Makie.UnitfulConversion(Å), dim2_conversion = Makie.UnitfulConversion(FLAM))

@testset "Plotting - Single" begin
    wave = range(1e4, 3e4, length = 1000)
    sigma = 0.1 .* sin.(wave)
    T = 6700
    flux = @. 1e14 / (wave^5 * (exp(1 / (wave * T)) - 1)) ± sigma
    spec = spectrum(wave, flux)

    # a step plot centered on each value, with attributes passed through
    fig, ax, p = Makie.plot(spec; color = :red)
    steps = only(p.plots)
    @test steps isa Makie.Stairs
    @test steps.step[] == :center
    @test steps.color[] == :red
    @test Makie.plot(spec; step = :post).plot.plots[1].step[] == :post
    @test all(_xy(p) .≈ (wave, Measurements.value.(flux)))

    # any point-based plot works
    @test Makie.lines(spec).plot isa Makie.Lines
    @test Makie.scatter!(ax, spec) isa Makie.Scatter

    # Unitful axes go through Makie's unit conversions
    uspec = spectrum(wave * Å, flux * FLAM)
    @test Makie.plot(uspec).axis.dim1_conversion[] isa Makie.UnitfulConversion
    fig, ax, p = Makie.plot(uspec; axis = UNIT_AXIS)
    @test all(_xy(p) .≈ (wave, Measurements.value.(flux)))

    # including onto an axis that already has units
    @test Makie.lines!(ax, uspec) isa Makie.Lines
end

@testset "Plotting - Echelle" begin
    n_orders = 10
    wave = reshape(range(100, 1e4, length=1000), 100, n_orders)
    flux = ones(100, n_orders) .* (1:n_orders)'
    spec = spectrum(wave, flux, name = "Test Echelle Spectrum")

    fig, ax, p = Makie.plot(spec)
    orders = p.plots
    @test p isa Makie.PlotList
    @test length(orders) == n_orders
    @test all(o -> o isa Makie.Stairs && o.step[] == :center, orders)
    @test [o.label[] for o in orders] == ["Order $i" for i in 1:n_orders]
    @test orders[1].color[] != orders[2].color[]
    # orders are columns, matching `spec[i]`
    @test all(i -> all(_xy(orders[i]) .≈ (spectral_axis(spec[i]), flux_axis(spec[i]))), 1:n_orders)

    # Unitful axes and uncertainties
    uspec = spectrum(wave * Å, (flux .± 0.1) * FLAM)
    fig, ax, p = Makie.plot(uspec; axis = UNIT_AXIS)
    @test all(_xy(p.plots[2]) .≈ (wave[:, 2], flux[:, 2]))
end

@testset "Plotting - Binned" begin
    edges = [1.0 2.0; 2.0 3.0; 4.0 5.0]  # gap between the last two bins
    flux = [10.0, 20.0, 30.0]
    spec = spectrum(edges, flux)

    # a histogram outline, broken across the gap
    fig, ax, p = Makie.plot(spec)
    @test p isa Makie.Lines
    @test isequal(_xy(p), ([1, 2, 2, 3, NaN, 4, 5], [10, 10, 20, 20, NaN, 30, 30]))

    # Unitful axes and uncertainties
    uspec = spectrum(edges * Å, (flux .± 1) * FLAM)
    fig, ax, p = Makie.plot(uspec; axis = UNIT_AXIS)
    @test isequal(_xy(p), ([1, 2, 2, 3, NaN, 4, 5], [10, 10, 20, 20, NaN, 30, 30]))
    @test Makie.lines!(ax, uspec) isa Makie.Lines
end

@testset "Plotting - IFU" begin
    wave = range(1e4, 2e4, length = 5)
    flux = reshape(collect(1.0:60.0), 5, 4, 3)
    image = dropdims(sum(flux; dims = 1); dims = 1)

    # an image of the flux summed over the spectral axis
    fig, ax, p = Makie.plot(spectrum(wave, flux))
    @test p isa Makie.Heatmap
    @test p[3][] ≈ image
    @test Makie.contour!(ax, spectrum(wave, flux)) isa Makie.Contour

    # units and uncertainties are stripped from the color values
    uspec = spectrum(wave * Å, (flux .± 0.1) * FLAM)
    @test Makie.plot(uspec).plot[3][] ≈ image
end

@testset "Plotting - Uncertainties" begin
    wave = [1.0, 2.0, 3.0]
    flux = [10.0, 20.0, 30.0] .± [1.0, 2.0, 3.0]
    expected = [(1.0, 10.0, 1.0, 1.0), (2.0, 20.0, 2.0, 2.0), (3.0, 30.0, 3.0, 3.0)]
    spec = spectrum(wave, flux)

    fig, ax, p = Makie.errorbars(spec)
    @test p isa Makie.Errorbars
    @test Tuple.(p[1][]) == expected

    fig, ax, p = Makie.band(spec)
    @test p isa Makie.Band
    @test last.(p[1][]) ≈ [9, 18, 27] && last.(p[2][]) ≈ [11, 22, 33]

    # Unitful errorbars, including onto an axis that already has units
    fig, ax, p = Makie.plot(spectrum(wave * Å, flux * FLAM); axis = UNIT_AXIS)
    @test Tuple.(Makie.errorbars!(ax, spectrum(wave * Å, flux * FLAM))[1][]) == expected

    # binned spectra at their bin centers
    fig, ax, p = Makie.errorbars(spectrum([0.0 2.0; 2.0 4.0; 4.0 6.0], flux))
    @test first.(Tuple.(p[1][])) == [1.0, 3.0, 5.0]

    # echelle spectra order by order
    espec = spectrum([wave wave .+ 3], [flux flux])
    fig, ax, p = Makie.plot(espec)
    @test all(order -> Makie.errorbars!(ax, order) isa Makie.Errorbars, espec)
end
