import DynamicQuantities as DQ
using Makie: Makie
using SpectrumBase: SingleSpectrum, BinnedSpectrum, EchelleSpectrum, IFUSpectrum, redshift, redshift!, doppler_shift, doppler_shift!, blackbody

# DynamicQuantities normalizes to SI base units, so `angstrom` and `keV` are
# stored as their SI-base values; `DQ.ustrip` returns those base-unit numbers.
Å = DQ.u"angstrom"
keV = DQ.Constants.keV
Wm2 = DQ.u"W/m^2"

@testset "DynamicQuantities extension" begin
    @testset "spectrum constructor" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        flux = ones(10) .* Wm2
        spec = spectrum(wave, flux)
        @test spec isa SingleSpectrum

        # energy and frequency axes are also accepted
        energy = collect(range(1.0, 5.0, length = 10)) .* keV
        @test spectrum(energy, flux) isa SingleSpectrum
        freq = collect(range(1.0, 5.0, length = 10)) .* DQ.u"THz"
        @test spectrum(freq, flux) isa SingleSpectrum

        # bin edges
        @test spectrum([1.0 2.0; 2.0 3.0] .* keV, [1.0, 2.0] .* Wm2) isa BinnedSpectrum

        # a non-wavelength/frequency/energy axis is rejected
        bad = collect(range(1.0, 10.0, length = 10)) .* DQ.u"s"
        @test_throws AssertionError spectrum(bad, flux)

        # IFU cubes
        @test spectrum(wave, ones(10, 4, 3) .* Wm2) isa IFUSpectrum
        @test_throws AssertionError spectrum(bad, ones(10, 4, 3) .* Wm2)
    end

    @testset "Wavelength axis stretches" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        spec = spectrum(wave, ones(10) .* Wm2)

        shifted = @inferred redshift(spec, 0.5)
        @test all(spectral_axis(shifted) .≈ wave .* 1.5)
        @test flux_axis(shifted) == flux_axis(spec)

        # roundtrip
        @test all(spectral_axis(redshift(shifted, -1 / 3)) .≈ wave)
    end

    @testset "Energy axis compresses" begin
        energy = collect(range(1.0, 5.0, length = 10)) .* keV
        spec = spectrum(energy, ones(10) .* Wm2)

        shifted = @inferred redshift(spec, 0.5)
        @test all(spectral_axis(shifted) .≈ energy ./ 1.5)
        @test all(spectral_axis(redshift(shifted, -1 / 3)) .≈ energy)
    end

    @testset "Frequency axis compresses" begin
        freq = collect(range(1.0, 5.0, length = 10)) .* DQ.u"THz"
        spec = spectrum(freq, ones(10) .* Wm2)

        shifted = @inferred redshift(spec, 0.5)
        @test all(spectral_axis(shifted) .≈ freq ./ 1.5)
    end

    @testset "redshift in-place" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        spec = spectrum(wave, ones(10) .* Wm2)
        expected = spectral_axis(spec) .* 1.5
        result = @inferred redshift!(spec, 0.5)
        @test result === spec
        @test all(spectral_axis(spec) .≈ expected)
    end

    @testset "Doppler shift" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        spec = spectrum(wave, ones(10) .* Wm2)

        # bare Real velocity is km/s, as in the numeric core
        v = 100.0
        @test all(spectral_axis(doppler_shift(spec, v)) .≈ wave .* (1 + v / C_KMPS))

        # DynamicQuantities velocity honors its own units
        vq = 100.0 * DQ.u"km/s"
        β = 1e5 / C_MPS
        @test all(spectral_axis(doppler_shift(spec, vq)) .≈ wave .* (1 + β))

        shifted_rel = doppler_shift(spec, vq; relativistic = true)
        @test all(spectral_axis(shifted_rel) .≈ wave .* sqrt((1 + β) / (1 - β)))

        # superluminal is rejected in the relativistic case
        @test_throws DomainError doppler_shift(spec, DQ.Constants.c; relativistic = true)

        # symbolic units expand before the ratio
        @test all(spectral_axis(doppler_shift(spec, 100.0 * DQ.us"km/s")) .≈ wave .* (1 + β))

        # a non-velocity is rejected, not silently treated as km/s
        @test_throws DQ.DimensionError doppler_shift(spec, 100.0 * DQ.u"km")
        @test_throws DQ.DimensionError doppler_shift(spec, 100.0 * DQ.us"km")
    end

    @testset "arithmetic" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        s = spectrum(wave, 2 .* ones(10) .* Wm2)
        o = spectrum(wave, ones(10) .* Wm2)

        # the ratio keeps flux units
        @test all(flux_axis(s / o) .≈ 2 .* Wm2)
        @test all(flux_axis(s * 2) .≈ 4 .* Wm2)
        @test all(flux_axis(s - o) .≈ Wm2)
    end

    @testset "ustrip and dimension" begin
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        spec = spectrum(wave, ones(10) .* Wm2)

        stripped = DQ.ustrip(spec)
        @test eltype(spectral_axis(stripped)) <: Real
        @test spectral_axis(stripped) ≈ DQ.ustrip.(wave)

        w_dim, f_dim = DQ.dimension(spec)
        @test w_dim == DQ.dimension(DQ.u"m")
        @test f_dim == DQ.dimension(Wm2)

        # symbolic units strip to the same SI base values
        sym = spectrum(collect(range(4000.0, 8000.0, length = 10)) .* DQ.us"angstrom", ones(10) .* DQ.us"W/m^2")
        sym_stripped = DQ.ustrip(sym)
        @test spectral_axis(sym_stripped) ≈ spectral_axis(stripped)
        @test flux_axis(sym_stripped) ≈ flux_axis(stripped)
        @test DQ.dimension(sym) == DQ.dimension(spec)
    end

    @testset "plotting" begin
        # Makie's DynamicQuantities conversion defaults to SI units
        wave = collect(range(4000.0, 8000.0, length = 10)) .* Å
        fig, ax, p = Makie.plot(spectrum(wave, (ones(10) .± 0.1) .* Wm2))
        @test only(p.plots) isa Makie.Stairs
        @test ax.dim1_conversion[] isa Makie.DQConversion
        @test first.(p[1][]) ≈ DQ.ustrip.(wave)
        @test last.(p[1][]) ≈ ones(10)

        fig, ax, p = Makie.errorbars(spectrum(wave, (ones(10) .± 0.1) .* Wm2))
        @test last.(Tuple.(p[1][])) ≈ fill(0.1, 10)

        ewave = reshape(wave, 5, 2)
        espec = spectrum(ewave, ones(5, 2) .* Wm2)
        @test espec isa EchelleSpectrum
        fig, ax, p = Makie.plot(espec)
        @test length(p.plots) == 2
        @test first.(p.plots[2][1][]) ≈ DQ.ustrip.(ewave[:, 2])

        bspec = spectrum([1.0 2.0; 2.0 3.0] .* keV, [1.0, 2.0] .* Wm2)
        fig, ax, p = Makie.plot(bspec)
        @test p isa Makie.Lines
        @test first.(p[1][]) ≈ DQ.ustrip.([1.0, 2.0, 2.0, 3.0] .* keV)

        cube = reshape(collect(1.0:60.0), 5, 4, 3)
        fig, ax, p = Makie.plot(spectrum(wave[1:5], cube .* DQ.us"erg/s"))
        @test p isa Makie.Heatmap
        @test p[3][] ≈ dropdims(sum(cube; dims = 1); dims = 1)
    end

    @testset "blackbody" begin
        wave = collect(range(1.0, 3.0, length = 10)) .* DQ.u"μm"
        bb = blackbody(wave, 2000.0 * DQ.u"K")
        @test bb isa SingleSpectrum
        @test spectral_axis(bb) == wave
        @test all(DQ.ustrip.(flux_axis(bb)) .> 0)
        @test bb.T == 2000.0 * DQ.u"K"
    end
end
