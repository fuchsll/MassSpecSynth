using Test
using Random
using MassSpecSynth

include("test_dataexport.jl")

@testset "MassSpecSynth" begin
    N, M, sigma = 5, 200, 4.0
    mz = collect(1.0:M)
    rng = Xoshiro(1)
    mu = draw_peak_positions(rng, N, M)
    A = 0.5 .+ rand(rng, N)

    @testset "input validation" begin
        @test_throws ArgumentError draw_peak_positions(rng, 0, M)
        @test_throws ArgumentError draw_peak_positions(rng, 20, 30; margin=5, min_sep=10)
        @test_throws ArgumentError generate_spectra(mz, mu, A, 0.0)
        @test_throws ArgumentError generate_spectra(mz, mu, A, sigma; noise=-0.1)
        @test_throws ArgumentError G(mz, mu, 0.0)
        @test_throws DimensionMismatch generate_spectra(mz, mu, A[1:end-1], sigma)
    end

    @testset "peak placement" begin
        positions = draw_peak_positions(rng, N, M; margin=10, min_sep=12)
        @test all((10 .<= positions) .& (positions .<= M - 10))
        @test all(diff(sort(positions)) .>= 12)
    end

    @testset "shapes" begin
        spectra = generate_spectra(mz, mu, A, sigma; noise = 0.01, rng = rng)
        @test size(spectra) == (N, M)
        @test size(total_spectrum(spectra)) == (1, M)
        @test size(G(mz, mu, sigma)) == (M, N)
    end

    @testset "total spectrum = sum over compounds" begin
        spectra = generate_spectra(mz, mu, A, sigma; noise = 0.05, rng = rng)
        @test total_spectrum(spectra) ≈ sum(spectra, dims = 1)
    end

    @testset "peak maximum" begin
        spectra = generate_spectra(mz, [100.0], [2.0], sigma)
        @test argmax(vec(spectra)) == 100
        @test maximum(spectra) ≈ 2.0
    end

    @testset "noise-free recovery" begin
        spectra = generate_spectra(mz, mu, A, sigma)          # noise = 0
        total = total_spectrum(spectra)
        A_est = estimate_amplitudes(mz, mu, sigma, total)
        @test A_est ≈ A atol = 1e-8
        @test reconstruct(mz, mu, sigma, A_est) ≈ vec(total) atol = 1e-8
    end

    @testset "noisy recovery is still close" begin
        spectra = generate_spectra(mz, mu, A, sigma; noise = 0.02, rng = rng)
        A_est = estimate_amplitudes(mz, mu, sigma, total_spectrum(spectra))
        @test maximum(abs.(A_est .- A)) < 0.2
    end
end
