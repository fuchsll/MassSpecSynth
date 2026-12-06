using Test
using CSV
using DataFrames
using HDF5
using MassSpecSynth   # exports save_spectrum_h5, load_spectrum_h5, peaks_dataframe, save_peaks_csv

@testset "DataExport" begin
    mz_bins          = collect(1.0:200.0)
    total_spectrum   = rand(200)
    peak_positions   = [20.0, 55.0, 90.0, 130.0, 170.0]
    peak_intensities = [1.0, 2.5, 0.7, 3.1, 1.8]

    mktempdir() do dir
        h5file  = joinpath(dir, "spectrum.h5")
        csvfile = joinpath(dir, "peaks.csv")

        @testset "HDF5 input validation" begin
            @test_throws DimensionMismatch save_spectrum_h5(
                h5file; mz_bins, total_spectrum=rand(199),
                peak_positions, peak_intensities)
            @test_throws DimensionMismatch save_spectrum_h5(
                h5file; mz_bins, total_spectrum,
                peak_positions, peak_intensities=peak_intensities[1:end-1])
        end

        @testset "HDF5 write/read" begin
            save_spectrum_h5(h5file; mz_bins, total_spectrum,
                             peak_positions, peak_intensities)
            @test isfile(h5file)
            @test HDF5.ishdf5(h5file)

            d = load_spectrum_h5(h5file)
            @test d.mz_bins == mz_bins
            @test d.total_spectrum == total_spectrum
            @test d.peak_positions == peak_positions      # positions identical
            @test d.peak_intensities == peak_intensities  # amplitudes identical
        end

        @testset "DataFrame" begin
            df = peaks_dataframe(peak_positions, peak_intensities)
            @test nrow(df) == length(peak_positions)
            @test "peak_position" in names(df)
            @test "amplitude" in names(df)
            @test_throws DimensionMismatch peaks_dataframe([1.0, 2.0], [1.0])
        end

        @testset "CSV" begin
            df = peaks_dataframe(peak_positions, peak_intensities)
            save_peaks_csv(csvfile, df)
            @test isfile(csvfile)
            @test startswith(readline(csvfile), "#")
            df2 = CSV.read(csvfile, DataFrame; comment = "#")
            @test df2.peak_position == df.peak_position
            @test df2.amplitude ≈ df.amplitude
        end
    end
end
