# Homework 5: synthetic mass spectrum, one run per noise level.
#
# For every noise level the script simulates the spectra, recovers the amplitudes
# and writes, into the folder `output/` next to `src/`:
#     homework5_noise<level>.png   figure with three panels
#     spectrum_noise<level>.h5     HDF5 file (m/z axis, total spectrum, peaks)
#     peaks_noise<level>.csv       peak table (position, estimated amplitude)


using Random
using Plots
using MassSpecSynth

N     = 5      # compounds, one Gaussian peak each
M     = 200    # m/z bins
sigma = 4.0
noise_levels = [0.0, 0.02, 0.1, 0.5] 

outdir = mkpath(normpath(joinpath(@__DIR__, "..", "output")))
mz = collect(1.0:M)

# Positions and true amplitudes are drawn once, so that all noise levels are
# compared on exactly the same compounds. Only the noise differs.
rng = Xoshiro(42)
mu  = draw_peak_positions(rng, N, M)
A   = 0.5 .+ rand(rng, N)
println("true A = ", round.(A, digits = 3))

for noise in noise_levels
    tag = "noise$(noise)"
    println("\n=== noise = $noise ===")

    # A fresh generator with the same seed gives the same noise pattern for every
    # level, scaled by `noise`.
    spectra = generate_spectra(mz, mu, A, sigma; noise = noise, rng = Xoshiro(1))
    total   = total_spectrum(spectra)

    Gm            = G(mz, mu, sigma)
    A_est         = Gm \ vec(total)
    reconstructed = Gm * A_est

    println("estimated A = ", round.(A_est, digits = 3))
    println("max |A_est - A| = ", round(maximum(abs.(A_est .- A)), digits = 3))

    h5file  = joinpath(outdir, "spectrum_$(tag).h5")
    csvfile = joinpath(outdir, "peaks_$(tag).csv")

    save_spectrum_h5(h5file; mz_bins = mz, total_spectrum = vec(total),
                     peak_positions = mu, peak_intensities = A_est)

    # Read the file back to make sure nothing was lost in the round trip.
    d = load_spectrum_h5(h5file)
    @assert d.mz_bins == mz
    @assert d.total_spectrum == vec(total)
    @assert d.peak_positions == mu
    @assert d.peak_intensities == A_est

    save_peaks_csv(csvfile, peaks_dataframe(mu, A_est))

    # Plots.jl draws one line per column, hence the transpose of `spectra`.
    labels = reshape(["compound $i" for i in 1:N], 1, :)

    p1 = plot(mz, spectra', label = labels, alpha = 0.6,
              xlabel = "m/z bin", ylabel = "intensity",
              title = "Individual compounds (noise = $noise)")

    p2 = plot(mz, spectra', label = labels, alpha = 0.6,
              xlabel = "m/z bin", ylabel = "intensity",
              title = "Individual compounds and total (noise = $noise)")
    plot!(p2, mz, vec(total), lw = 3, color = :black, label = "total")

        mz_fine = collect(1.0:0.1:M)
    p3 = plot(mz, vec(total), lw = 1.5, color = :black, label = "total (measured)",
              xlabel = "m/z bin", ylabel = "intensity",
              title = "Total vs. reconstructed (noise = $noise)")
    plot!(p3, mz_fine, G(mz_fine, mu, sigma) * A,     lw = 2, color = :green, label = "true (noise-free)")
    plot!(p3, mz_fine, G(mz_fine, mu, sigma) * A_est, lw = 2, color = :red,   label = "reconstructed")
    
    fig = plot(p1, p2, p3, layout = (3, 1), size = (900, 1000))
    savefig(fig, joinpath(outdir, "homework5_$(tag).png"))
    display(fig)
end

println("\nAll files saved in ", outdir)
