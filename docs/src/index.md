# MassSpecSynth

MassSpecSynth generates synthetic mass spectra from Gaussian peaks, combines
individual compound spectra, estimates peak amplitudes with a least-squares
solve, and exports data to HDF5 and CSV.

## Typical workflow

1. Define the m/z bins.
2. Draw or provide peak positions and amplitudes.
3. Generate one spectrum per compound.
4. Sum the spectra and estimate amplitudes from the total.
5. Export the spectrum and peak table if needed.

```julia
using MassSpecSynth, Random

rng = Xoshiro(42)
mz = collect(1.0:200.0)
mu = draw_peak_positions(rng, 5, length(mz))
amplitudes = 0.5 .+ rand(rng, length(mu))

spectra = generate_spectra(mz, mu, amplitudes, 4.0; noise=0.02, rng)
total = total_spectrum(spectra)
estimated = estimate_amplitudes(mz, mu, 4.0, total)
```

## Data conventions

- `mz` / `mz_bins`: m/z bin coordinates, length `M`.
- `mu` / `peak_positions`: Gaussian peak positions, length `N`.
- `A` / `peak_intensities`: peak amplitudes, length `N`.
- `spectra`: `N × M` matrix; each row represents one compound.
- `total_spectrum`: a `1 × M` matrix when returned by `total_spectrum`.

## Error handling

The simulation functions reject non-positive Gaussian widths. Noise must be
non-negative. Peak placement checks that the requested number and spacing of
peaks fit inside the allowed interval instead of retrying an impossible draw
forever. Functions that combine corresponding vectors check their lengths and
throw `DimensionMismatch` when they do not agree.

See the [function reference](api.md) for all exported functions.
