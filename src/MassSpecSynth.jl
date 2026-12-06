"""
    MassSpecSynth

Synthetic mass spectra: build spectra from Gaussian peaks, sum them with a matrix 
operation, and recover the peak amplitudes from the total spectrum by solving a 
linear least-squares problem.

Conventions
- `mz`      : vector of length `M` (m/z bins)
- `mu`      : vector of length `N` (peak position per compound)
- `A`       : vector of length `N` (peak amplitude per compound)
- `spectra` : `N × M` matrix, one row per compound, one column per m/z bin
"""
module MassSpecSynth

include("DataExport.jl")
using .DataExport
using LinearAlgebra
using Random

export draw_peak_positions, generate_spectra, total_spectrum,
       G, estimate_amplitudes, reconstruct, save_spectrum_h5, 
       load_spectrum_h5, peaks_dataframe, save_peaks_csv

"""
    draw_peak_positions(rng, N, M; margin=10, min_sep=12.0) -> Vector{Float64}

Draw `N` random peak positions in `[margin, M - margin]`, with at least
`min_sep` bins between adjacent sorted positions. An `ArgumentError` is thrown
if the requested spacing cannot fit in the interval.

```jldoctest
julia> using MassSpecSynth, Random

julia> mu = draw_peak_positions(Xoshiro(1), 3, 100; margin=5, min_sep=10);

julia> length(mu) == 3 && all(diff(sort(mu)) .>= 10)
true
```
"""
function draw_peak_positions(rng::AbstractRNG, N::Integer, M::Integer;
                             margin::Real = 10, min_sep::Real = 12.0)
    N > 0 || throw(ArgumentError("N must be positive"))
    M > 0 || throw(ArgumentError("M must be positive"))
    margin >= 0 || throw(ArgumentError("margin must be non-negative"))
    2margin < M || throw(ArgumentError("margin must leave a non-empty interval"))
    min_sep > 0 || throw(ArgumentError("min_sep must be positive"))

    width = M - 2margin
    available_width = width - (N - 1) * min_sep
    available_width >= 0 ||
        throw(ArgumentError("cannot place $N peaks at least $min_sep bins apart in an interval of width $width"))

    # Transform sorted uniform samples so each adjacent pair has the required gap.
    positions = margin .+ sort(rand(rng, N)) .* available_width .+
                (0:(N - 1)) .* min_sep
    return positions[randperm(rng, N)]
end

"""
    generate_spectra(mz, mu, A, sigma; noise=0.0, rng=Random.default_rng()) -> Matrix

Individual compound spectra as an `N × M` matrix (row i = compound i):

    spectra[i, j] = A[i] * exp(-(mz[j] - mu[i])^2 / (2 sigma^2)) + noise * randn()

`mu` and `A` are column vectors (length `N`), `mz'` is a row vector (length `M`),
so broadcasting expands them to the full `N × M` matrix. `sigma` must be positive
and `noise` must be non-negative.

```jldoctest
julia> mz = collect(1.0:5.0);

julia> size(generate_spectra(mz, [3.0], [2.0], 1.0))
(1, 5)
```
"""
function generate_spectra(mz::AbstractVector, mu::AbstractVector, A::AbstractVector,
                          sigma::Real; noise::Real = 0.0,
                          rng::AbstractRNG = Random.default_rng())
    length(mu) == length(A) || throw(DimensionMismatch("mu and A must have the same length"))
    sigma > 0 || throw(ArgumentError("sigma must be positive"))
    noise >= 0 || throw(ArgumentError("noise must be non-negative"))
    clean = A .* exp.(-(mz' .- mu) .^ 2 ./ (2 * sigma^2))
    return clean .+ noise .* randn(rng, length(mu), length(mz))
end

"""
    total_spectrum(spectra) -> Matrix (1 × M)

Sum over all compounds with a matrix product: `ones(1, N) * spectra`.

```jldoctest
julia> vec(total_spectrum([1.0 2.0; 3.0 4.0])) == [4.0, 6.0]
true
```
"""
total_spectrum(spectra::AbstractMatrix) = ones(1, size(spectra, 1)) * spectra

"""
    G(mz_bins, peak_positions, sigma) -> Matrix (M × n)

Gaussian basis matrix with unit-height peaks; column k is the peak at
`peak_positions[k]`. `mz_bins` is a column vector, `peak_positions'` a row
vector, so broadcasting builds the full `M × n` matrix.
"""
function G(mz_bins::AbstractVector, peak_positions::AbstractVector, sigma::Real)
    sigma > 0 || throw(ArgumentError("sigma must be positive"))
    return exp.(-(mz_bins .- peak_positions') .^ 2 ./ (2 * sigma^2))
end

"""
    estimate_amplitudes(mz, mu, sigma, total) -> Vector

Least-squares estimate of the peak amplitudes: `G(mz, mu, sigma) \\ vec(total)`.

```jldoctest
julia> mz = collect(1.0:101.0);

julia> mu, A, sigma = [51.0], [2.5], 3.0;

julia> total = G(mz, mu, sigma) * A;

julia> estimate_amplitudes(mz, mu, sigma, reshape(total, 1, :)) ≈ A
true
```
"""
estimate_amplitudes(mz, mu, sigma, total) = G(mz, mu, sigma) \ vec(total)

"""
    reconstruct(mz, mu, sigma, A_est) -> Vector

Reconstructed spectrum `G(mz, mu, sigma) * A_est`.
"""
reconstruct(mz, mu, sigma, A_est) = G(mz, mu, sigma) * A_est

end # module
