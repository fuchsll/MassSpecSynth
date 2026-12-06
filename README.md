# MassSpecSynth

Synthetic mass spectra (Homework 5 and 6): one Gaussian peak per compound, total
spectrum via matrix multiplication, amplitude recovery via the `\` operator, and
export of the results to HDF5 and CSV.

## Tested with

- Julia 1.13.1 (installed with Juliaup, macOS); `Manifest.toml` was generated with it
- `Project.toml` declares `julia = "1.10"`; other versions than 1.13.1 were not tested
- `Plots.jl` is needed only for `scripts/homework5.jl`
- `Documenter.jl` is needed only to build the documentation

## Installation

All commands are entered in the Julia REPL, started in the package folder
(check with `pwd()`):

```julia
pkg> activate .
pkg> instantiate
```

## Basic example

```julia
julia> using MassSpecSynth, Random

julia> rng = Xoshiro(42); mz = collect(1.0:200.0);

julia> mu = draw_peak_positions(rng, 5, length(mz)); A = 0.5 .+ rand(rng, 5);

julia> spectra = generate_spectra(mz, mu, A, 4.0; noise = 0.02, rng = rng);

julia> total = total_spectrum(spectra);

julia> A_est = estimate_amplitudes(mz, mu, 4.0, total);

julia> maximum(abs.(A_est .- A))
```

| Function | Purpose |
|---|---|
| `draw_peak_positions(rng, N, M)` | draw separated peak positions |
| `generate_spectra(mz, mu, A, sigma; noise, rng)` | `N × M` matrix, one row per compound |
| `total_spectrum(spectra)` | sum the compound spectra into a `1 × M` matrix |
| `G(mz_bins, peak_positions, sigma)` | `M × N` Gaussian basis matrix |
| `estimate_amplitudes(mz, mu, sigma, total)` | least-squares estimate of the amplitudes |
| `reconstruct(mz, mu, sigma, A_est)` | rebuild a spectrum from estimated amplitudes |
| `save_spectrum_h5(file; ...)`, `load_spectrum_h5(file)` | write and read the spectrum as HDF5 |
| `peaks_dataframe(peak_positions, amplitudes)` | peak table as `DataFrame` |
| `save_peaks_csv(file, df; comment)` | peak table as CSV with a `#` comment line |

Every function has a docstring, e.g. `?generate_spectra` in the REPL help mode.
Invalid input raises `ArgumentError` (non-positive `sigma`, negative `noise`,
impossible peak spacing) or `DimensionMismatch` (vectors of different length).

## Scripts

Plots.jl is installed once in the global environment, not in this package:

```julia
pkg> activate
pkg> add Plots
pkg> activate .
```

Run the scripts from the package folder:

```julia
julia> include("scripts/homework5.jl")            # per noise level: figure, HDF5, CSV in output/
julia> include("scripts/homework6_questions.jl")  # filtering and joining peak tables
```

`homework5.jl` simulates 5 compounds on 200 m/z bins (σ = 4.0) for the noise levels
0.0, 0.02, 0.1 and 0.5. For each level it writes a figure with three panels
(individual spectra, individual spectra with total, total vs. reconstructed), an
HDF5 file and a CSV file into `output/`, for example
`output/homework5_noise0.02.png`.

## Tests

```julia
pkg> test
```

The tests cover input validation, peak placement, shapes, the total spectrum,
noise-free and noisy amplitude recovery (`test/runtests.jl`) and the HDF5/CSV
export (`test/test_dataexport.jl`).

## Documentation (local HTML)

The documentation is built with Documenter.jl:

```julia
pkg> activate docs
pkg> instantiate
julia> include("docs/make.jl")
pkg> activate .
```

Open `docs/build/index.html` in a browser. The pages are plain HTML files, so no
web server is needed. Fonts, search and the theme switcher are loaded from the
internet, the text itself is readable offline.

The examples in the docstrings are `jldoctest` blocks. They are run during the
build, and the build stops with an error if one of them gives a different output
than the one written in the docstring. So a successful build means that all
doctests pass.

## Answers to the questions of Homework 5

**1. What is the size of the `spectra` matrix?**
`5 × 200` (`N × M`): one row per compound, one column per m/z bin.

**2. What does `spectra[1, :]` select?**
The first row, i.e. the complete spectrum of compound 1: a vector with 200 values,
one per m/z bin.

**3. What is the difference between `.^` and `^`?**
`.^` is applied element by element and works for any shape: `spectra .^ 2` squares
every intensity. `^` is the matrix power (repeated matrix multiplication) and is
only defined for square matrices. For the `5 × 200` matrix `spectra`, `spectra^2`
raises a `DimensionMismatch`.

**4. What is the size of the Gaussian matrix `G`?**
`200 × 5` (`M × N`): one column per compound, each column is a Gaussian of height 1
and width σ = 4 centred at the peak position of that compound.

**5. What is the operator `\` doing and why can `G * A_est` be calculated?**
`G \ y` solves the linear system `G * x = y`. Here `G` has 200 rows (equations) but
only 5 columns (unknown amplitudes), and the total spectrum contains noise, so no
exact solution exists. In this case `\` returns the least-squares solution, the `x`
that minimises `‖G*x - y‖`. `G * A_est` can be calculated because the inner
dimensions match: `(200 × 5) * (5)` gives a vector with 200 values, the
reconstructed spectrum.

**6. How does increasing the noise affect the reconstructed spectrum?**
The estimated amplitudes get worse, and the error grows in proportion to the noise
(same compounds and same noise pattern, only scaled):

| noise | largest error of an amplitude |
|---|---|
| 0.0 | 0.0 |
| 0.02 | 0.032 |
| 0.1 | 0.159 |
| 0.5 | 0.797 |

Without noise the amplitudes are recovered exactly. At noise 0.5 the error is as
large as the amplitudes themselves (true amplitudes between 0.77 and 1.16; the
estimate for the first compound is 1.60 instead of 0.80, for the fourth 0.21
instead of 0.84), so the result is not reliable any more. The reconstructed
spectrum itself is always a smooth sum of five Gaussians, so it does not show the
noise, but its peak heights deviate from the true ones. See
`output/homework5_noise0.5.png` and `output/homework5_noise0.0.png`. The green curve is the noise-free spectrum.

## Answers to the additional questions of Homework 6

**Peaks larger than the median signal:** 
the peak table is filtered with
`filter(:amplitude => >(median(df.amplitude)), df)`. If "signal" means the whole
spectrum, `df[df.amplitude .> median(total), :]` is used instead. Most of the 200
bins are baseline, so that median is very small and all 6 peaks pass. The median of the peak amplitudes keeps only the upper half (3 of 6 peaks). 

**Common peak positions:**
`innerjoin(me, col, on = :peak_position)` keeps only rows whose position exists in both
tables (3 peaks: 55, 75, 115). The amplitude columns are renamed first
(`amplitude_me`, `amplitude_col`), so both survive the join. 

**Highest 5 peaks:**
`first(sort(df, :amplitude, rev = true), 5)` for each spectrometer. 

**All of my signals plus the colleague's signals at other positions:**
 `antijoin(df_col, df_me, on =:peak_position)` selects the colleague's peaks that are not in my table (35, 155, 175),
and `vcat` appends them to mine (9 rows; a `source` column marks where each row comes from). `outerjoin` would also contain all positions, but as one wide table with missing values, and `semijoin` would behave like the inner join but keep only the columns of the left table. All joins compare `peak_position` exactly, which works here because both tables use the same position grid. For real measurements the positions would have to be rounded or binned first.

## Project layout

```
MassSpecSynth/
├── Project.toml, Manifest.toml
├── src/
│   ├── MassSpecSynth.jl      # simulation functions
│   └── DataExport.jl         # HDF5 and CSV export
├── test/
│   ├── runtests.jl
│   └── test_dataexport.jl
├── scripts/
│   ├── homework5.jl
│   └── homework6_questions.jl  # additional questions (filtering and joining)
├── output/                   # results written by homework5.jl
└── docs/
    ├── make.jl, Project.toml
    ├── src/                  # documentation sources
    └── build/                # generated HTML (open index.html)
```

## Use of AI

AI assistants were used for this project: Claude (Sonnet 5.5) helped draft
the package structure, docstrings and doctests, tests and the documentation setup.
The author ran the tests and scripts, checked the results (for example the
recovered amplitudes against the true ones) and is responsible for the submitted
content.
