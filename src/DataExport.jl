"""
    DataExport

Saving and loading of simulation results: the spectrum goes to an HDF5 file, the
peak table to a CSV file. The functions are re-exported by `MassSpecSynth`.
"""
module DataExport

using HDF5
using CSV
using DataFrames

export save_spectrum_h5, load_spectrum_h5, peaks_dataframe, save_peaks_csv

"""
    save_spectrum_h5(filename; mz_bins, total_spectrum, peak_positions, peak_intensities) -> String

Write the simulated mass spectrum to an HDF5 file with one dataset per keyword
argument (named `mz_bins`, `total_spectrum`, `peak_positions`, `peak_intensities`).
An existing file is overwritten.

# Arguments
- `filename`: path of the `.h5` file.
- `mz_bins`: m/z axis.
- `total_spectrum`: summed spectrum, one value per m/z bin.
- `peak_positions`: peak positions (m/z).
- `peak_intensities`: peak amplitudes, one per peak position.

# Returns
`filename`.

# Throws
- `DimensionMismatch` if `mz_bins` and `total_spectrum`, or `peak_positions` and
  `peak_intensities`, have different lengths.

# Examples
```jldoctest
julia> file = joinpath(mktempdir(), "spectrum.h5");

julia> save_spectrum_h5(file; mz_bins = 1:3, total_spectrum = [0.1, 0.2, 0.3], peak_positions = [2.0], peak_intensities = [1.5]) == file
true

julia> isfile(file)
true
```
"""
function save_spectrum_h5(filename::AbstractString;
                          mz_bins, total_spectrum,
                          peak_positions, peak_intensities)
    length(mz_bins) == length(total_spectrum) ||
        throw(DimensionMismatch("mz_bins and total_spectrum must have the same length"))
    length(peak_positions) == length(peak_intensities) ||
        throw(DimensionMismatch("peak_positions and peak_intensities must have the same length"))

    h5open(filename, "w") do fid
        fid["mz_bins"]          = collect(mz_bins)
        fid["total_spectrum"]   = collect(total_spectrum)
        fid["peak_positions"]   = collect(peak_positions)
        fid["peak_intensities"] = collect(peak_intensities)
    end
    return filename
end

"""
    load_spectrum_h5(filename) -> NamedTuple

Read a file written by [`save_spectrum_h5`](@ref).

# Returns
A `NamedTuple` with the fields `mz_bins`, `total_spectrum`, `peak_positions` and
`peak_intensities`.

# Examples
```jldoctest
julia> file = joinpath(mktempdir(), "spectrum.h5");

julia> save_spectrum_h5(file; mz_bins = 1:3, total_spectrum = [0.1, 0.2, 0.3], peak_positions = [2.0], peak_intensities = [1.5]);

julia> d = load_spectrum_h5(file);

julia> keys(d)
(:mz_bins, :total_spectrum, :peak_positions, :peak_intensities)

julia> d.mz_bins == [1, 2, 3] && d.peak_positions == [2.0]
true
```
"""
function load_spectrum_h5(filename::AbstractString)
    h5open(filename, "r") do fid
        return (mz_bins          = read(fid["mz_bins"]),
                total_spectrum   = read(fid["total_spectrum"]),
                peak_positions   = read(fid["peak_positions"]),
                peak_intensities = read(fid["peak_intensities"]))
    end
end

"""
    peaks_dataframe(peak_positions, amplitudes) -> DataFrame

Collect peak positions and amplitudes in a `DataFrame` with the columns
`peak_position` and `amplitude`.

# Throws
- `DimensionMismatch` if the two vectors have different lengths.

# Examples
```jldoctest
julia> df = peaks_dataframe([20.0, 55.0], [1.0, 2.5]);

julia> size(df)
(2, 2)

julia> names(df) == ["peak_position", "amplitude"]
true
```
"""
function peaks_dataframe(peak_positions, amplitudes)
    length(peak_positions) == length(amplitudes) ||
        throw(DimensionMismatch("peak_positions and amplitudes must have the same length"))
    return DataFrame(peak_position = collect(peak_positions),
                     amplitude     = collect(amplitudes))
end

"""
    save_peaks_csv(filename, df; comment = "Simulated mass spectrum: peak_position (m/z) and amplitude (a.u.)") -> String

Write the peak table as CSV: first a line starting with `#` that contains
`comment`, then the header, then one line per peak. Read it back with
`CSV.read(filename, DataFrame; comment = "#")`.

# Returns
`filename`.

# Examples
```jldoctest
julia> file = joinpath(mktempdir(), "peaks.csv");

julia> df = peaks_dataframe([20.0, 55.0], [1.0, 2.5]);

julia> save_peaks_csv(file, df; comment = "demo") == file
true

julia> readline(file)
"# demo"

julia> length(readlines(file))
4
```
"""
function save_peaks_csv(filename::AbstractString, df::AbstractDataFrame;
                        comment::AbstractString =
                            "Simulated mass spectrum: peak_position (m/z) and amplitude (a.u.)")
    open(filename, "w") do io
        println(io, "# ", comment)
        CSV.write(io, df; delim = ",")
    end
    return filename
end

end # module
