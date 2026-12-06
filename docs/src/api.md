```@meta
CurrentModule = MassSpecSynth
```

# Function reference

| Function | Purpose |
|---|---|
| `draw_peak_positions` | draw well-separated random peak positions |
| `generate_spectra` | `N × M` matrix of compound spectra, one row per compound |
| `total_spectrum` | sum the compound spectra into a `1 × M` matrix |
| `G` | Gaussian basis matrix, one peak per column |
| `estimate_amplitudes` | least-squares estimate of the peak amplitudes |
| `reconstruct` | rebuild a spectrum from estimated amplitudes |
| `save_spectrum_h5`, `load_spectrum_h5` | write and read the spectrum as HDF5 |
| `peaks_dataframe`, `save_peaks_csv` | peak table as `DataFrame` and as CSV file |

The export functions live in the submodule `MassSpecSynth.DataExport` and are
re-exported by `MassSpecSynth`.

```@autodocs
Modules = [MassSpecSynth, MassSpecSynth.DataExport]
Order = [:module, :function]
```
