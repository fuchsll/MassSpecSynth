# Homework 6 – additional questions (filtering and joining peak tables)

using Random
using Statistics
using DataFrames
using MassSpecSynth

# ---- two simulated spectrometers -----------------------------------------------
M, sigma, noise = 200, 4.0, 0.05
rng = Xoshiro(7)
mz  = collect(1.0:M)

# The two instruments share three peak positions and each has three unique peaks.
pool   = shuffle(rng, collect(15.0:20.0:175.0))
mu_me  = sort(pool[1:6])
mu_col = sort(pool[4:9])

"""
    simulate(mu) -> (df, total)

Simulate one spectrometer: random amplitudes, noisy spectrum, amplitudes recovered
with `\\`. Returns the peak table (`peak_position`, `amplitude`) and the total spectrum.
"""
function simulate(mu)
    A       = 0.5 .+ 2 .* rand(rng, length(mu))
    spectra = generate_spectra(mz, mu, A, sigma; noise = noise, rng = rng)
    total   = vec(total_spectrum(spectra))
    A_est   = estimate_amplitudes(mz, mu, sigma, total)
    return peaks_dataframe(mu, A_est), total
end

df_me,  total_me  = simulate(mu_me)
df_col, total_col = simulate(mu_col)

section(title, df) = (println("\n== ", title, " =="); show(df; allrows = true); println())

section("my peaks", df_me)
section("colleague's peaks", df_col)

# ---- Q1: peaks larger than the median signal -----------------------------------
# (a) median of the whole spectrum (mostly baseline, so most peaks pass)
section("Q1a: amplitude > median of the total spectrum",
        df_me[df_me.amplitude .> median(total_me), :])
# (b) median of the peak amplitudes (keeps the upper half of the peaks)
section("Q1b: amplitude > median of the peak amplitudes",
        filter(:amplitude => >(median(df_me.amplitude)), df_me))

# ---- Q2: only signals at common peak positions ---------------------------------
# rename first so that both amplitude columns survive the join
me  = rename(df_me,  :amplitude => :amplitude_me)
col = rename(df_col, :amplitude => :amplitude_col)
section("Q2: common peak positions (innerjoin)",
        innerjoin(me, col, on = :peak_position))

# ---- Q3: highest 5 peaks of each spectrometer ----------------------------------
top5(df) = first(sort(df, :amplitude, rev = true), 5)
section("Q3: top 5 – mine", top5(df_me))
section("Q3: top 5 – colleague", top5(df_col))

# ---- Q4: all of mine + the colleague's peaks at other positions ----------------
only_col = antijoin(df_col, df_me, on = :peak_position)
df_all = vcat(insertcols(df_me,    :source => "me"),
              insertcols(only_col, :source => "colleague"))
section("Q4: mine + colleague's other peaks", sort(df_all, :peak_position))

# Note: joins compare peak_position exactly. With real data the positions of two
# instruments will rarely be bit-identical floats, so round (or bin) them first, e.g.
#     df.peak_position = round.(df.peak_position, digits = 1)
