#pragma once

#include "keel/complex.h"
#include "keel/core.h"
#include "keel/error.h"
#include "keel/md_ref.h"
#include "keel/memory.h"
#include "keel/ref.h"
#include "keel/result.h"

namespace stem::audio {

using keel::Allocator;
using keel::ArrayRef;
using keel::c64;
using keel::Error;
using keel::f32;
using keel::f64;
using keel::MatRef;
using keel::MutArrayRef;
using keel::MutMatRef;
using keel::Result;
using keel::u8;
using keel::usize;

// ============================================================================
// Perceptual Frequency & Loudness Scales
// ============================================================================

[[nodiscard]] f64 hz_to_mel(f64 hz) noexcept;
[[nodiscard]] f64 mel_to_hz(f64 mel) noexcept;

[[nodiscard]] f64 hz_to_bark(f64 hz) noexcept;
[[nodiscard]] f64 bark_to_hz(f64 bark) noexcept;

[[nodiscard]] f64 hz_to_erb(f64 hz) noexcept;
[[nodiscard]] f64 erb_to_hz(f64 erb) noexcept;

// ISO 532-1 (default, iso532_2 == false) and ISO 532-2 (Table 5 PCHIP + bisection).
[[nodiscard]] Result<f64> phon_to_sone(f64 phon, bool iso532_2 = false,
                                       Allocator* alloc = nullptr);
[[nodiscard]] Result<f64> sone_to_phon(f64 sone, bool iso532_2 = false,
                                       Allocator* alloc = nullptr);

// Batch conversions (`out.size() >= in.size()`, safe on overlapping slices).
[[nodiscard]] Error hz_to_mel(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error mel_to_hz(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error hz_to_bark(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error bark_to_hz(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error hz_to_erb(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error erb_to_hz(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept;
[[nodiscard]] Error phon_to_sone(ArrayRef<f64> in, MutArrayRef<f64> out,
                                 Allocator* alloc = nullptr);
[[nodiscard]] Error phon_to_sone(ArrayRef<f64> in, bool iso532_2, MutArrayRef<f64> out,
                                 Allocator* alloc = nullptr);
[[nodiscard]] Error sone_to_phon(ArrayRef<f64> in, MutArrayRef<f64> out,
                                 Allocator* alloc = nullptr);
[[nodiscard]] Error sone_to_phon(ArrayRef<f64> in, bool iso532_2, MutArrayRef<f64> out,
                                 Allocator* alloc = nullptr);

// ============================================================================
// Spectral Shape Descriptors (Single Spectrum Frame)
// ============================================================================

[[nodiscard]] Result<f64> spectral_centroid(ArrayRef<f64> spectrum, ArrayRef<f64> freqs) noexcept;
[[nodiscard]] Result<f64> spectral_spread(ArrayRef<f64> spectrum, ArrayRef<f64> freqs) noexcept;
[[nodiscard]] Result<f64> spectral_skewness(ArrayRef<f64> spectrum, ArrayRef<f64> freqs) noexcept;
[[nodiscard]] Result<f64> spectral_kurtosis(ArrayRef<f64> spectrum, ArrayRef<f64> freqs) noexcept;
[[nodiscard]] Result<f64> spectral_rolloff_point(ArrayRef<f64> spectrum, ArrayRef<f64> freqs,
                                                 f64 percentile = 0.95) noexcept;
[[nodiscard]] Result<f64> spectral_decrease(ArrayRef<f64> spectrum) noexcept;
[[nodiscard]] Result<f64> spectral_slope(ArrayRef<f64> spectrum, ArrayRef<f64> freqs) noexcept;
[[nodiscard]] Result<f64> spectral_crest(ArrayRef<f64> spectrum) noexcept;
[[nodiscard]] Result<f64> spectral_entropy(ArrayRef<f64> spectrum) noexcept;
[[nodiscard]] Result<f64> spectral_flatness(ArrayRef<f64> spectrum) noexcept;
[[nodiscard]] Result<f64> spectral_flux(ArrayRef<f64> current, ArrayRef<f64> previous,
                                        f64 norm_p = 2.0) noexcept;
[[nodiscard]] Result<f64> spectral_flux(ArrayRef<c64> current, ArrayRef<c64> previous,
                                        f64 norm_p = 2.0) noexcept;

// ============================================================================
// Mel Filterbank & Regression Delta
// ============================================================================

// Periodic Hamming window: w[n] = 0.54 - 0.46 * cos(2*pi*n / N).
void hamming_periodic(MutArrayRef<f64> out) noexcept;

// Bandwidth-normalized triangular Mel filterbank (Davis & Mermelstein, O'Shaughnessy Mel).
// Writes `num_bands x (fft_len/2 + 1)` column-major weights into `fb`
// and `num_bands` band center frequencies (Hz) into `center_freqs_hz`.
[[nodiscard]] Error mel_filterbank(f64 sample_rate, usize num_bands, usize fft_len,
                                   MutMatRef<f64> fb, MutArrayRef<f64> center_freqs_hz) noexcept;

// Furui causal regression delta filter along a single 1D channel `x`.
// Requires `window_length >= 3` and odd, `y.size() >= x.size()`.
// Optional initial state `zi` (length >= window_length - 1, or empty for zero state)
// and optional final state `zf` (length >= window_length - 1, or empty).
[[nodiscard]] Error audio_delta(ArrayRef<f64> x, usize window_length, MutArrayRef<f64> y,
                                Allocator* alloc = nullptr);
[[nodiscard]] Error audio_delta(ArrayRef<f64> x, usize window_length, ArrayRef<f64> zi,
                                MutArrayRef<f64> y, MutArrayRef<f64> zf = {},
                                Allocator* alloc = nullptr);

// ============================================================================
// Framing, Cepstral Coefficients, Gammatone Filterbank, MFCC & GTCC
// ============================================================================

enum class CepstralRectification : u8 {
    Log = 0,
    CubicRoot,
    None,
};

// Number of overlapping frames for a signal of `num_samples` at `sample_rate`,
// using window length `round(sample_rate * win_sec)` and overlap `round(sample_rate * overlap_sec)`.
[[nodiscard]] usize audio_frame_count(usize num_samples, f64 sample_rate, f64 win_sec,
                                      f64 overlap_sec) noexcept;

// Slaney Mel band edges (typically 42 entries: first 13 linear, remainder log-spaced; requires `edges.size() >= 3`).
[[nodiscard]] Error slaney_mel_band_edges(MutArrayRef<f64> edges) noexcept;

// Bandwidth-normalized triangular Slaney Mel filterbank on the one-sided FFT grid `H = fft_len / 2 + 1`.
// Requires `edges.size() >= 3` and `fb` of shape `(edges.size() - 2) x H` (column-major `num_bands x H`).
[[nodiscard]] Error slaney_mel_filterbank(f64 sample_rate, usize fft_len, ArrayRef<f64> edges,
                                          MutMatRef<f64> fb) noexcept;

// Patterson-Holdsworth 4th-order gammatone filterbank magnitude response (Slaney 1993)
// on the one-sided FFT grid `H = fft_len / 2 + 1`.
// Writes `center_freqs_hz.size() x H` column-major (`num_bands x H`) magnitudes into `fb`.
// When `bandwidth_normalize == true` (default), scales each band `i` by `2 / BW[i]`.
[[nodiscard]] Error gammatone_filterbank(f64 sample_rate, ArrayRef<f64> center_freqs_hz,
                                         usize fft_len, MutMatRef<f64> fb) noexcept;
[[nodiscard]] Error gammatone_filterbank(f64 sample_rate, ArrayRef<f64> center_freqs_hz,
                                         usize fft_len, bool bandwidth_normalize,
                                         MutMatRef<f64> fb) noexcept;

// Unitary DCT-II cepstral coefficients of a spectrogram matrix.
// `spectra` is `num_bands x num_frames` column-major (`num_bands` contiguous per frame).
// Writes `num_frames x num_coeffs` column-major coefficients into `coeffs`.
[[nodiscard]] Error cepstral_coefficients(MatRef<f64> spectra, usize num_coeffs,
                                          MutMatRef<f64> coeffs, Allocator* alloc = nullptr);
[[nodiscard]] Error cepstral_coefficients(MatRef<f64> spectra, usize num_coeffs,
                                          CepstralRectification rect, MutMatRef<f64> coeffs,
                                          Allocator* alloc = nullptr);

[[nodiscard]] Error cepstral_coefficients(MatRef<f32> spectra, usize num_coeffs,
                                          MutMatRef<f32> coeffs, Allocator* alloc = nullptr);
[[nodiscard]] Error cepstral_coefficients(MatRef<f32> spectra, usize num_coeffs,
                                          CepstralRectification rect, MutMatRef<f32> coeffs,
                                          Allocator* alloc = nullptr);

// Standard MFCC pipeline (30 ms periodic Hamming window, 20 ms overlap, 40-band Slaney Mel filterbank).
// Let `num_frames = audio_frame_count(x.size(), sample_rate, 0.03, 0.02)`.
// Writes `num_frames x (num_coeffs + 1)` column-major `[logE, c1..cN]` into `coeffs`,
// and optionally 9-point Furui `delta` and `delta_delta` (same shape).
[[nodiscard]] Error mfcc(ArrayRef<f64> x, f64 sample_rate, usize num_coeffs, MutMatRef<f64> coeffs,
                         MutMatRef<f64> delta = {}, MutMatRef<f64> delta_delta = {},
                         Allocator* alloc = nullptr);

// Gammatone cepstral coefficients (30 ms periodic Hamming window, 20 ms overlap, ERB gammatone bank).
// Writes `num_frames x (num_coeffs + 1)` column-major `[logE, c1..cN]` into `coeffs`,
// and optionally 9-point Furui `delta` and `delta_delta` (same shape).
[[nodiscard]] Error gtcc(ArrayRef<f64> x, f64 sample_rate, usize num_coeffs, MutMatRef<f64> coeffs,
                         MutMatRef<f64> delta = {}, MutMatRef<f64> delta_delta = {},
                         Allocator* alloc = nullptr);

// ============================================================================
// Pitch & Harmonic Ratio Estimation
// ============================================================================

enum class PitchMethod : u8 {
    Ncf = 0, // Normalized Cross-Correlation Function
    Cep,     // Real Cepstrum (Noll 1967)
    Pef,     // Pitch Estimation Filter (Gonzalez & Brookes 2011)
    Lhs,     // Log Harmonic Summation (Hermes 1988)
    Srh,     // Summation of Residual Harmonics (Drugman & Alwan 2011)
};

struct PitchOptions {
    f64 min_freq = 50.0;
    f64 max_freq = 400.0;
    PitchMethod method = PitchMethod::Ncf;
};

// Fundamental frequency f0 estimation (52 ms window, 42 ms overlap).
// Requires `f0_out.size() >= audio_frame_count(x.size(), sample_rate, 0.052, 0.042)`.
[[nodiscard]] Error pitch(ArrayRef<f64> x, f64 sample_rate, MutArrayRef<f64> f0_out,
                          Allocator* alloc = nullptr);
[[nodiscard]] Error pitch(ArrayRef<f64> x, f64 sample_rate, const PitchOptions& opts,
                          MutArrayRef<f64> f0_out, Allocator* alloc = nullptr);

// MPEG-7 / Peeters harmonic ratio per frame (30 ms periodic Hamming window, 20 ms overlap).
// Requires `hr_out.size() >= audio_frame_count(x.size(), sample_rate, 0.03, 0.02)`.
[[nodiscard]] Error harmonic_ratio(ArrayRef<f64> x, f64 sample_rate, MutArrayRef<f64> hr_out,
                                   Allocator* alloc = nullptr);

} // namespace stem::audio
