#include <stem/audio.h>

#include "keel/array.h"
#include "keel/format.h"
#include "keel/fs.h"
#include "keel/math.h"
#include "keel/string.h"

namespace {

using namespace keel;
namespace aud = stem::audio;

i32 g_failures = 0;

void check_true(bool cond, const char* expr, i32 line) {
    if (!cond) {
        keel::eprintln("FAIL line %d: %s", line, expr);
        ++g_failures;
    }
}

void check_near(f64 actual, f64 expected, f64 tol, const char* expr, i32 line) {
    if (!(keel::abs(actual - expected) <= tol)) {
        keel::eprintln("FAIL line %d: %s (actual=%.15g, expected=%.15g, tol=%.15g)", line, expr, actual, expected, tol);
        ++g_failures;
    }
}

#define CHECK(cond) check_true((cond), #cond, __LINE__)
#define CHECK_NEAR(a, e, t) check_near((a), (e), (t), #a " ~= " #e, __LINE__)

template <typename T>
bool write_bin(StringRef dir, StringRef name, const T* data, usize count) {
    PathBuf path;
    keel::path_join_into(dir, name, path);
    const auto* bytes = reinterpret_cast<const u8*>(data);
    if (!keel::fs_write_file(StringRef(path.data(), path.size()),
                             ByteRef(bytes, count * sizeof(T)))
             .is_ok()) {
        keel::eprintln("Failed to write output file: %s", path.c_str());
        return false;
    }
    return true;
}

void test_scales() {
    // Mel / ERB roundtrip including tiny near-zero values (log1p/expm1 accuracy)
    const f64 freqs[6] = {0.0, 1e-9, 440.0, 1000.0, 8000.0, 20000.0};
    for (usize i = 0; i < 6; ++i) {
        CHECK_NEAR(aud::mel_to_hz(aud::hz_to_mel(freqs[i])), freqs[i], 1e-11);
        CHECK_NEAR(aud::erb_to_hz(aud::hz_to_erb(freqs[i])), freqs[i], 1e-11);
    }
    CHECK_NEAR(aud::hz_to_mel(1000.0), 2595.0 * keel::log10(1.0 + 1000.0 / 700.0), 1e-12);

    // Bark monotonicity, range, roundtrip, and huge/Inf stability
    CHECK(aud::hz_to_bark(100.0) < aud::hz_to_bark(1000.0));
    CHECK(aud::hz_to_bark(1000.0) < aud::hz_to_bark(10000.0));
    CHECK(aud::bark_to_hz(10.0) > 1000.0);
    for (usize i = 0; i < 6; ++i) {
        CHECK_NEAR(aud::bark_to_hz(aud::hz_to_bark(freqs[i])), freqs[i], 1e-9);
    }
    CHECK_NEAR(aud::hz_to_bark(kInf), 1.22 * 26.28 - 4.422, 1e-12);
    CHECK(keel::is_finite(aud::hz_to_bark(1e200)));

    // NaN & negative rejection across scales
    CHECK(keel::is_nan(aud::hz_to_mel(kNaN)));
    CHECK(keel::is_nan(aud::mel_to_hz(kNaN)));
    CHECK(keel::is_nan(aud::hz_to_bark(kNaN)));
    CHECK(keel::is_nan(aud::bark_to_hz(kNaN)));
    CHECK(keel::is_nan(aud::hz_to_erb(kNaN)));
    CHECK(keel::is_nan(aud::erb_to_hz(kNaN)));
    CHECK(aud::phon_to_sone(kNaN, false).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::phon_to_sone(kNaN, true).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::sone_to_phon(kNaN, false).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::sone_to_phon(kNaN, true).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::phon_to_sone(-1.0, false).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::phon_to_sone(-1.0, true).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::sone_to_phon(-1.0, false).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::sone_to_phon(-1.0, true).error().code == ErrorCode::InvalidArgument);

    // ISO 532-1 loudness roundtrip
    CHECK_NEAR(aud::phon_to_sone(0.0, false).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::sone_to_phon(0.0, false).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::phon_to_sone(40.0, false).value(), 1.0, 1e-14);
    CHECK_NEAR(aud::sone_to_phon(1.0, false).value(), 40.0, 1e-14);
    CHECK_NEAR(aud::phon_to_sone(60.0, false).value(), 4.0, 1e-14);
    CHECK_NEAR(aud::sone_to_phon(aud::phon_to_sone(25.0, false).value(), false).value(), 25.0, 1e-12);
    CHECK_NEAR(aud::sone_to_phon(aud::phon_to_sone(75.0, false).value(), false).value(), 75.0, 1e-12);

    // ISO 532-2 loudness roundtrip including p=0 and p > 120 / p > 144
    const f64 phons[8] = {0.0, 1.0, 20.0, 40.0, 75.0, 110.0, 130.0, 150.0};
    f64 sones[8]{};
    f64 back[8]{};
    CHECK(aud::phon_to_sone(phons, true, sones).is_ok());
    CHECK(aud::sone_to_phon(sones, true, back).is_ok());
    for (usize i = 0; i < 8; ++i) {
        CHECK_NEAR(back[i], phons[i], 1e-9);
    }
    CHECK_NEAR(sones[0], 0.001, 1e-15);
    CHECK_NEAR(sones[3], 1.0, 1e-14);
    CHECK_NEAR(sones[6], 562.8, 1e-11);
    CHECK_NEAR(sones[7], 1013.2, 1e-11);
    CHECK_NEAR(aud::sone_to_phon(0.0, true).value(), 0.0, 1e-15);
    CHECK_NEAR(aud::sone_to_phon(0.0005, true).value(), 0.0, 1e-15);

    // Overlapping slice aliasing safety in batch conversions
    f64 buf[6] = {100.0, 500.0, 1000.0, 2000.0, 4000.0, 0.0};
    f64 ref_mel[5]{};
    CHECK(aud::hz_to_mel(ArrayRef<f64>(buf, 5), MutArrayRef<f64>(ref_mel, 5)).is_ok());
    CHECK(aud::hz_to_mel(ArrayRef<f64>(buf, 5), MutArrayRef<f64>(buf + 1, 5)).is_ok());
    for (usize i = 0; i < 5; ++i) {
        CHECK_NEAR(buf[i + 1], ref_mel[i], 1e-14);
    }
    // Buffer too small rejected
    CHECK(aud::hz_to_mel(ArrayRef<f64>(buf, 5), MutArrayRef<f64>(ref_mel, 4)).code == ErrorCode::InvalidArgument);
}

void test_descriptors() {
    const f64 freqs[5] = {0.0, 100.0, 200.0, 300.0, 400.0};
    // Symmetric impulse at 200 Hz
    const f64 tone[5] = {0.0, 0.0, 1.0, 0.0, 0.0};
    CHECK_NEAR(aud::spectral_centroid(tone, freqs).value(), 200.0, 1e-14);
    CHECK_NEAR(aud::spectral_spread(tone, freqs).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::spectral_rolloff_point(tone, freqs, 0.95).value(), 200.0, 1e-14);
    CHECK_NEAR(aud::spectral_crest(tone).value(), 5.0, 1e-14);
    CHECK_NEAR(aud::spectral_entropy(tone).value(), 0.0, 1e-14);

    // Flat spectrum
    const f64 flat[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    CHECK_NEAR(aud::spectral_centroid(flat, freqs).value(), 200.0, 1e-14);
    CHECK_NEAR(aud::spectral_skewness(flat, freqs).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::spectral_slope(flat, freqs).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::spectral_decrease(flat).value(), 0.0, 1e-14);
    CHECK_NEAR(aud::spectral_crest(flat).value(), 1.0, 1e-14);
    CHECK_NEAR(aud::spectral_entropy(flat).value(), 1.0, 1e-14);
    CHECK_NEAR(aud::spectral_flatness(flat).value(), 1.0, 1e-12);
    CHECK(aud::spectral_kurtosis(flat, freqs).value() > 1.0);

    // Overflow / underflow scaling immunity (1e250 spectrum & 1e100 freqs)
    const f64 huge_s[5] = {0.2e250, 1.5e250, 3.0e250, 0.8e250, 0.5e250};
    const f64 unit_s[5] = {0.2, 1.5, 3.0, 0.8, 0.5};
    const f64 huge_f[5] = {0.0, 1e100, 2e100, 3e100, 4e100};
    CHECK_NEAR(aud::spectral_centroid(huge_s, freqs).value(), aud::spectral_centroid(unit_s, freqs).value(), 1e-12);
    CHECK_NEAR(aud::spectral_spread(huge_s, freqs).value(), aud::spectral_spread(unit_s, freqs).value(), 1e-12);
    CHECK_NEAR(aud::spectral_skewness(huge_s, huge_f).value(), aud::spectral_skewness(unit_s, freqs).value(), 1e-12);
    CHECK_NEAR(aud::spectral_kurtosis(huge_s, huge_f).value(), aud::spectral_kurtosis(unit_s, freqs).value(), 1e-12);
    CHECK_NEAR(aud::spectral_decrease(huge_s).value(), aud::spectral_decrease(unit_s).value(), 1e-12);
    CHECK_NEAR(aud::spectral_crest(huge_s).value(), aud::spectral_crest(unit_s).value(), 1e-12);
    CHECK_NEAR(aud::spectral_entropy(huge_s).value(), aud::spectral_entropy(unit_s).value(), 1e-12);
    CHECK_NEAR(aud::spectral_flatness(huge_s).value(), aud::spectral_flatness(unit_s).value(), 1e-12);
    CHECK_NEAR(aud::spectral_rolloff_point(huge_s, freqs, 0.95).value(),
               aud::spectral_rolloff_point(unit_s, freqs, 0.95).value(), 1e-12);

    // NaN & length mismatch rejection
    const f64 nan_s[5] = {1.0, kNaN, 1.0, 1.0, 1.0};
    const f64 short_f[3] = {0.0, 100.0, 200.0};
    CHECK(aud::spectral_centroid(nan_s, freqs).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_spread(nan_s, freqs).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_skewness(nan_s, freqs).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_kurtosis(nan_s, freqs).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_rolloff_point(nan_s, freqs, 0.95).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_rolloff_point(unit_s, freqs, kNaN).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_decrease(nan_s).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_slope(nan_s, freqs).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_crest(nan_s).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_entropy(nan_s).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_flatness(nan_s).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_centroid(tone, short_f).error().code == ErrorCode::InvalidArgument);

    // Flux (L1, L2, L_inf, overflow-safe, complex, NaN, mismatch)
    const f64 s1[3] = {1.0, 2.0, 3.0};
    const f64 s2[3] = {4.0, 6.0, 3.0};
    CHECK_NEAR(aud::spectral_flux(s2, s1, 2.0).value(), 5.0, 1e-14);
    CHECK_NEAR(aud::spectral_flux(s2, s1, 1.0).value(), 7.0, 1e-14);
    CHECK_NEAR(aud::spectral_flux(s2, s1, kInf).value(), 4.0, 1e-14);
    const f64 big1[2] = {0.0, 0.0};
    const f64 big2[2] = {3e200, 4e200};
    CHECK_NEAR(aud::spectral_flux(big2, big1, 2.0).value(), 5e200, 1e188);
    CHECK(aud::spectral_flux(nan_s, flat, 2.0).error().code == ErrorCode::InvalidArgument);
    CHECK(aud::spectral_flux(s2, big1, 2.0).error().code == ErrorCode::InvalidArgument);

    const c64 c1[2] = {c64(1.0, 2.0), c64(-3.0, 4.0)};
    const c64 c2[2] = {c64(4.0, 6.0), c64(-3.0, 4.0)};
    CHECK_NEAR(aud::spectral_flux(c2, c1, 2.0).value(), 5.0, 1e-14);
    CHECK_NEAR(aud::spectral_flux(c2, c1, kInf).value(), 5.0, 1e-14);

    // Empty and zero inputs
    const f64 zeros[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    CHECK_NEAR(aud::spectral_centroid(zeros, freqs).value(), 0.0, 1e-15);
    CHECK_NEAR(aud::spectral_spread(zeros, freqs).value(), 0.0, 1e-15);
    CHECK_NEAR(aud::spectral_flatness(zeros).value(), 0.0, 1e-15);
    CHECK(aud::spectral_centroid({}, {}).error().code == ErrorCode::InvalidArgument);
}

void test_features() {
    // Periodic Hamming including N=1 regression (MATLAB hamming(1,'periodic') == 1)
    f64 w1[1]{};
    aud::hamming_periodic(w1);
    CHECK_NEAR(w1[0], 1.0, 1e-15);

    f64 w[4]{};
    aud::hamming_periodic(w);
    CHECK_NEAR(w[0], 0.08, 1e-14);
    CHECK_NEAR(w[1], 0.54, 1e-14);
    CHECK_NEAR(w[2], 1.00, 1e-14);
    CHECK_NEAR(w[3], 0.54, 1e-14);

    // Mel filterbank (`B x H` column-major)
    constexpr usize B = 8;
    constexpr usize NFFT = 64;
    constexpr usize H = NFFT / 2 + 1;
    f64 fb[B * H]{};
    f64 cf[B]{};
    CHECK(aud::mel_filterbank(16000.0, B, NFFT, MutMatRef<f64>(fb, B, H), cf).is_ok());
    for (usize b = 0; b < B; ++b) {
        CHECK(cf[b] > 0.0 && cf[b] < 8000.0);
        if (b > 0) CHECK(cf[b] > cf[b - 1]);
        f64 row_sum = 0.0;
        for (usize k = 0; k < H; ++k) {
            CHECK(fb[b + k * B] >= 0.0);
            row_sum += fb[b + k * B];
        }
        CHECK(row_sum > 0.0);
    }
    // Overflow & invalid arg guards in mel_filterbank
    CHECK(aud::mel_filterbank(16000.0, Limits<usize>::kMax, 64, MutMatRef<f64>(fb, B, H), cf).code ==
          ErrorCode::InvalidArgument);
    CHECK(aud::mel_filterbank(kNaN, B, NFFT, MutMatRef<f64>(fb, B, H), cf).code == ErrorCode::InvalidArgument);
    CHECK(aud::mel_filterbank(16000.0, B, 0, MutMatRef<f64>(fb, B, H), cf).code == ErrorCode::InvalidArgument);

    // audio_delta chunk continuity & aliasing (in-place and forward-overlapping)
    const f64 x[8] = {1.0, 2.0, 4.0, 7.0, 11.0, 16.0, 22.0, 29.0};
    f64 y_full[8]{};
    CHECK(aud::audio_delta(x, 5, y_full).is_ok());

    f64 y_part[8]{};
    f64 zf[4]{};
    CHECK(aud::audio_delta(ArrayRef<f64>(x, 3), 5, ArrayRef<f64>{}, MutArrayRef<f64>(y_part, 3), zf).is_ok());
    CHECK(aud::audio_delta(ArrayRef<f64>(x + 3, 5), 5, ArrayRef<f64>(zf, 4), MutArrayRef<f64>(y_part + 3, 5), zf)
              .is_ok());
    for (usize i = 0; i < 8; ++i) {
        CHECK_NEAR(y_part[i], y_full[i], 1e-14);
    }

    // In-place & forward-overlapping aliasing
    f64 alias_buf[9] = {1.0, 2.0, 4.0, 7.0, 11.0, 16.0, 22.0, 29.0, 0.0};
    CHECK(aud::audio_delta(ArrayRef<f64>(alias_buf, 8), 5, MutArrayRef<f64>(alias_buf + 1, 8)).is_ok());
    for (usize i = 0; i < 8; ++i) {
        CHECK_NEAR(alias_buf[i + 1], y_full[i], 1e-14);
    }

    // Invalid window length rejected
    CHECK(aud::audio_delta(x, 4, y_full).code == ErrorCode::InvalidArgument);
    CHECK(aud::audio_delta(x, 1, y_full).code == ErrorCode::InvalidArgument);
}

void test_cepstral_mfcc_gtcc() {
    // Slaney band edges
    f64 edges[42]{};
    CHECK(aud::slaney_mel_band_edges(edges).is_ok());
    f64 tiny_edges[2]{};
    CHECK(aud::slaney_mel_band_edges(tiny_edges).code == ErrorCode::InvalidArgument);
    CHECK_NEAR(edges[0], 133.33333333333333, 1e-12);
    for (usize i = 1; i < 42; ++i) {
        CHECK(edges[i] > edges[i - 1]);
    }

    // Slaney filterbank (`40 x H` column-major) + NaN edge robustness
    constexpr usize NFFT = 480;
    constexpr usize H = NFFT / 2 + 1;
    Array<f64> fb(40 * H);
    CHECK(aud::slaney_mel_filterbank(16000.0, NFFT, edges, MutMatRef<f64>(fb.as_mut_ref(), 40, H)).is_ok());
    for (usize b = 0; b < 40; ++b) {
        f64 sum = 0.0;
        for (usize j = 0; j < H; ++j) {
            CHECK(fb[b + j * 40] >= 0.0);
            sum += fb[b + j * 40];
        }
        CHECK(sum > 0.0);
    }
    const f64 nan_edges[3] = {100.0, kNaN, 300.0};
    Array<f64> fb1(H);
    CHECK(aud::slaney_mel_filterbank(16000.0, NFFT, nan_edges, MutMatRef<f64>(fb1.as_mut_ref(), 1, H)).is_ok());
    for (usize j = 0; j < H; ++j) {
        CHECK_NEAR(fb1[j], 0.0, 1e-15);
    }

    // Gammatone filterbank (`4 x H` column-major) + high-bandwidth / invalid-cf guards
    const f64 fc[4] = {200.0, 600.0, 1500.0, 3500.0};
    Array<f64> gb(4 * H);
    CHECK(aud::gammatone_filterbank(16000.0, fc, NFFT, true, MutMatRef<f64>(gb.as_mut_ref(), 4, H)).is_ok());
    for (usize b = 0; b < 4; ++b) {
        f64 max_v = 0.0;
        usize max_k = 0;
        for (usize k = 0; k < H; ++k) {
            const f64 v = gb[b + k * 4];
            CHECK(keel::is_finite(v) && v >= 0.0);
            if (v > max_v) {
                max_v = v;
                max_k = k;
            }
        }
        const f64 peak_hz = keel::as<f64>(max_k) * 16000.0 / keel::as<f64>(NFFT);
        CHECK(keel::abs(peak_hz - fc[b]) < 100.0);
    }
    // Extreme b_rad * t (regression: no exp(+inf) overflow)
    const f64 fc_hi[1] = {5000.0};
    Array<f64> gb_hi(H);
    CHECK(aud::gammatone_filterbank(100.0, fc_hi, NFFT, true, MutMatRef<f64>(gb_hi.as_mut_ref(), 1, H)).is_ok());
    for (usize k = 0; k < H; ++k) {
        CHECK(keel::is_finite(gb_hi[k]) && gb_hi[k] >= 0.0);
    }
    const f64 fc_bad[1] = {-10.0};
    CHECK(aud::gammatone_filterbank(16000.0, fc_bad, NFFT, true, MutMatRef<f64>(gb_hi.as_mut_ref(), 1, H)).code ==
          ErrorCode::InvalidArgument);
    const f64 fc_nan[1] = {kNaN};
    CHECK(aud::gammatone_filterbank(16000.0, fc_nan, NFFT, true, MutMatRef<f64>(gb_hi.as_mut_ref(), 1, H)).code ==
          ErrorCode::InvalidArgument);

    // Cepstral coefficients (f64 and f32, including f32 zero-entry floor regression)
    const f64 spec[8] = {1.0, 2.0, 4.0, 8.0, 8.0, 4.0, 2.0, 1.0};
    f64 c_log[6]{};
    f64 c_cbrt[6]{};
    f64 c_none[6]{};
    CHECK(aud::cepstral_coefficients(MatRef<f64>(spec, 4, 2), 3, aud::CepstralRectification::Log,
                                     MutMatRef<f64>(c_log, 2, 3))
              .is_ok());
    CHECK(aud::cepstral_coefficients(MatRef<f64>(spec, 4, 2), 3, aud::CepstralRectification::CubicRoot,
                                     MutMatRef<f64>(c_cbrt, 2, 3))
              .is_ok());
    CHECK(aud::cepstral_coefficients(MatRef<f64>(spec, 4, 2), 3, aud::CepstralRectification::None,
                                     MutMatRef<f64>(c_none, 2, 3))
              .is_ok());
    CHECK(keel::is_finite(c_log[0]) && keel::is_finite(c_cbrt[0]) && keel::is_finite(c_none[0]));
    // Negative rejected for log/cubic-root, allowed for none
    const f64 neg_spec[4] = {1.0, -1.0, 2.0, 3.0};
    f64 c_bad[2]{};
    CHECK(aud::cepstral_coefficients(MatRef<f64>(neg_spec, 4, 1), 2, aud::CepstralRectification::Log,
                                     MutMatRef<f64>(c_bad, 1, 2))
              .code == ErrorCode::InvalidArgument);
    CHECK(aud::cepstral_coefficients(MatRef<f64>(neg_spec, 4, 1), 2, aud::CepstralRectification::None,
                                     MutMatRef<f64>(c_bad, 1, 2))
              .is_ok());
    // Overflow guard on num_bands * num_frames via MatRef
    CHECK(aud::cepstral_coefficients(MatRef<f64>(spec, Limits<usize>::kMax / 2, 4), 2,
                                     aud::CepstralRectification::Log, MutMatRef<f64>(c_bad, 1, 2))
              .code == ErrorCode::InvalidArgument);

    const f32 spec_f[8] = {1.0f, 2.0f, 4.0f, 8.0f, 8.0f, 4.0f, 2.0f, 1.0f};
    f32 cf_out[6]{};
    CHECK(aud::cepstral_coefficients(MatRef<f32>(spec_f, 4, 2), 3, aud::CepstralRectification::Log,
                                     MutMatRef<f32>(cf_out, 2, 3))
              .is_ok());
    for (usize i = 0; i < 6; ++i) {
        CHECK_NEAR(keel::as<f64>(cf_out[i]), c_log[i], 1e-5);
    }
    const f32 spec_f0[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    f32 cf0_out[3]{};
    CHECK(aud::cepstral_coefficients(MatRef<f32>(spec_f0, 4, 1), 3, aud::CepstralRectification::Log,
                                     MutMatRef<f32>(cf0_out, 1, 3))
              .is_ok());
    CHECK_NEAR(keel::as<f64>(cf0_out[0]), -18.5758152008057, 1e-4);

    // MFCC and GTCC on a 0.25s 16kHz synthetic tone
    constexpr f64 kFs = 16000.0;
    constexpr usize kN = 4000;
    Array<f64> sig(kN);
    for (usize i = 0; i < kN; ++i) {
        const f64 t = keel::as<f64>(i) / kFs;
        sig[i] = 0.6 * keel::sin(kTau * 440.0 * t) + 0.3 * keel::sin(kTau * 880.0 * t);
    }
    const usize n_frames = aud::audio_frame_count(kN, kFs, 0.03, 0.02);
    CHECK(n_frames > 10);
    constexpr usize kNC = 13;
    constexpr usize kCols = kNC + 1;
    Array<f64> mfcc_c(n_frames * kCols);
    Array<f64> mfcc_d(n_frames * kCols);
    Array<f64> mfcc_dd(n_frames * kCols);
    CHECK(aud::mfcc(sig, kFs, kNC, MutMatRef<f64>(mfcc_c.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(mfcc_d.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(mfcc_dd.as_mut_ref(), n_frames, kCols))
              .is_ok());
    for (usize i = 0; i < mfcc_c.size(); ++i) {
        CHECK(keel::is_finite(mfcc_c[i]));
        CHECK(keel::is_finite(mfcc_d[i]));
        CHECK(keel::is_finite(mfcc_dd[i]));
    }
    // Atomic error: undersized delta must fail before mutating coeffs
    Array<f64> sentinel(n_frames * kCols, -999.0);
    f64 tiny_delta[1]{};
    CHECK(aud::mfcc(sig, kFs, kNC, MutMatRef<f64>(sentinel.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(tiny_delta, 1, 1))
              .code == ErrorCode::InvalidArgument);
    CHECK_NEAR(sentinel[0], -999.0, 1e-15);

    Array<f64> gtcc_c(n_frames * kCols);
    Array<f64> gtcc_d(n_frames * kCols);
    Array<f64> gtcc_dd(n_frames * kCols);
    CHECK(aud::gtcc(sig, kFs, kNC, MutMatRef<f64>(gtcc_c.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(gtcc_d.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(gtcc_dd.as_mut_ref(), n_frames, kCols))
              .is_ok());
    for (usize i = 0; i < gtcc_c.size(); ++i) {
        CHECK(keel::is_finite(gtcc_c[i]));
        CHECK(keel::is_finite(gtcc_d[i]));
        CHECK(keel::is_finite(gtcc_dd[i]));
    }
    CHECK(aud::gtcc(sig, kFs, kNC, MutMatRef<f64>(sentinel.as_mut_ref(), n_frames, kCols),
                    MutMatRef<f64>(tiny_delta, 1, 1))
              .code == ErrorCode::InvalidArgument);
    CHECK_NEAR(sentinel[0], -999.0, 1e-15);

    // Huge sample_rate overflow safety in audio_frame_count
    CHECK(aud::audio_frame_count(1000, 1e300, 0.03, 0.02) == 0);
}

void test_pitch_and_harmonic_ratio() {
    constexpr f64 kFs = 8000.0;
    constexpr usize kN = 1600; // 0.2 s
    constexpr f64 kF0 = 200.0;
    Array<f64> tone(kN);
    for (usize i = 0; i < kN; ++i) {
        const f64 t = keel::as<f64>(i) / kFs;
        tone[i] = 1.0 * keel::sin(kTau * kF0 * t) + 0.5 * keel::sin(kTau * 2.0 * kF0 * t) +
                  0.3 * keel::sin(kTau * 3.0 * kF0 * t) + 0.2 * keel::sin(kTau * 4.0 * kF0 * t);
    }

    const usize n_pitch = aud::audio_frame_count(kN, kFs, 0.052, 0.042);
    CHECK(n_pitch > 5);
    Array<f64> f0(n_pitch);

    const aud::PitchMethod methods[5] = {
        aud::PitchMethod::Ncf,
        aud::PitchMethod::Cep,
        aud::PitchMethod::Pef,
        aud::PitchMethod::Lhs,
        aud::PitchMethod::Srh,
    };
    for (usize m = 0; m < 5; ++m) {
        aud::PitchOptions opts{50.0, 400.0, methods[m]};
        CHECK(aud::pitch(tone, kFs, opts, f0).is_ok());
        for (usize i = 1; i + 1 < n_pitch; ++i) {
            CHECK(keel::abs(f0[i] - kF0) < 10.0);
        }
    }

    // Extreme amplitude scaling immunity (1e180) for NCF, CEP, PEF, SRH, HR
    Array<f64> huge_tone(kN);
    for (usize i = 0; i < kN; ++i) {
        huge_tone[i] = tone[i] * 1e180;
    }
    Array<f64> f0_huge(n_pitch);
    CHECK(aud::pitch(huge_tone, kFs, {50.0, 400.0, aud::PitchMethod::Ncf}, f0_huge).is_ok());
    CHECK(keel::abs(f0_huge[n_pitch / 2] - kF0) < 10.0);
    CHECK(aud::pitch(huge_tone, kFs, {50.0, 400.0, aud::PitchMethod::Cep}, f0_huge).is_ok());
    CHECK(keel::abs(f0_huge[n_pitch / 2] - kF0) < 10.0);
    CHECK(aud::pitch(huge_tone, kFs, {50.0, 400.0, aud::PitchMethod::Pef}, f0_huge).is_ok());
    CHECK(keel::abs(f0_huge[n_pitch / 2] - kF0) < 10.0);
    CHECK(aud::pitch(huge_tone, kFs, {50.0, 400.0, aud::PitchMethod::Srh}, f0_huge).is_ok());
    CHECK(keel::abs(f0_huge[n_pitch / 2] - kF0) < 10.0);

    // Constant signal (rank-deficient autocorrelation for Levinson-Durbin in SRH)
    Array<f64> dc_sig(kN, 2.5);
    CHECK(aud::pitch(dc_sig, kFs, {50.0, 400.0, aud::PitchMethod::Srh}, f0_huge).is_ok());
    for (usize i = 0; i < n_pitch; ++i) {
        CHECK(keel::is_finite(f0_huge[i]));
    }

    // High max_freq > fs (regression: NCF must never select lag 0; LHS/SRH must not overflow i64)
    CHECK(aud::pitch(tone, kFs, {50.0, 1e18, aud::PitchMethod::Ncf}, f0_huge).is_ok());
    for (usize i = 0; i < n_pitch; ++i) {
        CHECK(keel::is_finite(f0_huge[i]) && f0_huge[i] > 0.0);
    }
    CHECK(aud::pitch(tone, kFs, {50.0, 1e18, aud::PitchMethod::Lhs}, f0_huge).code == ErrorCode::InvalidArgument);
    CHECK(aud::pitch(tone, kFs, {50.0, 1e18, aud::PitchMethod::Srh}, f0_huge).is_ok());

    const usize n_hr = aud::audio_frame_count(kN, kFs, 0.03, 0.02);
    CHECK(n_hr > 5);
    Array<f64> hr(n_hr);
    CHECK(aud::harmonic_ratio(tone, kFs, hr).is_ok());
    for (usize i = 0; i < n_hr; ++i) {
        CHECK(hr[i] > 0.75 && hr[i] <= 1.0);
    }
    Array<f64> hr_huge(n_hr);
    CHECK(aud::harmonic_ratio(huge_tone, kFs, hr_huge).is_ok());
    for (usize i = 0; i < n_hr; ++i) {
        CHECK(hr_huge[i] > 0.75 && hr_huge[i] <= 1.0);
    }

    // Higher frequency pure tone (440 Hz)
    Array<f64> tone440(kN);
    for (usize i = 0; i < kN; ++i) {
        tone440[i] = keel::sin(kTau * 440.0 * keel::as<f64>(i) / kFs);
    }
    CHECK(aud::harmonic_ratio(tone440, kFs, hr).is_ok());
    for (usize i = 0; i < n_hr; ++i) {
        CHECK(hr[i] > 0.9 && hr[i] <= 1.0);
    }
}

i32 dump_reference(StringRef dir) {
    // 1. Perceptual scales
    {
        const f64 hz[10] = {0.0, 50.0, 100.0, 440.0, 1000.0, 2500.0, 4000.0, 8000.0, 12000.0, 20000.0};
        f64 mel[10]{}, mel_rt[10]{}, bark[10]{}, bark_rt[10]{}, erb[10]{}, erb_rt[10]{};
        if (!aud::hz_to_mel(hz, mel).is_ok()) return 3;
        if (!aud::mel_to_hz(mel, mel_rt).is_ok()) return 3;
        if (!aud::hz_to_bark(hz, bark).is_ok()) return 3;
        if (!aud::bark_to_hz(bark, bark_rt).is_ok()) return 3;
        if (!aud::hz_to_erb(hz, erb).is_ok()) return 3;
        if (!aud::erb_to_hz(erb, erb_rt).is_ok()) return 3;

        const f64 phons[13] = {0.0, 1.0, 2.2, 12.0, 25.0, 40.0, 60.0, 75.0, 110.0, 120.0, 130.0, 144.0, 150.0};
        f64 s1[13]{}, s2[13]{};
        if (!aud::phon_to_sone(phons, false, s1).is_ok()) return 3;
        if (!aud::phon_to_sone(phons, true, s2).is_ok()) return 3;

        const f64 sones[12] = {0.0, 0.0005, 0.001, 0.05, 0.26, 1.0, 4.0, 10.0, 151.0, 337.6, 400.0, 1000.0};
        f64 p1[12]{}, p2[12]{};
        if (!aud::sone_to_phon(sones, false, p1).is_ok()) return 3;
        if (!aud::sone_to_phon(sones, true, p2).is_ok()) return 3;

        if (!write_bin(dir, "scale_hz.bin", hz, 10)) return 2;
        if (!write_bin(dir, "scale_mel.bin", mel, 10)) return 2;
        if (!write_bin(dir, "scale_mel_rt.bin", mel_rt, 10)) return 2;
        if (!write_bin(dir, "scale_bark.bin", bark, 10)) return 2;
        if (!write_bin(dir, "scale_bark_rt.bin", bark_rt, 10)) return 2;
        if (!write_bin(dir, "scale_erb.bin", erb, 10)) return 2;
        if (!write_bin(dir, "scale_erb_rt.bin", erb_rt, 10)) return 2;
        if (!write_bin(dir, "scale_phon.bin", phons, 13)) return 2;
        if (!write_bin(dir, "scale_sone_532_1.bin", s1, 13)) return 2;
        if (!write_bin(dir, "scale_sone_532_2.bin", s2, 13)) return 2;
        if (!write_bin(dir, "scale_sone_in.bin", sones, 12)) return 2;
        if (!write_bin(dir, "scale_phon_532_1.bin", p1, 12)) return 2;
        if (!write_bin(dir, "scale_phon_532_2.bin", p2, 12)) return 2;
    }

    // 2. Spectral descriptors
    {
        constexpr usize M = 16;
        f64 freqs[M]{}, s1[M]{}, s2[M]{};
        c64 c1[M]{}, c2[M]{};
        for (usize i = 0; i < M; ++i) {
            freqs[i] = as<f64>(i) * 125.0;
            const f64 x = as<f64>(i + 1);
            s1[i] = 0.25 + 2.0 * keel::exp(-0.15 * (x - 6.0) * (x - 6.0)) + 0.4 * keel::sin(0.7 * x) * keel::sin(0.7 * x);
            s2[i] = 0.30 + 1.7 * keel::exp(-0.12 * (x - 8.0) * (x - 8.0)) + 0.5 * keel::cos(0.5 * x) * keel::cos(0.5 * x);
            c1[i] = c64(s1[i] * keel::cos(0.3 * x), s1[i] * keel::sin(0.3 * x));
            c2[i] = c64(s2[i] * keel::cos(0.6 * x), -s2[i] * keel::sin(0.4 * x));
        }
        const f64 vals[13] = {
            aud::spectral_centroid(s1, freqs).value(),
            aud::spectral_spread(s1, freqs).value(),
            aud::spectral_skewness(s1, freqs).value(),
            aud::spectral_kurtosis(s1, freqs).value(),
            aud::spectral_rolloff_point(s1, freqs, 0.95).value(),
            aud::spectral_rolloff_point(s1, freqs, 0.50).value(),
            aud::spectral_decrease(s1).value(),
            aud::spectral_slope(s1, freqs).value(),
            aud::spectral_crest(s1).value(),
            aud::spectral_entropy(s1).value(),
            aud::spectral_flatness(s1).value(),
            aud::spectral_flux(s2, s1, 2.0).value(),
            aud::spectral_flux(s2, s1, 1.0).value(),
        };
        const f64 extra[4] = {
            aud::spectral_flux(s2, s1, kInf).value(),
            aud::spectral_flux(c2, c1, 2.0).value(),
            aud::spectral_flux(c2, c1, 1.0).value(),
            aud::spectral_flux(c2, c1, kInf).value(),
        };
        if (!write_bin(dir, "desc_freqs.bin", freqs, M)) return 2;
        if (!write_bin(dir, "desc_s1.bin", s1, M)) return 2;
        if (!write_bin(dir, "desc_s2.bin", s2, M)) return 2;
        if (!write_bin(dir, "desc_c1.bin", c1, M)) return 2;
        if (!write_bin(dir, "desc_c2.bin", c2, M)) return 2;
        if (!write_bin(dir, "desc_vals.bin", vals, 13)) return 2;
        if (!write_bin(dir, "desc_extra.bin", extra, 4)) return 2;
    }

    // 3. Features: Hamming, Mel filterbank, audio_delta
    {
        f64 ham[64]{};
        aud::hamming_periodic(ham);
        if (!write_bin(dir, "hamming_64.bin", ham, 64)) return 2;

        constexpr usize B = 12;
        constexpr usize NFFT = 128;
        constexpr usize H = NFFT / 2 + 1;
        Array<f64> mel_fb(B * H);
        Array<f64> mel_cf(B);
        if (!aud::mel_filterbank(16000.0, B, NFFT, MutMatRef<f64>(mel_fb.as_mut_ref(), B, H), mel_cf).is_ok()) return 3;
        if (!write_bin(dir, "mel_fb.bin", mel_fb.data(), mel_fb.size())) return 2;
        if (!write_bin(dir, "mel_cf.bin", mel_cf.data(), mel_cf.size())) return 2;

        f64 dx[32]{}, dy5[32]{}, dy9[32]{};
        for (usize i = 0; i < 32; ++i) {
            const f64 t = as<f64>(i);
            dx[i] = 0.1 * t * t - 0.7 * t + 2.0 * keel::sin(0.35 * t);
        }
        if (!aud::audio_delta(dx, 5, dy5).is_ok()) return 3;
        if (!aud::audio_delta(dx, 9, dy9).is_ok()) return 3;
        if (!write_bin(dir, "delta_x.bin", dx, 32)) return 2;
        if (!write_bin(dir, "delta_y5.bin", dy5, 32)) return 2;
        if (!write_bin(dir, "delta_y9.bin", dy9, 32)) return 2;
    }

    // 4. Cepstral / Slaney / Gammatone / MFCC / GTCC
    {
        f64 edges[42]{};
        if (!aud::slaney_mel_band_edges(edges).is_ok()) return 3;
        constexpr usize NFFT = 480;
        constexpr usize H = NFFT / 2 + 1;
        Array<f64> sfb(40 * H);
        if (!aud::slaney_mel_filterbank(16000.0, NFFT, edges, MutMatRef<f64>(sfb.as_mut_ref(), 40, H)).is_ok())
            return 3;
        if (!write_bin(dir, "slaney_edges.bin", edges, 42)) return 2;
        if (!write_bin(dir, "slaney_fb.bin", sfb.data(), sfb.size())) return 2;

        const f64 gt_fc[4] = {200.0, 600.0, 1500.0, 3500.0};
        Array<f64> gt_fb(4 * H), gt_fb_unnorm(4 * H);
        if (!aud::gammatone_filterbank(16000.0, gt_fc, NFFT, true, MutMatRef<f64>(gt_fb.as_mut_ref(), 4, H)).is_ok())
            return 3;
        if (!aud::gammatone_filterbank(16000.0, gt_fc, NFFT, false, MutMatRef<f64>(gt_fb_unnorm.as_mut_ref(), 4, H))
                 .is_ok())
            return 3;
        if (!write_bin(dir, "gt_fc.bin", gt_fc, 4)) return 2;
        if (!write_bin(dir, "gt_fb.bin", gt_fb.data(), gt_fb.size())) return 2;
        if (!write_bin(dir, "gt_fb_unnorm.bin", gt_fb_unnorm.data(), gt_fb_unnorm.size())) return 2;

        // Cepstral coefficients (8 bands x 5 frames, 4 coeffs)
        f64 cspec[40]{};
        for (usize f = 0; f < 5; ++f) {
            for (usize b = 0; b < 8; ++b) {
                cspec[b + f * 8] = 0.5 + as<f64>(b + 1) * (1.0 + 0.3 * as<f64>(f)) +
                                   0.4 * keel::cos(0.7 * as<f64>(b) + 0.5 * as<f64>(f));
            }
        }
        f64 c_log[20]{}, c_cbrt[20]{}, c_none[20]{};
        if (!aud::cepstral_coefficients(MatRef<f64>(cspec, 8, 5), 4, aud::CepstralRectification::Log,
                                        MutMatRef<f64>(c_log, 5, 4))
                 .is_ok())
            return 3;
        if (!aud::cepstral_coefficients(MatRef<f64>(cspec, 8, 5), 4, aud::CepstralRectification::CubicRoot,
                                        MutMatRef<f64>(c_cbrt, 5, 4))
                 .is_ok())
            return 3;
        if (!aud::cepstral_coefficients(MatRef<f64>(cspec, 8, 5), 4, aud::CepstralRectification::None,
                                        MutMatRef<f64>(c_none, 5, 4))
                 .is_ok())
            return 3;
        if (!write_bin(dir, "cep_spec.bin", cspec, 40)) return 2;
        if (!write_bin(dir, "cep_log.bin", c_log, 20)) return 2;
        if (!write_bin(dir, "cep_cbrt.bin", c_cbrt, 20)) return 2;
        if (!write_bin(dir, "cep_none.bin", c_none, 20)) return 2;

        const f32 cspec_f32[8] = {0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 2.5f, 1.25f, 0.5f};
        f32 c_log_f32[6]{};
        if (!aud::cepstral_coefficients(MatRef<f32>(cspec_f32, 4, 2), 3, aud::CepstralRectification::Log,
                                        MutMatRef<f32>(c_log_f32, 2, 3))
                 .is_ok())
            return 3;
        if (!write_bin(dir, "cep_spec_f32.bin", cspec_f32, 8)) return 2;
        if (!write_bin(dir, "cep_log_f32.bin", c_log_f32, 6)) return 2;

        // MFCC & GTCC on 16 kHz signal
        constexpr f64 kFs = 16000.0;
        constexpr usize kN = 4000;
        Array<f64> sig(kN);
        for (usize i = 0; i < kN; ++i) {
            const f64 t = as<f64>(i) / kFs;
            sig[i] = 0.6 * keel::sin(kTau * 440.0 * t) + 0.3 * keel::sin(kTau * 880.0 * t) +
                     0.15 * keel::cos(kTau * 1320.0 * t);
        }
        const usize nf = aud::audio_frame_count(kN, kFs, 0.03, 0.02);
        constexpr usize kNC = 13;
        constexpr usize kCols = kNC + 1;
        Array<f64> mc(nf * kCols), md(nf * kCols), mdd(nf * kCols);
        Array<f64> gc(nf * kCols), gd(nf * kCols), gdd(nf * kCols);
        if (!aud::mfcc(sig, kFs, kNC, MutMatRef<f64>(mc.as_mut_ref(), nf, kCols),
                       MutMatRef<f64>(md.as_mut_ref(), nf, kCols), MutMatRef<f64>(mdd.as_mut_ref(), nf, kCols))
                 .is_ok())
            return 3;
        if (!aud::gtcc(sig, kFs, kNC, MutMatRef<f64>(gc.as_mut_ref(), nf, kCols),
                       MutMatRef<f64>(gd.as_mut_ref(), nf, kCols), MutMatRef<f64>(gdd.as_mut_ref(), nf, kCols))
                 .is_ok())
            return 3;
        if (!write_bin(dir, "sig_16k.bin", sig.data(), sig.size())) return 2;
        if (!write_bin(dir, "mfcc_c.bin", mc.data(), mc.size())) return 2;
        if (!write_bin(dir, "mfcc_d.bin", md.data(), md.size())) return 2;
        if (!write_bin(dir, "mfcc_dd.bin", mdd.data(), mdd.size())) return 2;
        if (!write_bin(dir, "gtcc_c.bin", gc.data(), gc.size())) return 2;
        if (!write_bin(dir, "gtcc_d.bin", gd.data(), gd.size())) return 2;
        if (!write_bin(dir, "gtcc_dd.bin", gdd.data(), gdd.size())) return 2;
    }

    // 5. Pitch & Harmonic Ratio on 8 kHz harmonic tone
    {
        constexpr f64 kFs = 8000.0;
        constexpr usize kN = 1600;
        constexpr f64 kF0 = 200.0;
        Array<f64> tone(kN);
        for (usize i = 0; i < kN; ++i) {
            const f64 t = as<f64>(i) / kFs;
            tone[i] = 1.0 * keel::sin(kTau * kF0 * t) + 0.5 * keel::sin(kTau * 2.0 * kF0 * t) +
                      0.3 * keel::sin(kTau * 3.0 * kF0 * t) + 0.2 * keel::sin(kTau * 4.0 * kF0 * t);
        }
        const usize np = aud::audio_frame_count(kN, kFs, 0.052, 0.042);
        Array<f64> p_ncf(np), p_cep(np), p_pef(np), p_lhs(np), p_srh(np);
        if (!aud::pitch(tone, kFs, {50.0, 400.0, aud::PitchMethod::Ncf}, p_ncf).is_ok()) return 3;
        if (!aud::pitch(tone, kFs, {50.0, 400.0, aud::PitchMethod::Cep}, p_cep).is_ok()) return 3;
        if (!aud::pitch(tone, kFs, {50.0, 400.0, aud::PitchMethod::Pef}, p_pef).is_ok()) return 3;
        if (!aud::pitch(tone, kFs, {50.0, 400.0, aud::PitchMethod::Lhs}, p_lhs).is_ok()) return 3;
        if (!aud::pitch(tone, kFs, {50.0, 400.0, aud::PitchMethod::Srh}, p_srh).is_ok()) return 3;

        const usize nhr = aud::audio_frame_count(kN, kFs, 0.03, 0.02);
        Array<f64> hr(nhr);
        if (!aud::harmonic_ratio(tone, kFs, hr).is_ok()) return 3;

        if (!write_bin(dir, "sig_8k.bin", tone.data(), tone.size())) return 2;
        if (!write_bin(dir, "pitch_ncf.bin", p_ncf.data(), p_ncf.size())) return 2;
        if (!write_bin(dir, "pitch_cep.bin", p_cep.data(), p_cep.size())) return 2;
        if (!write_bin(dir, "pitch_pef.bin", p_pef.data(), p_pef.size())) return 2;
        if (!write_bin(dir, "pitch_lhs.bin", p_lhs.data(), p_lhs.size())) return 2;
        if (!write_bin(dir, "pitch_srh.bin", p_srh.data(), p_srh.size())) return 2;
        if (!write_bin(dir, "hr_8k.bin", hr.data(), hr.size())) return 2;
    }

    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc >= 3 && StringRef(argv[1]) == "--dump-ref") {
        return dump_reference(StringRef(argv[2]));
    }

    test_scales();
    test_descriptors();
    test_features();
    test_cepstral_mfcc_gtcc();
    test_pitch_and_harmonic_ratio();

    if (g_failures == 0) {
        keel::println("ALL stem::audio TESTS PASSED");
        return 0;
    }
    keel::eprintln("TOTAL FAILURES: %d", g_failures);
    return 1;
}
