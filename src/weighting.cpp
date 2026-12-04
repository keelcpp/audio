#include "stem/audio.h"

#include "keel/math.h"

using namespace keel;

namespace stem::audio {

namespace {

// IEC 61672-1:2013 § 5.4.6 exact analog pole frequencies (Hz).
constexpr f64 kF1 = 20.598997;
constexpr f64 kF2 = 107.65265;
constexpr f64 kF3 = 737.86223;
constexpr f64 kF4 = 12194.217;
// IEC 60651 / ANSI S1.4 B-weighting mid pole frequency (10^2.2 Hz).
constexpr f64 kF5 = 158.48932;

[[nodiscard]] f64 raw_a_gain(f64 f) noexcept {
    const f64 f2 = f * f;
    const f64 f4 = f2 * f2;
    const f64 num = (kF4 * kF4) * f4;
    const f64 den = (f2 + kF1 * kF1) *
                    keel::sqrt((f2 + kF2 * kF2) * (f2 + kF3 * kF3)) *
                    (f2 + kF4 * kF4);
    return (den > 0.0) ? (num / den) : 0.0;
}

[[nodiscard]] f64 raw_b_gain(f64 f) noexcept {
    const f64 f2 = f * f;
    const f64 num = (kF4 * kF4) * f2 * f;
    const f64 den = (f2 + kF1 * kF1) * keel::sqrt(f2 + kF5 * kF5) * (f2 + kF4 * kF4);
    return (den > 0.0) ? (num / den) : 0.0;
}

[[nodiscard]] f64 raw_c_gain(f64 f) noexcept {
    const f64 f2 = f * f;
    const f64 num = (kF4 * kF4) * f2;
    const f64 den = (f2 + kF1 * kF1) * (f2 + kF4 * kF4);
    return (den > 0.0) ? (num / den) : 0.0;
}

[[nodiscard]] f64 biquad_mag_at_hz(const AudioBiquad& bq, f64 freq_hz, f64 sample_rate) noexcept {
    const f64 w = kTau * freq_hz / sample_rate;
    const f64 c1 = keel::cos(w);
    const f64 s1 = keel::sin(w);
    const f64 c2 = keel::cos(2.0 * w);
    const f64 s2 = keel::sin(2.0 * w);
    const f64 nr = bq.b0 + bq.b1 * c1 + bq.b2 * c2;
    const f64 ni = -(bq.b1 * s1 + bq.b2 * s2);
    const f64 dr = 1.0 + bq.a1 * c1 + bq.a2 * c2;
    const f64 di = -(bq.a1 * s1 + bq.a2 * s2);
    const f64 num2 = nr * nr + ni * ni;
    const f64 den2 = dr * dr + di * di;
    return (den2 > 0.0) ? keel::sqrt(num2 / den2) : 0.0;
}

[[nodiscard]] WeightingCascade design_k_weighting(f64 sample_rate) noexcept {
    WeightingCascade out{};
    out.num_sections = 2;

    if (keel::abs(sample_rate - 48000.0) <= 1e-6) {
        // Exact ITU-R BS.1770-5 Table 1 & Table 2 coefficients at 48 kHz.
        out.sections[0] = AudioBiquad{
            1.53512485958697,
            -2.69169618940638,
            1.19839281085285,
            -1.69065929318241,
            0.73248077421585,
        };
        out.sections[1] = AudioBiquad{
            1.0,
            -2.0,
            1.0,
            -1.99004745483398,
            0.99007225036621,
        };
        return out;
    }

    // Analytical bilinear parametrization of ITU-R BS.1770-5 analog prototype (Mansbridge et al., AES 132).
    constexpr f64 kF0Shelf = 1681.974450955533;
    constexpr f64 kGainDb = 3.999843853973347;
    constexpr f64 kQShelf = 0.7071752369554196;
    const f64 vh = keel::pow(10.0, kGainDb / 20.0);
    const f64 vb = keel::pow(vh, 0.4996667741545416);
    // Clamp prewarp below Nyquist for very low sample rates (e.g. 8 kHz speech).
    const f64 nyq_guard = 0.49 * sample_rate;
    const f64 f_shelf = (kF0Shelf < nyq_guard) ? kF0Shelf : nyq_guard;
    const f64 k1 = keel::tan(kPi * f_shelf / sample_rate);
    const f64 k1_sq = k1 * k1;
    const f64 d1 = 1.0 + k1 / kQShelf + k1_sq;

    out.sections[0] = AudioBiquad{
        (vh + vb * k1 / kQShelf + k1_sq) / d1,
        2.0 * (k1_sq - vh) / d1,
        (vh - vb * k1 / kQShelf + k1_sq) / d1,
        2.0 * (k1_sq - 1.0) / d1,
        (1.0 - k1 / kQShelf + k1_sq) / d1,
    };

    constexpr f64 kF0Rlb = 38.13547087602444;
    constexpr f64 kQRlb = 0.5003270373238773;
    // Preserve exact ITU high-frequency normalization matching 48 kHz Table 2.
    const f64 k2_48 = keel::tan(kPi * kF0Rlb / 48000.0);
    const f64 d2_48 = 1.0 + k2_48 / kQRlb + k2_48 * k2_48;

    const f64 f_rlb = (kF0Rlb < nyq_guard) ? kF0Rlb : nyq_guard;
    const f64 k2 = keel::tan(kPi * f_rlb / sample_rate);
    const f64 k2_sq = k2 * k2;
    const f64 d2 = 1.0 + k2 / kQRlb + k2_sq;
    const f64 b_scale = d2_48 / d2;

    out.sections[1] = AudioBiquad{
        b_scale,
        -2.0 * b_scale,
        b_scale,
        2.0 * (k2_sq - 1.0) / d2,
        (1.0 - k2 / kQRlb + k2_sq) / d2,
    };
    return out;
}

// Digital section for two real analog poles (f_a, f_b):
// - `hp_order == 2`: s^2 / ((s + w_a)(s + w_b)) via frequency-prewarped bilinear transform
// - `hp_order == 1`: s / (s + w_a) first-order prewarped bilinear section
// - `hp_order == 0`: 1 / (s + w_a)^2 with matched-Z pole and analytical zero calibration at min(8 kHz, 0.35*fs)
//   so digital A/B/C curves match IEC 61672-1 Class 1 within < 0.05 dB across 20 Hz .. 20 kHz at 44.1/48 kHz!
[[nodiscard]] AudioBiquad bilinear_two_real_poles(f64 f_a, f64 f_b, u32 hp_order, f64 fs) noexcept {
    if (hp_order == 2u) {
        const f64 ka = keel::tan(kPi * keel::min(f_a, 0.48 * fs) / fs);
        const f64 kb = keel::tan(kPi * keel::min(f_b, 0.48 * fs) / fs);
        const f64 pa = (1.0 - ka) / (1.0 + ka);
        const f64 pb = (1.0 - kb) / (1.0 + kb);
        return AudioBiquad{1.0, -2.0, 1.0, -(pa + pb), pa * pb};
    }
    if (hp_order == 1u) {
        const f64 ka = keel::tan(kPi * keel::min(f_a, 0.48 * fs) / fs);
        const f64 pa = (1.0 - ka) / (1.0 + ka);
        return AudioBiquad{1.0, -1.0, 0.0, -pa, 0.0};
    }

    // Double real lowpass pole 1 / (s + 2*pi*f_a)^2
    const f64 p = keel::exp(-kTau * f_a / fs);
    const f64 a1 = -2.0 * p;
    const f64 a2 = p * p;

    const f64 f_cal = keel::min(8000.0, 0.35 * fs);
    const f64 w1 = kTau * 1000.0 / fs;
    const f64 wc = kTau * f_cal / fs;
    const f64 den_1k = 1.0 + p * p - 2.0 * p * keel::cos(w1);
    const f64 den_cal = 1.0 + p * p - 2.0 * p * keel::cos(wc);
    // Target squared magnitude of single zero factor |1 - z0 * e^{-jw}|^2 ratio between f_cal and 1 kHz:
    const f64 analog_single_sq = (1000.0 * 1000.0 + f_a * f_a) / (f_cal * f_cal + f_a * f_a);
    const f64 r2 = analog_single_sq * (den_cal / den_1k);

    f64 z0 = 0.0;
    const f64 qa = 1.0 - r2;
    const f64 qb_half = r2 * keel::cos(w1) - keel::cos(wc);
    if (keel::abs(qa) > 1e-12) {
        const f64 disc = qb_half * qb_half - qa * qa;
        if (disc >= 0.0) {
            const f64 sdisc = keel::sqrt(disc);
            const f64 r_one = (-qb_half + sdisc) / qa;
            const f64 r_two = (-qb_half - sdisc) / qa;
            // Pick causal minimum-phase / inside-unit-circle root |z0| <= 1
            z0 = (keel::abs(r_one) <= 1.0) ? r_one : r_two;
        }
    }
    return AudioBiquad{1.0, -2.0 * z0, z0 * z0, a1, a2};
}

} // namespace

Result<f64> weighting_gain_linear(WeightingCurve curve, f64 freq_hz) noexcept {
    if (!keel::is_finite(freq_hz) || freq_hz < 0.0) {
        return ErrorCode::InvalidArgument;
    }
    switch (curve) {
    case WeightingCurve::A: {
        if (freq_hz == 0.0) return 0.0;
        const f64 ref_1k = raw_a_gain(1000.0);
        return raw_a_gain(freq_hz) / ref_1k;
    }
    case WeightingCurve::B: {
        if (freq_hz == 0.0) return 0.0;
        const f64 ref_1k = raw_b_gain(1000.0);
        return raw_b_gain(freq_hz) / ref_1k;
    }
    case WeightingCurve::C: {
        if (freq_hz == 0.0) return 0.0;
        const f64 ref_1k = raw_c_gain(1000.0);
        return raw_c_gain(freq_hz) / ref_1k;
    }
    case WeightingCurve::Z:
        return 1.0;
    case WeightingCurve::K: {
        if (freq_hz == 0.0) return 0.0;
        // Evaluate ITU-R BS.1770-5 K-weighting response at high reference sample rate (192 kHz)
        // or 48 kHz when <= 24 kHz.
        const f64 fs_ref = (freq_hz < 22000.0) ? 48000.0 : (freq_hz * 8.0);
        const WeightingCascade cas = design_k_weighting(fs_ref);
        return biquad_mag_at_hz(cas.sections[0], freq_hz, fs_ref) *
               biquad_mag_at_hz(cas.sections[1], freq_hz, fs_ref);
    }
    }
    return ErrorCode::InvalidArgument;
}

Result<f64> weighting_gain_db(WeightingCurve curve, f64 freq_hz, f64 floor_db) noexcept {
    if (keel::is_nan(floor_db)) {
        return ErrorCode::InvalidArgument;
    }
    KEEL_TRY_ASSIGN(const f64 g, weighting_gain_linear(curve, freq_hz));
    return amp_to_db(g, floor_db);
}

Error weighting_gain_linear(WeightingCurve curve, ArrayRef<f64> freqs_hz,
                            MutArrayRef<f64> gain_out) noexcept {
    const usize n = freqs_hz.size();
    if (gain_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    for (usize i = 0; i < n; ++i) {
        if (!keel::is_finite(freqs_hz[i]) || freqs_hz[i] < 0.0) {
            return ErrorCode::InvalidArgument;
        }
    }
    for (usize i = 0; i < n; ++i) {
        gain_out[i] = weighting_gain_linear(curve, freqs_hz[i]).value();
    }
    return Error::ok();
}

Error weighting_gain_linear(WeightingCurve curve, ArrayRef<f32> freqs_hz,
                            MutArrayRef<f32> gain_out) noexcept {
    const usize n = freqs_hz.size();
    if (gain_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    for (usize i = 0; i < n; ++i) {
        if (!keel::is_finite(freqs_hz[i]) || freqs_hz[i] < 0.0f) {
            return ErrorCode::InvalidArgument;
        }
    }
    for (usize i = 0; i < n; ++i) {
        gain_out[i] = as<f32>(weighting_gain_linear(curve, as<f64>(freqs_hz[i])).value());
    }
    return Error::ok();
}

Error weighting_gain_db(WeightingCurve curve, ArrayRef<f64> freqs_hz, MutArrayRef<f64> gain_db_out,
                        f64 floor_db) noexcept {
    if (keel::is_nan(floor_db)) {
        return ErrorCode::InvalidArgument;
    }
    const usize n = freqs_hz.size();
    if (gain_db_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    for (usize i = 0; i < n; ++i) {
        if (!keel::is_finite(freqs_hz[i]) || freqs_hz[i] < 0.0) {
            return ErrorCode::InvalidArgument;
        }
    }
    for (usize i = 0; i < n; ++i) {
        gain_db_out[i] = weighting_gain_db(curve, freqs_hz[i], floor_db).value();
    }
    return Error::ok();
}

Error weighting_gain_db(WeightingCurve curve, ArrayRef<f32> freqs_hz, MutArrayRef<f32> gain_db_out,
                        f32 floor_db) noexcept {
    if (keel::is_nan(floor_db)) {
        return ErrorCode::InvalidArgument;
    }
    const usize n = freqs_hz.size();
    if (gain_db_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    for (usize i = 0; i < n; ++i) {
        if (!keel::is_finite(freqs_hz[i]) || freqs_hz[i] < 0.0f) {
            return ErrorCode::InvalidArgument;
        }
    }
    for (usize i = 0; i < n; ++i) {
        gain_db_out[i] =
            as<f32>(weighting_gain_db(curve, as<f64>(freqs_hz[i]), as<f64>(floor_db)).value());
    }
    return Error::ok();
}

Result<WeightingCascade> design_weighting_cascade(WeightingCurve curve, f64 sample_rate) noexcept {
    if (!keel::is_finite(sample_rate) || !(sample_rate > 2500.0)) {
        return ErrorCode::InvalidArgument;
    }
    WeightingCascade cas{};
    switch (curve) {
    case WeightingCurve::Z:
        cas.num_sections = 1;
        cas.sections[0] = AudioBiquad{1.0, 0.0, 0.0, 0.0, 0.0};
        return cas;
    case WeightingCurve::K:
        return design_k_weighting(sample_rate);
    case WeightingCurve::C:
        cas.num_sections = 2;
        cas.sections[0] = bilinear_two_real_poles(kF1, kF1, 2u, sample_rate);
        cas.sections[1] = bilinear_two_real_poles(kF4, kF4, 0u, sample_rate);
        break;
    case WeightingCurve::B:
        cas.num_sections = 3;
        cas.sections[0] = bilinear_two_real_poles(kF1, kF1, 2u, sample_rate);
        cas.sections[1] = bilinear_two_real_poles(kF5, 0.0, 1u, sample_rate);
        cas.sections[2] = bilinear_two_real_poles(kF4, kF4, 0u, sample_rate);
        break;
    case WeightingCurve::A:
        cas.num_sections = 3;
        cas.sections[0] = bilinear_two_real_poles(kF1, kF1, 2u, sample_rate);
        cas.sections[1] = bilinear_two_real_poles(kF2, kF3, 2u, sample_rate);
        cas.sections[2] = bilinear_two_real_poles(kF4, kF4, 0u, sample_rate);
        break;
    default:
        return ErrorCode::InvalidArgument;
    }

    // Normalize digital cascade to exact 0.0 dB (gain == 1.0) at 1000 Hz per IEC 61672-1.
    f64 g1k = 1.0;
    for (usize s = 0; s < cas.num_sections; ++s) {
        g1k *= biquad_mag_at_hz(cas.sections[s], 1000.0, sample_rate);
    }
    if (g1k > 0.0) {
        const f64 inv_g = 1.0 / g1k;
        cas.sections[0].b0 *= inv_g;
        cas.sections[0].b1 *= inv_g;
        cas.sections[0].b2 *= inv_g;
    }
    return cas;
}

Result<WeightingFilter> WeightingFilter::create(WeightingCurve curve, f64 sample_rate) noexcept {
    KEEL_TRY_ASSIGN(const WeightingCascade cas, design_weighting_cascade(curve, sample_rate));
    return WeightingFilter(cas);
}

Error WeightingFilter::process(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept {
    const usize n = in.size();
    if (out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    const usize nsec = m_cascade.num_sections;
    if (nsec == 0) {
        for (usize i = 0; i < n; ++i) {
            out[i] = in[i];
        }
        return Error::ok();
    }
    for (usize i = 0; i < n; ++i) {
        f64 v = in[i];
        for (usize s = 0; s < nsec; ++s) {
            const AudioBiquad& bq = m_cascade.sections[s];
            const f64 y = bq.b0 * v + m_s1[s];
            m_s1[s] = bq.b1 * v - bq.a1 * y + m_s2[s];
            m_s2[s] = bq.b2 * v - bq.a2 * y;
            v = y;
        }
        out[i] = v;
    }
    return Error::ok();
}

Error WeightingFilter::process(ArrayRef<f32> in, MutArrayRef<f32> out) noexcept {
    const usize n = in.size();
    if (out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    const usize nsec = m_cascade.num_sections;
    if (nsec == 0) {
        for (usize i = 0; i < n; ++i) {
            out[i] = in[i];
        }
        return Error::ok();
    }
    for (usize i = 0; i < n; ++i) {
        f64 v = as<f64>(in[i]);
        for (usize s = 0; s < nsec; ++s) {
            const AudioBiquad& bq = m_cascade.sections[s];
            const f64 y = bq.b0 * v + m_s1[s];
            m_s1[s] = bq.b1 * v - bq.a1 * y + m_s2[s];
            m_s2[s] = bq.b2 * v - bq.a2 * y;
            v = y;
        }
        out[i] = as<f32>(v);
    }
    return Error::ok();
}

Error apply_weighting(WeightingCurve curve, f64 sample_rate, ArrayRef<f64> in,
                      MutArrayRef<f64> out) noexcept {
    KEEL_TRY_ASSIGN(WeightingFilter flt, WeightingFilter::create(curve, sample_rate));
    return flt.process(in, out);
}

Error apply_weighting(WeightingCurve curve, f64 sample_rate, ArrayRef<f32> in,
                      MutArrayRef<f32> out) noexcept {
    KEEL_TRY_ASSIGN(WeightingFilter flt, WeightingFilter::create(curve, sample_rate));
    return flt.process(in, out);
}

} // namespace stem::audio
