#include "stem/audio.h"

#include "keel/arena.h"
#include "keel/array.h"
#include "keel/math.h"

using namespace keel;

namespace stem::audio {

void hamming_periodic(MutArrayRef<f64> out) noexcept {
    const usize n = out.size();
    if (n == 0) {
        return;
    }
    if (n == 1) {
        out[0] = 1.0;
        return;
    }
    const f64 nf = as<f64>(n);
    for (usize i = 0; i < n; ++i) {
        out[i] = 0.54 - 0.46 * keel::cos(kTau * as<f64>(i) / nf);
    }
}

Error mel_filterbank(f64 sample_rate, usize num_bands, usize fft_len, MutMatRef<f64> fb,
                     MutArrayRef<f64> center_freqs_hz) noexcept {
    if (!(sample_rate > 0.0) || !keel::is_finite(sample_rate) || fft_len == 0) {
        return ErrorCode::InvalidArgument;
    }
    if (num_bands == 0) {
        return Error::ok();
    }
    if (num_bands >= Limits<usize>::kMax - 1) {
        return ErrorCode::InvalidArgument;
    }
    const usize h = fft_len / 2 + 1;
    if (fb.rows() != num_bands || fb.cols() != h || center_freqs_hz.size() < num_bands) {
        return ErrorCode::InvalidArgument;
    }

    f64* fb_ptr = fb.data();
    const usize total = num_bands * h;
    for (usize i = 0; i < total; ++i) {
        fb_ptr[i] = 0.0;
    }

    const f64 mel_max = hz_to_mel(sample_rate * 0.5);
    const f64 denom_bands = as<f64>(num_bands + 1);
    const f64 fft_f = as<f64>(fft_len);

    for (usize b = 0; b < num_bands; ++b) {
        const f64 m_lo = as<f64>(b) / denom_bands * mel_max;
        const f64 m_ce = as<f64>(b + 1) / denom_bands * mel_max;
        const f64 m_hi = as<f64>(b + 2) / denom_bands * mel_max;
        const f64 f_lo = mel_to_hz(m_lo);
        const f64 f_ce = mel_to_hz(m_ce);
        const f64 f_hi = mel_to_hz(m_hi);
        center_freqs_hz[b] = f_ce;

        for (usize k = 0; k < h; ++k) {
            const f64 f = as<f64>(k) * sample_rate / fft_f;
            f64 val = 0.0;
            if (f >= f_lo && f <= f_ce && f_ce > f_lo) {
                val = (f - f_lo) / (f_ce - f_lo);
            } else if (f > f_ce && f <= f_hi && f_hi > f_ce) {
                val = (f_hi - f) / (f_hi - f_ce);
            }
            fb_ptr[b + k * num_bands] = val;
        }
        const f64 bw = f_hi - f_lo;
        if (bw > 0.0) {
            const f64 inv = 2.0 / bw;
            for (usize k = 0; k < h; ++k) {
                fb_ptr[b + k * num_bands] *= inv;
            }
        }
    }
    return Error::ok();
}

Error audio_delta(ArrayRef<f64> x, usize window_length, MutArrayRef<f64> y, Allocator* alloc) {
    return audio_delta(x, window_length, ArrayRef<f64>{}, y, MutArrayRef<f64>{}, alloc);
}

Error audio_delta(ArrayRef<f64> x, usize window_length, ArrayRef<f64> zi, MutArrayRef<f64> y,
                  MutArrayRef<f64> zf, Allocator* alloc) {
    if (window_length < 3 || (window_length & 1u) == 0u ||
        window_length > as<usize>(Limits<i64>::kMax)) {
        return ErrorCode::InvalidArgument;
    }
    const usize n = x.size();
    if (y.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    const usize state_len = window_length - 1;
    if (!zi.empty() && zi.size() < state_len) {
        return ErrorCode::InvalidArgument;
    }
    if (!zf.empty() && zf.size() < state_len) {
        return ErrorCode::InvalidArgument;
    }

    const usize half = window_length / 2;
    f64 denom = 0.0;
    for (usize i = 1; i <= half; ++i) {
        const f64 fi = as<f64>(i);
        denom += fi * fi;
    }
    if (!(denom > 0.0)) {
        denom = 1.0;
    }

    ArenaTemp scratch = keel::get_scratch(alloc);
    Array<f64> b(window_length, scratch.allocator());
    const f64 half_f = as<f64>(half);
    for (usize k = 0; k < window_length; ++k) {
        b[k] = (half_f - as<f64>(k)) / denom;
    }
    Array<f64> z(state_len, 0.0, scratch.allocator());
    if (!zi.empty()) {
        for (usize i = 0; i < state_len; ++i) {
            z[i] = zi[i];
        }
    }

    // Copy input if y partially overlaps x at a higher address (`x < y < x + n`),
    // where forward writes to y[i] would clobber unread x[j > i].
    const f64* x_src = x.data();
    Array<f64> x_copy(0, scratch.allocator());
    if (n > 0 && x.data() != nullptr && y.data() != nullptr) {
        const usize x_addr = reinterpret_cast<usize>(x.data());
        const usize y_addr = reinterpret_cast<usize>(y.data());
        if (y_addr > x_addr && (y_addr - x_addr) < n * sizeof(f64)) {
            x_copy.resize(n);
            for (usize i = 0; i < n; ++i) {
                x_copy[i] = x[i];
            }
            x_src = x_copy.data();
        }
    }

    for (usize i = 0; i < n; ++i) {
        const f64 xv = x_src[i];
        y[i] = b[0] * xv + z[0];
        for (usize k = 0; k + 1 < state_len; ++k) {
            z[k] = b[k + 1] * xv + z[k + 1];
        }
        z[state_len - 1] = b[window_length - 1] * xv;
    }

    if (!zf.empty()) {
        for (usize i = 0; i < state_len; ++i) {
            zf[i] = z[i];
        }
    }
    return Error::ok();
}

void hamming_periodic(MutArrayRef<f32> out) noexcept {
    const usize n = out.size();
    if (n == 0) {
        return;
    }
    if (n == 1) {
        out[0] = 1.0f;
        return;
    }
    const f64 nf = as<f64>(n);
    for (usize i = 0; i < n; ++i) {
        out[i] = as<f32>(0.54 - 0.46 * keel::cos(kTau * as<f64>(i) / nf));
    }
}

Error mel_filterbank(f32 sample_rate, usize num_bands, usize fft_len, MutMatRef<f32> fb,
                     MutArrayRef<f32> center_freqs_hz) noexcept {
    if (!(sample_rate > 0.0f) || !keel::is_finite(sample_rate) || fft_len == 0) {
        return ErrorCode::InvalidArgument;
    }
    if (num_bands == 0) {
        return Error::ok();
    }
    if (num_bands >= Limits<usize>::kMax - 1) {
        return ErrorCode::InvalidArgument;
    }
    const usize h = fft_len / 2 + 1;
    if (fb.rows() != num_bands || fb.cols() != h || center_freqs_hz.size() < num_bands) {
        return ErrorCode::InvalidArgument;
    }

    ArenaTemp scratch = keel::get_scratch();
    Array<f64> fb64(num_bands * h, scratch.allocator());
    Array<f64> cf64(num_bands, scratch.allocator());
    KEEL_TRY(mel_filterbank(as<f64>(sample_rate), num_bands, fft_len,
                            MutMatRef<f64>(fb64.as_mut_ref(), num_bands, h), cf64.as_mut_ref()));
    f32* dst = fb.data();
    for (usize i = 0; i < fb64.size(); ++i) {
        dst[i] = as<f32>(fb64[i]);
    }
    for (usize b = 0; b < num_bands; ++b) {
        center_freqs_hz[b] = as<f32>(cf64[b]);
    }
    return Error::ok();
}

Error audio_delta(ArrayRef<f32> x, usize window_length, MutArrayRef<f32> y, Allocator* alloc) {
    return audio_delta(x, window_length, ArrayRef<f32>{}, y, MutArrayRef<f32>{}, alloc);
}

Error audio_delta(ArrayRef<f32> x, usize window_length, ArrayRef<f32> zi, MutArrayRef<f32> y,
                  MutArrayRef<f32> zf, Allocator* alloc) {
    if (window_length < 3 || (window_length & 1u) == 0u ||
        window_length > as<usize>(Limits<i64>::kMax)) {
        return ErrorCode::InvalidArgument;
    }
    const usize n = x.size();
    if (y.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    const usize state_len = window_length - 1;
    if (!zi.empty() && zi.size() < state_len) {
        return ErrorCode::InvalidArgument;
    }
    if (!zf.empty() && zf.size() < state_len) {
        return ErrorCode::InvalidArgument;
    }

    ArenaTemp scratch = keel::get_scratch(alloc);
    Array<f64> x64(n, scratch.allocator());
    Array<f64> y64(n, scratch.allocator());
    Array<f64> zi64(zi.empty() ? 0u : state_len, scratch.allocator());
    Array<f64> zf64(zf.empty() ? 0u : state_len, scratch.allocator());
    for (usize i = 0; i < n; ++i) {
        x64[i] = as<f64>(x[i]);
    }
    for (usize i = 0; i < zi64.size(); ++i) {
        zi64[i] = as<f64>(zi[i]);
    }
    KEEL_TRY(audio_delta(x64.as_ref(), window_length, zi64.as_ref(), y64.as_mut_ref(),
                         zf64.as_mut_ref(), scratch.allocator()));
    for (usize i = 0; i < n; ++i) {
        y[i] = as<f32>(y64[i]);
    }
    for (usize i = 0; i < zf64.size(); ++i) {
        zf[i] = as<f32>(zf64[i]);
    }
    return Error::ok();
}

} // namespace stem::audio
