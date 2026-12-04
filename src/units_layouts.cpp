#include "stem/audio.h"

#include "keel/math.h"

using namespace keel;

namespace stem::audio {

namespace {

template <typename T>
[[nodiscard]] bool slices_overlap_forward(const T* in_ptr, const T* out_ptr, usize n) noexcept {
    if (n == 0 || in_ptr == nullptr || out_ptr == nullptr) {
        return false;
    }
    const usize in_addr = reinterpret_cast<usize>(in_ptr);
    const usize out_addr = reinterpret_cast<usize>(out_ptr);
    const usize span = n * sizeof(T);
    return out_addr > in_addr && (out_addr - in_addr) < span;
}

template <typename T, typename Fn>
Error map_slice_safe(ArrayRef<T> in, MutArrayRef<T> out, Fn fn) noexcept {
    const usize n = in.size();
    if (out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    if (slices_overlap_forward(in.data(), out.data(), n)) {
        for (usize i = n; i > 0; --i) {
            const usize idx = i - 1u;
            out[idx] = fn(in[idx]);
        }
    } else {
        for (usize i = 0; i < n; ++i) {
            out[i] = fn(in[i]);
        }
    }
    return Error::ok();
}

} // namespace

// ============================================================================
// Decibel, Gain & MIDI / Musical Pitch Units
// ============================================================================

f64 amp_to_db(f64 amp, f64 floor_db) noexcept {
    if (keel::is_nan(amp) || keel::is_nan(floor_db)) {
        return kNaN;
    }
    const f64 a = keel::abs(amp);
    if (a == 0.0) {
        return floor_db;
    }
    if (keel::is_inf(a)) {
        return kInf;
    }
    const f64 db = 20.0 * keel::log10(a);
    return (db < floor_db) ? floor_db : db;
}

f64 db_to_amp(f64 db) noexcept {
    if (keel::is_nan(db)) {
        return kNaN;
    }
    if (db == -kInf) {
        return 0.0;
    }
    return keel::pow(10.0, db * 0.05);
}

f64 power_to_db(f64 power, f64 floor_db) noexcept {
    if (keel::is_nan(power) || keel::is_nan(floor_db) || power < 0.0) {
        return kNaN;
    }
    if (power == 0.0) {
        return floor_db;
    }
    if (keel::is_inf(power)) {
        return kInf;
    }
    const f64 db = 10.0 * keel::log10(power);
    return (db < floor_db) ? floor_db : db;
}

f64 db_to_power(f64 db) noexcept {
    if (keel::is_nan(db)) {
        return kNaN;
    }
    if (db == -kInf) {
        return 0.0;
    }
    return keel::pow(10.0, db * 0.1);
}

f32 amp_to_db(f32 amp, f32 floor_db) noexcept {
    return as<f32>(amp_to_db(as<f64>(amp), as<f64>(floor_db)));
}

f32 db_to_amp(f32 db) noexcept {
    return as<f32>(db_to_amp(as<f64>(db)));
}

f32 power_to_db(f32 power, f32 floor_db) noexcept {
    return as<f32>(power_to_db(as<f64>(power), as<f64>(floor_db)));
}

f32 db_to_power(f32 db) noexcept {
    return as<f32>(db_to_power(as<f64>(db)));
}

Error amp_to_db(ArrayRef<f64> in, MutArrayRef<f64> out, f64 floor_db) noexcept {
    return map_slice_safe(in, out, [floor_db](f64 x) noexcept { return amp_to_db(x, floor_db); });
}

Error db_to_amp(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept {
    return map_slice_safe(in, out, [](f64 x) noexcept { return db_to_amp(x); });
}

Error power_to_db(ArrayRef<f64> in, MutArrayRef<f64> out, f64 floor_db) noexcept {
    return map_slice_safe(in, out, [floor_db](f64 x) noexcept { return power_to_db(x, floor_db); });
}

Error db_to_power(ArrayRef<f64> in, MutArrayRef<f64> out) noexcept {
    return map_slice_safe(in, out, [](f64 x) noexcept { return db_to_power(x); });
}

Error amp_to_db(ArrayRef<f32> in, MutArrayRef<f32> out, f32 floor_db) noexcept {
    return map_slice_safe(in, out, [floor_db](f32 x) noexcept { return amp_to_db(x, floor_db); });
}

Error db_to_amp(ArrayRef<f32> in, MutArrayRef<f32> out) noexcept {
    return map_slice_safe(in, out, [](f32 x) noexcept { return db_to_amp(x); });
}

Error power_to_db(ArrayRef<f32> in, MutArrayRef<f32> out, f32 floor_db) noexcept {
    return map_slice_safe(in, out, [floor_db](f32 x) noexcept { return power_to_db(x, floor_db); });
}

Error db_to_power(ArrayRef<f32> in, MutArrayRef<f32> out) noexcept {
    return map_slice_safe(in, out, [](f32 x) noexcept { return db_to_power(x); });
}

f64 hz_to_midi(f64 hz, f64 a4_hz) noexcept {
    if (keel::is_nan(hz) || keel::is_nan(a4_hz) || !(hz > 0.0) || !(a4_hz > 0.0) ||
        keel::is_inf(a4_hz)) {
        return kNaN;
    }
    return 69.0 + 12.0 * keel::log2(hz / a4_hz);
}

f64 midi_to_hz(f64 midi, f64 a4_hz) noexcept {
    if (keel::is_nan(midi) || keel::is_nan(a4_hz) || !(a4_hz > 0.0)) {
        return kNaN;
    }
    return a4_hz * keel::exp2((midi - 69.0) / 12.0);
}

f32 hz_to_midi(f32 hz, f32 a4_hz) noexcept {
    return as<f32>(hz_to_midi(as<f64>(hz), as<f64>(a4_hz)));
}

f32 midi_to_hz(f32 midi, f32 a4_hz) noexcept {
    return as<f32>(midi_to_hz(as<f64>(midi), as<f64>(a4_hz)));
}

Error hz_to_midi(ArrayRef<f64> in, MutArrayRef<f64> out, f64 a4_hz) noexcept {
    return map_slice_safe(in, out, [a4_hz](f64 x) noexcept { return hz_to_midi(x, a4_hz); });
}

Error midi_to_hz(ArrayRef<f64> in, MutArrayRef<f64> out, f64 a4_hz) noexcept {
    return map_slice_safe(in, out, [a4_hz](f64 x) noexcept { return midi_to_hz(x, a4_hz); });
}

Error hz_to_midi(ArrayRef<f32> in, MutArrayRef<f32> out, f32 a4_hz) noexcept {
    return map_slice_safe(in, out, [a4_hz](f32 x) noexcept { return hz_to_midi(x, a4_hz); });
}

Error midi_to_hz(ArrayRef<f32> in, MutArrayRef<f32> out, f32 a4_hz) noexcept {
    return map_slice_safe(in, out, [a4_hz](f32 x) noexcept { return midi_to_hz(x, a4_hz); });
}

// ============================================================================
// Surround Speaker Roles, Arrangements & Mixdown
// ============================================================================

usize arrangement_channel_count(ChannelArrangement arr) noexcept {
    switch (arr) {
    case ChannelArrangement::Custom:
        return 0;
    case ChannelArrangement::Mono:
        return 1;
    case ChannelArrangement::Stereo:
        return 2;
    case ChannelArrangement::Stereo21:
    case ChannelArrangement::Lcr:
        return 3;
    case ChannelArrangement::Quad:
        return 4;
    case ChannelArrangement::Surround41:
    case ChannelArrangement::Surround50:
        return 5;
    case ChannelArrangement::Surround51:
        return 6;
    case ChannelArrangement::Surround71:
        return 8;
    case ChannelArrangement::Atmos514:
        return 10;
    case ChannelArrangement::Atmos714:
        return 12;
    }
    return 0;
}

Error arrangement_roles(ChannelArrangement arr, MutArrayRef<SpeakerRole> roles_out) noexcept {
    const usize needed = arrangement_channel_count(arr);
    if (needed == 0 || roles_out.size() < needed) {
        return ErrorCode::InvalidArgument;
    }
    using R = SpeakerRole;
    switch (arr) {
    case ChannelArrangement::Mono:
        roles_out[0] = R::Mono;
        break;
    case ChannelArrangement::Stereo:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        break;
    case ChannelArrangement::Stereo21:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Lfe;
        break;
    case ChannelArrangement::Lcr:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        break;
    case ChannelArrangement::Quad:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::SurroundLeft;
        roles_out[3] = R::SurroundRight;
        break;
    case ChannelArrangement::Surround41:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Lfe;
        roles_out[3] = R::SurroundLeft;
        roles_out[4] = R::SurroundRight;
        break;
    case ChannelArrangement::Surround50:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        roles_out[3] = R::SurroundLeft;
        roles_out[4] = R::SurroundRight;
        break;
    case ChannelArrangement::Surround51:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        roles_out[3] = R::Lfe;
        roles_out[4] = R::SurroundLeft;
        roles_out[5] = R::SurroundRight;
        break;
    case ChannelArrangement::Surround71:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        roles_out[3] = R::Lfe;
        roles_out[4] = R::SurroundLeft;
        roles_out[5] = R::SurroundRight;
        roles_out[6] = R::RearLeft;
        roles_out[7] = R::RearRight;
        break;
    case ChannelArrangement::Atmos514:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        roles_out[3] = R::Lfe;
        roles_out[4] = R::SurroundLeft;
        roles_out[5] = R::SurroundRight;
        roles_out[6] = R::TopFrontLeft;
        roles_out[7] = R::TopFrontRight;
        roles_out[8] = R::TopRearLeft;
        roles_out[9] = R::TopRearRight;
        break;
    case ChannelArrangement::Atmos714:
        roles_out[0] = R::Left;
        roles_out[1] = R::Right;
        roles_out[2] = R::Center;
        roles_out[3] = R::Lfe;
        roles_out[4] = R::SurroundLeft;
        roles_out[5] = R::SurroundRight;
        roles_out[6] = R::RearLeft;
        roles_out[7] = R::RearRight;
        roles_out[8] = R::TopFrontLeft;
        roles_out[9] = R::TopFrontRight;
        roles_out[10] = R::TopRearLeft;
        roles_out[11] = R::TopRearRight;
        break;
    case ChannelArrangement::Custom:
        return ErrorCode::InvalidArgument;
    }
    return Error::ok();
}

f64 speaker_bs1770_weight(SpeakerRole role) noexcept {
    switch (role) {
    case SpeakerRole::None:
    case SpeakerRole::Lfe:
        return 0.0;
    case SpeakerRole::SurroundLeft:
    case SpeakerRole::SurroundRight:
    case SpeakerRole::RearLeft:
    case SpeakerRole::RearRight:
    case SpeakerRole::RearCenter:
    case SpeakerRole::SideLeft:
    case SpeakerRole::SideRight:
    case SpeakerRole::TopRearLeft:
    case SpeakerRole::TopRearCenter:
    case SpeakerRole::TopRearRight:
        return 1.41;
    case SpeakerRole::Mono:
    case SpeakerRole::Left:
    case SpeakerRole::Right:
    case SpeakerRole::Center:
    case SpeakerRole::FrontLeftCenter:
    case SpeakerRole::FrontRightCenter:
    case SpeakerRole::TopCenter:
    case SpeakerRole::TopFrontLeft:
    case SpeakerRole::TopFrontCenter:
    case SpeakerRole::TopFrontRight:
        return 1.0;
    }
    return 1.0;
}

namespace {

template <typename T>
Error lr_to_ms_impl(ArrayRef<T> left, ArrayRef<T> right, MutArrayRef<T> mid_out,
                    MutArrayRef<T> side_out) noexcept {
    const usize n = left.size();
    if (right.size() != n || mid_out.size() < n || side_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    if (mid_out.data() == side_out.data() && n > 0) {
        return ErrorCode::InvalidArgument;
    }
    const T half = as<T>(0.5);
    for (usize i = 0; i < n; ++i) {
        const T l = left[i];
        const T r = right[i];
        mid_out[i] = half * (l + r);
        side_out[i] = half * (l - r);
    }
    return Error::ok();
}

template <typename T>
Error ms_to_lr_impl(ArrayRef<T> mid, ArrayRef<T> side, MutArrayRef<T> left_out,
                    MutArrayRef<T> right_out) noexcept {
    const usize n = mid.size();
    if (side.size() != n || left_out.size() < n || right_out.size() < n) {
        return ErrorCode::InvalidArgument;
    }
    if (left_out.data() == right_out.data() && n > 0) {
        return ErrorCode::InvalidArgument;
    }
    for (usize i = 0; i < n; ++i) {
        const T m = mid[i];
        const T s = side[i];
        left_out[i] = m + s;
        right_out[i] = m - s;
    }
    return Error::ok();
}

struct StereoGainPair {
    f64 gl = 0.0;
    f64 gr = 0.0;
};

[[nodiscard]] StereoGainPair role_stereo_mix_gains(SpeakerRole role) noexcept {
    constexpr f64 kHalf = 0.5;
    switch (role) {
    case SpeakerRole::None:
    case SpeakerRole::Lfe:
        return {0.0, 0.0};
    case SpeakerRole::Mono:
    case SpeakerRole::Center:
    case SpeakerRole::TopCenter:
    case SpeakerRole::TopFrontCenter:
        return {keel::kInvSqrt2, keel::kInvSqrt2};
    case SpeakerRole::RearCenter:
    case SpeakerRole::TopRearCenter:
        return {kHalf, kHalf};
    case SpeakerRole::Left:
        return {1.0, 0.0};
    case SpeakerRole::Right:
        return {0.0, 1.0};
    case SpeakerRole::FrontLeftCenter:
        return {0.8660254037844386, 0.5};
    case SpeakerRole::FrontRightCenter:
        return {0.5, 0.8660254037844386};
    case SpeakerRole::SurroundLeft:
    case SpeakerRole::RearLeft:
    case SpeakerRole::SideLeft:
    case SpeakerRole::TopFrontLeft:
    case SpeakerRole::TopRearLeft:
        return {keel::kInvSqrt2, 0.0};
    case SpeakerRole::SurroundRight:
    case SpeakerRole::RearRight:
    case SpeakerRole::SideRight:
    case SpeakerRole::TopFrontRight:
    case SpeakerRole::TopRearRight:
        return {0.0, keel::kInvSqrt2};
    }
    return {0.0, 0.0};
}

template <typename T>
Error mixdown_planar_impl(ArrayRef<ArrayRef<T>> planes_in, ArrayRef<SpeakerRole> roles,
                          MutArrayRef<T> left_out, MutArrayRef<T> right_out) noexcept {
    const usize ch = planes_in.size();
    if (ch == 0 || roles.size() != ch) {
        return ErrorCode::InvalidArgument;
    }
    const usize frames = planes_in[0].size();
    for (usize c = 1; c < ch; ++c) {
        if (planes_in[c].size() != frames) {
            return ErrorCode::InvalidArgument;
        }
    }
    if (left_out.size() < frames || right_out.size() < frames) {
        return ErrorCode::InvalidArgument;
    }
    if (left_out.data() == right_out.data() && frames > 0) {
        return ErrorCode::InvalidArgument;
    }

    for (usize n = 0; n < frames; ++n) {
        f64 l_acc = 0.0;
        f64 r_acc = 0.0;
        for (usize c = 0; c < ch; ++c) {
            const StereoGainPair g = role_stereo_mix_gains(roles[c]);
            const f64 s = as<f64>(planes_in[c][n]);
            l_acc += g.gl * s;
            r_acc += g.gr * s;
        }
        left_out[n] = as<T>(l_acc);
        right_out[n] = as<T>(r_acc);
    }
    return Error::ok();
}

template <typename T>
Error mixdown_interleaved_impl(ArrayRef<T> interleaved_in, ChannelArrangement arrangement,
                               MutArrayRef<T> stereo_interleaved_out) noexcept {
    const usize ch = arrangement_channel_count(arrangement);
    if (ch == 0 || (interleaved_in.size() % ch) != 0) {
        return ErrorCode::InvalidArgument;
    }
    const usize frames = interleaved_in.size() / ch;
    if (stereo_interleaved_out.size() < frames * 2u) {
        return ErrorCode::InvalidArgument;
    }
    if (ch < 2u && stereo_interleaved_out.data() == interleaved_in.data() && frames > 0) {
        return ErrorCode::InvalidArgument;
    }

    SpeakerRole roles[16]{};
    KEEL_TRY(arrangement_roles(arrangement, MutArrayRef<SpeakerRole>(roles, ch)));
    StereoGainPair gains[16]{};
    for (usize c = 0; c < ch; ++c) {
        gains[c] = role_stereo_mix_gains(roles[c]);
    }

    const T* src = interleaved_in.data();
    T* dst = stereo_interleaved_out.data();
    for (usize n = 0; n < frames; ++n) {
        const T* frame = src + n * ch;
        f64 l_acc = 0.0;
        f64 r_acc = 0.0;
        for (usize c = 0; c < ch; ++c) {
            const f64 s = as<f64>(frame[c]);
            l_acc += gains[c].gl * s;
            r_acc += gains[c].gr * s;
        }
        dst[n * 2u + 0u] = as<T>(l_acc);
        dst[n * 2u + 1u] = as<T>(r_acc);
    }
    return Error::ok();
}

} // namespace

Error lr_to_ms(ArrayRef<f64> left, ArrayRef<f64> right, MutArrayRef<f64> mid_out,
               MutArrayRef<f64> side_out) noexcept {
    return lr_to_ms_impl(left, right, mid_out, side_out);
}

Error ms_to_lr(ArrayRef<f64> mid, ArrayRef<f64> side, MutArrayRef<f64> left_out,
               MutArrayRef<f64> right_out) noexcept {
    return ms_to_lr_impl(mid, side, left_out, right_out);
}

Error lr_to_ms(ArrayRef<f32> left, ArrayRef<f32> right, MutArrayRef<f32> mid_out,
               MutArrayRef<f32> side_out) noexcept {
    return lr_to_ms_impl(left, right, mid_out, side_out);
}

Error ms_to_lr(ArrayRef<f32> mid, ArrayRef<f32> side, MutArrayRef<f32> left_out,
               MutArrayRef<f32> right_out) noexcept {
    return ms_to_lr_impl(mid, side, left_out, right_out);
}

Error mixdown_to_stereo(ArrayRef<ArrayRef<f64>> planes_in, ArrayRef<SpeakerRole> roles,
                        MutArrayRef<f64> left_out, MutArrayRef<f64> right_out) noexcept {
    return mixdown_planar_impl(planes_in, roles, left_out, right_out);
}

Error mixdown_to_stereo(ArrayRef<ArrayRef<f32>> planes_in, ArrayRef<SpeakerRole> roles,
                        MutArrayRef<f32> left_out, MutArrayRef<f32> right_out) noexcept {
    return mixdown_planar_impl(planes_in, roles, left_out, right_out);
}

Error mixdown_interleaved_to_stereo(ArrayRef<f64> interleaved_in, ChannelArrangement arrangement,
                                    MutArrayRef<f64> stereo_interleaved_out) noexcept {
    return mixdown_interleaved_impl(interleaved_in, arrangement, stereo_interleaved_out);
}

Error mixdown_interleaved_to_stereo(ArrayRef<f32> interleaved_in, ChannelArrangement arrangement,
                                    MutArrayRef<f32> stereo_interleaved_out) noexcept {
    return mixdown_interleaved_impl(interleaved_in, arrangement, stereo_interleaved_out);
}

} // namespace stem::audio
