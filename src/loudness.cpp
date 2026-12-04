#include "stem/audio.h"

#include "keel/math.h"

using namespace keel;

namespace stem::audio {

namespace {

constexpr usize kTpPhases = 4;
constexpr usize kTpTaps = 12;

[[nodiscard]] f64 bessel_i0_tp(f64 x) noexcept {
    f64 sum = 1.0;
    f64 term = 1.0;
    const f64 half_x = 0.5 * x;
    for (u32 k = 1u; k <= 32u; ++k) {
        const f64 r = half_x / as<f64>(k);
        term *= r * r;
        sum += term;
        if (term <= 1e-16 * sum) break;
    }
    return sum;
}

// Builds 4-phase x 12-tap Kaiser-windowed sinc 4x oversampling polyphase table (`beta = 5.5`),
// ordered so `dot_k win[k] * h_rev[k]` evaluates `sum_m x[n - m] * h(m + ph/4)` cleanly.
void init_tp_polyphase(f64 out_h_rev[kTpPhases][kTpTaps]) noexcept {
    // Phase 0 is exact integer sample pass-through at center tap m = 5 (`win[kTpTaps - 1 - 5] == win[6]`).
    for (usize k = 0; k < kTpTaps; ++k) {
        out_h_rev[0][k] = (k == (kTpTaps - 1u - 5u)) ? 1.0 : 0.0;
    }
    constexpr f64 kBeta = 5.5;
    const f64 inv_i0 = 1.0 / bessel_i0_tp(kBeta);
    constexpr f64 kHalfSpan = 6.0; // Total 48-tap prototype half-span in input-sample units

    for (usize ph = 1u; ph < kTpPhases; ++ph) {
        const f64 frac = as<f64>(ph) * 0.25;
        f64 sum = 0.0;
        f64 taps[kTpTaps]{};
        for (usize m = 0; m < kTpTaps; ++m) {
            // Delay relative to center tap 5: t = (m - 5) - frac
            const f64 t = (as<f64>(m) - 5.0) - frac;
            const f64 sinc_v = (keel::abs(t) < 1e-12) ? 1.0 : (keel::sin(kPi * t) / (kPi * t));
            const f64 norm_pos = (t + 0.5) / kHalfSpan;
            const f64 rad = 1.0 - norm_pos * norm_pos;
            const f64 win_v = (rad > 0.0) ? (bessel_i0_tp(kBeta * keel::sqrt(rad)) * inv_i0) : 0.0;
            taps[m] = sinc_v * win_v;
            sum += taps[m];
        }
        const f64 inv_sum = (sum != 0.0) ? (1.0 / sum) : 1.0;
        // `win[0..11]` holds `[x[n-11], ..., x[n]]`, so `x[n - m]` is at `win[11 - m]`.
        for (usize m = 0; m < kTpTaps; ++m) {
            out_h_rev[ph][kTpTaps - 1u - m] = taps[m] * inv_sum;
        }
    }
}

// Exact-energy histogram over [-70.00, +30.00] LUFS at 0.05 LU bin resolution (2000 bins).
// Each bin stores BOTH sample block count AND exact unquantized linear energy sum `z_sum`,
// giving O(1) bounded zero-alloc memory with < 0.002 LU gating accuracy over arbitrary stream length.
constexpr usize kHistBins = 2000;
constexpr f64 kHistMinLufs = -70.0;
constexpr f64 kHistBinsPerLu = 20.0; // 1 / 0.05 LU

[[nodiscard]] f64 energy_to_lufs(f64 z) noexcept {
    if (!(z > 0.0)) {
        return -Limits<f64>::infinity();
    }
    return -0.691 + 10.0 * keel::log10(z);
}

[[nodiscard]] f64 lufs_to_energy(f64 lufs) noexcept {
    return keel::pow(10.0, (lufs + 0.691) * 0.1);
}

struct HistBin {
    u64 count = 0;
    f64 energy_sum = 0.0;
};

void hist_record(HistBin* bins, f64 z) noexcept {
    const f64 lufs = energy_to_lufs(z);
    if (!(lufs > kHistMinLufs)) {
        return; // Strictly gated out by -70.0 LUFS absolute threshold
    }
    const f64 scaled = (lufs - kHistMinLufs) * kHistBinsPerLu;
    usize idx = 0;
    if (scaled >= as<f64>(kHistBins - 1u)) {
        idx = kHistBins - 1u;
    } else if (scaled > 0.0) {
        idx = as<usize>(scaled);
    }
    bins[idx].count += 1u;
    bins[idx].energy_sum += z;
}

struct ChannelTrack {
    f64 weight = 1.0;
    f64 kw_s1[2]{0.0, 0.0};
    f64 kw_s2[2]{0.0, 0.0};
    f64 step_sq_accum = 0.0;
    f64 sample_peak = 0.0;
    f64 true_peak = 0.0;
    // Mirrored 24-sample history (`2 * kTpTaps`) so 12-tap dot-product is always contiguous
    f64 tp_hist[2 * kTpTaps]{};
    u32 tp_pos = 0;
};

} // namespace

struct EbuR128Meter::State {
    f64 sample_rate = 48000.0;
    u32 num_channels = 0;
    bool compute_tp = true;
    u32 tp_oversample = 4; // 4x for fs < 96k, 2x for 96k..192k, 1x for >= 192k

    AudioBiquad kw0{};
    AudioBiquad kw1{};
    f64 tp_h_rev[kTpPhases][kTpTaps]{};

    usize step_frames = 4800; // 100 ms sub-block length
    usize frames_in_step = 0;

    // Circular ring of the last 30 completed 100 ms sub-block channel-weighted mean-square energies
    f64 subblock_ring[30]{};
    u32 subblock_cursor = 0;
    u64 completed_subblocks = 0;

    f64 latest_momentary_lufs = -Limits<f64>::infinity();
    f64 latest_short_term_lufs = -Limits<f64>::infinity();
    f64 max_momentary_lufs = -Limits<f64>::infinity();
    f64 max_short_term_lufs = -Limits<f64>::infinity();

    HistBin integrated_hist[kHistBins]{};
    HistBin lra_hist[kHistBins]{};

    Array<ChannelTrack> tracks;

    explicit State(Allocator* alloc) noexcept : tracks(alloc) {}

    void reset_runtime() noexcept {
        frames_in_step = 0;
        for (usize i = 0; i < 30; ++i) {
            subblock_ring[i] = 0.0;
        }
        subblock_cursor = 0;
        completed_subblocks = 0;
        latest_momentary_lufs = -Limits<f64>::infinity();
        latest_short_term_lufs = -Limits<f64>::infinity();
        max_momentary_lufs = -Limits<f64>::infinity();
        max_short_term_lufs = -Limits<f64>::infinity();

        for (usize b = 0; b < kHistBins; ++b) {
            integrated_hist[b] = HistBin{};
            lra_hist[b] = HistBin{};
        }
        for (usize c = 0; c < tracks.size(); ++c) {
            ChannelTrack& tr = tracks[c];
            tr.kw_s1[0] = 0.0;
            tr.kw_s1[1] = 0.0;
            tr.kw_s2[0] = 0.0;
            tr.kw_s2[1] = 0.0;
            tr.step_sq_accum = 0.0;
            tr.sample_peak = 0.0;
            tr.true_peak = 0.0;
            for (usize k = 0; k < 2 * kTpTaps; ++k) {
                tr.tp_hist[k] = 0.0;
            }
            tr.tp_pos = 0;
        }
    }

    void commit_subblock() noexcept {
        const f64 inv_step = 1.0 / as<f64>(step_frames);
        f64 e_step = 0.0;
        for (usize c = 0; c < tracks.size(); ++c) {
            ChannelTrack& tr = tracks[c];
            const f64 mean_sq = tr.step_sq_accum * inv_step;
            tr.step_sq_accum = 0.0;
            e_step += tr.weight * mean_sq;
        }

        subblock_ring[subblock_cursor] = e_step;
        subblock_cursor = (subblock_cursor + 1u) % 30u;
        completed_subblocks += 1u;
        frames_in_step = 0;

        // 400 ms Momentary & Integrated gating block (every 100 ms once >= 4 sub-blocks exist)
        if (completed_subblocks >= 4u) {
            f64 sum4 = 0.0;
            for (u32 m = 1u; m <= 4u; ++m) {
                const u32 idx = (subblock_cursor + 30u - m) % 30u;
                sum4 += subblock_ring[idx];
            }
            const f64 z_mom = 0.25 * sum4;
            const f64 lufs_mom = energy_to_lufs(z_mom);
            latest_momentary_lufs = lufs_mom;
            if (lufs_mom > max_momentary_lufs) {
                max_momentary_lufs = lufs_mom;
            }
            hist_record(integrated_hist, z_mom);
        }

        // 3.0 s Short-Term & LRA block (every 100 ms once >= 30 sub-blocks exist)
        if (completed_subblocks >= 30u) {
            f64 sum30 = 0.0;
            for (u32 m = 0; m < 30u; ++m) {
                sum30 += subblock_ring[m];
            }
            const f64 z_st = sum30 / 30.0;
            const f64 lufs_st = energy_to_lufs(z_st);
            latest_short_term_lufs = lufs_st;
            if (lufs_st > max_short_term_lufs) {
                max_short_term_lufs = lufs_st;
            }
            hist_record(lra_hist, z_st);
        }
    }

    void feed_channel_sample(ChannelTrack& tr, f64 x) noexcept {
        const f64 ax = keel::abs(x);
        if (ax > tr.sample_peak) {
            tr.sample_peak = ax;
        }

        if (compute_tp) {
            if (tp_oversample == 1u) {
                if (ax > tr.true_peak) {
                    tr.true_peak = ax;
                }
            } else {
                // Insert newest sample into mirrored 24-element ring so `[pos + 1 .. pos + 12]`
                // holds `[x[n - 11], ..., x[n]]` contiguously!
                const u32 p = tr.tp_pos;
                tr.tp_hist[p] = x;
                tr.tp_hist[p + kTpTaps] = x;
                const u32 next_p = (p + 1u == kTpTaps) ? 0u : (p + 1u);
                tr.tp_pos = next_p;
                const f64* win = tr.tp_hist + next_p;

                if (tp_oversample == 4u) {
                    if (ax > tr.true_peak) {
                        tr.true_peak = ax;
                    }
                    for (usize ph = 1u; ph < 4u; ++ph) {
                        const f64* h = tp_h_rev[ph];
                        f64 s0 = 0.0;
                        f64 s1 = 0.0;
                        for (usize k = 0; k < kTpTaps; k += 2u) {
                            s0 += win[k] * h[k];
                            s1 += win[k + 1u] * h[k + 1u];
                        }
                        const f64 ap = keel::abs(s0 + s1);
                        if (ap > tr.true_peak) {
                            tr.true_peak = ap;
                        }
                    }
                } else {
                    if (ax > tr.true_peak) {
                        tr.true_peak = ax;
                    }
                    const f64* h = tp_h_rev[2];
                    f64 s0 = 0.0;
                    f64 s1 = 0.0;
                    for (usize k = 0; k < kTpTaps; k += 2u) {
                        s0 += win[k] * h[k];
                        s1 += win[k + 1u] * h[k + 1u];
                    }
                    const f64 ap = keel::abs(s0 + s1);
                    if (ap > tr.true_peak) {
                        tr.true_peak = ap;
                    }
                }
            }
        }

        // Two-stage K-weighting biquad cascade
        const f64 y0 = kw0.b0 * x + tr.kw_s1[0];
        tr.kw_s1[0] = kw0.b1 * x - kw0.a1 * y0 + tr.kw_s2[0];
        tr.kw_s2[0] = kw0.b2 * x - kw0.a2 * y0;

        const f64 y1 = kw1.b0 * y0 + tr.kw_s1[1];
        tr.kw_s1[1] = kw1.b1 * y0 - kw1.a1 * y1 + tr.kw_s2[1];
        tr.kw_s2[1] = kw1.b2 * y0 - kw1.a2 * y1;

        tr.step_sq_accum += y1 * y1;
    }
};

EbuR128Meter::~EbuR128Meter() noexcept {
    if (m_state != nullptr && m_alloc != nullptr) {
        m_state->~State();
        m_alloc->free_bytes(m_state, sizeof(State), alignof(State));
        m_state = nullptr;
    }
}

EbuR128Meter::EbuR128Meter(EbuR128Meter&& other) noexcept
    : m_state(other.m_state), m_alloc(other.m_alloc) {
    other.m_state = nullptr;
    other.m_alloc = nullptr;
}

EbuR128Meter& EbuR128Meter::operator=(EbuR128Meter&& other) noexcept {
    if (this != &other) {
        if (m_state != nullptr && m_alloc != nullptr) {
            m_state->~State();
            m_alloc->free_bytes(m_state, sizeof(State), alignof(State));
        }
        m_state = other.m_state;
        m_alloc = other.m_alloc;
        other.m_state = nullptr;
        other.m_alloc = nullptr;
    }
    return *this;
}

Result<EbuR128Meter> EbuR128Meter::create_with_roles(f64 sample_rate, ArrayRef<SpeakerRole> roles,
                                                     bool compute_true_peak, Allocator* alloc) {
    if (!keel::is_finite(sample_rate) || !(sample_rate >= 8000.0) || !(sample_rate <= 384000.0)) {
        return ErrorCode::InvalidArgument;
    }
    if (roles.empty() || roles.size() > kMaxChannels) {
        return ErrorCode::InvalidArgument;
    }
    const i64 step_i = keel::round_i64(sample_rate * 0.1);
    if (step_i <= 0) {
        return ErrorCode::InvalidArgument;
    }

    KEEL_TRY_ASSIGN(const WeightingCascade kw, design_weighting_cascade(WeightingCurve::K, sample_rate));

    Allocator* a = alloc ? alloc : keel::default_allocator();
    void* mem = a->alloc_bytes(sizeof(State), alignof(State));
    State* st = ::new (mem) State(a);
    st->sample_rate = sample_rate;
    st->num_channels = as<u32>(roles.size());
    st->compute_tp = compute_true_peak;
    st->tp_oversample = (sample_rate < 96000.0) ? 4u : ((sample_rate < 192000.0) ? 2u : 1u);
    st->kw0 = kw.sections[0];
    st->kw1 = kw.sections[1];
    init_tp_polyphase(st->tp_h_rev);
    st->step_frames = as<usize>(step_i);
    st->tracks.resize(roles.size());
    for (usize c = 0; c < roles.size(); ++c) {
        st->tracks[c].weight = speaker_bs1770_weight(roles[c]);
    }
    st->reset_runtime();
    return EbuR128Meter(st, a);
}

Result<EbuR128Meter> EbuR128Meter::create(f64 sample_rate, u32 channels,
                                          ChannelArrangement arrangement, bool compute_true_peak,
                                          Allocator* alloc) {
    if (channels == 0 || channels > kMaxChannels) {
        return ErrorCode::InvalidArgument;
    }
    SpeakerRole roles_buf[kMaxChannels]{};
    if (arrangement != ChannelArrangement::Custom) {
        if (arrangement_channel_count(arrangement) != as<usize>(channels)) {
            return ErrorCode::InvalidArgument;
        }
        KEEL_TRY(arrangement_roles(arrangement, MutArrayRef<SpeakerRole>(roles_buf, channels)));
    } else {
        // Standard ITU-R BS.1770 default channel mapping by channel count (1, 2, 5, 6=5.1, else 1.0)
        if (channels == 1u) {
            roles_buf[0] = SpeakerRole::Mono;
        } else if (channels == 2u) {
            roles_buf[0] = SpeakerRole::Left;
            roles_buf[1] = SpeakerRole::Right;
        } else if (channels == 5u) {
            KEEL_TRY(arrangement_roles(ChannelArrangement::Surround50,
                                       MutArrayRef<SpeakerRole>(roles_buf, 5u)));
        } else if (channels == 6u) {
            KEEL_TRY(arrangement_roles(ChannelArrangement::Surround51,
                                       MutArrayRef<SpeakerRole>(roles_buf, 6u)));
        } else {
            for (u32 c = 0; c < channels; ++c) {
                roles_buf[c] = SpeakerRole::Left;
            }
        }
    }
    return create_with_roles(sample_rate, ArrayRef<SpeakerRole>(roles_buf, channels),
                             compute_true_peak, alloc);
}

u32 EbuR128Meter::channels() const noexcept {
    return m_state ? m_state->num_channels : 0u;
}

f64 EbuR128Meter::sample_rate() const noexcept {
    return m_state ? m_state->sample_rate : 0.0;
}

void EbuR128Meter::reset() noexcept {
    if (m_state) {
        m_state->reset_runtime();
    }
}

namespace {

template <typename StateT, typename T>
Error process_interleaved_impl(StateT* st, ArrayRef<T> interleaved) noexcept {
    if (st == nullptr) {
        return ErrorCode::InvalidArgument;
    }
    const usize ch = as<usize>(st->num_channels);
    if ((interleaved.size() % ch) != 0) {
        return ErrorCode::InvalidArgument;
    }
    const usize frames = interleaved.size() / ch;
    const T* ptr = interleaved.data();
    for (usize f = 0; f < frames; ++f) {
        const T* row = ptr + f * ch;
        for (usize c = 0; c < ch; ++c) {
            const f64 v = as<f64>(row[c]);
            if (keel::is_nan(v)) {
                return ErrorCode::InvalidArgument;
            }
            st->feed_channel_sample(st->tracks[c], v);
        }
        st->frames_in_step += 1u;
        if (st->frames_in_step == st->step_frames) {
            st->commit_subblock();
        }
    }
    return Error::ok();
}

template <typename StateT, typename T>
Error process_planar_impl(StateT* st, ArrayRef<ArrayRef<T>> planes) noexcept {
    if (st == nullptr) {
        return ErrorCode::InvalidArgument;
    }
    const usize ch = as<usize>(st->num_channels);
    if (planes.size() != ch) {
        return ErrorCode::InvalidArgument;
    }
    const usize frames = planes[0].size();
    for (usize c = 1; c < ch; ++c) {
        if (planes[c].size() != frames) {
            return ErrorCode::InvalidArgument;
        }
    }

    // Fast path when True-Peak is disabled or chunk fits inside current sub-block:
    // process channel-contiguously up to the next 100 ms sub-block boundary for cache locality!
    usize offset = 0;
    while (offset < frames) {
        const usize rem_in_step = st->step_frames - st->frames_in_step;
        const usize rem_frames = frames - offset;
        const usize chunk = (rem_frames < rem_in_step) ? rem_frames : rem_in_step;

        for (usize c = 0; c < ch; ++c) {
            ChannelTrack& tr = st->tracks[c];
            const T* p = planes[c].data() + offset;
            for (usize i = 0; i < chunk; ++i) {
                const f64 v = as<f64>(p[i]);
                if (keel::is_nan(v)) {
                    return ErrorCode::InvalidArgument;
                }
                st->feed_channel_sample(tr, v);
            }
        }
        st->frames_in_step += chunk;
        if (st->frames_in_step == st->step_frames) {
            st->commit_subblock();
        }
        offset += chunk;
    }
    return Error::ok();
}

} // namespace

Error EbuR128Meter::process_interleaved(ArrayRef<f64> interleaved_samples) noexcept {
    return process_interleaved_impl(m_state, interleaved_samples);
}

Error EbuR128Meter::process_interleaved(ArrayRef<f32> interleaved_samples) noexcept {
    return process_interleaved_impl(m_state, interleaved_samples);
}

Error EbuR128Meter::process_planar(ArrayRef<ArrayRef<f64>> channel_planes) noexcept {
    return process_planar_impl(m_state, channel_planes);
}

Error EbuR128Meter::process_planar(ArrayRef<ArrayRef<f32>> channel_planes) noexcept {
    return process_planar_impl(m_state, channel_planes);
}

LoudnessResult EbuR128Meter::snapshot() const noexcept {
    LoudnessResult res{};
    if (m_state == nullptr) {
        return res;
    }

    res.momentary_lufs = m_state->latest_momentary_lufs;
    res.short_term_lufs = m_state->latest_short_term_lufs;
    res.max_momentary_lufs = m_state->max_momentary_lufs;
    res.max_short_term_lufs = m_state->max_short_term_lufs;

    f64 max_sp = 0.0;
    f64 max_tp = 0.0;
    for (usize c = 0; c < m_state->tracks.size(); ++c) {
        if (m_state->tracks[c].sample_peak > max_sp) {
            max_sp = m_state->tracks[c].sample_peak;
        }
        if (m_state->tracks[c].true_peak > max_tp) {
            max_tp = m_state->tracks[c].true_peak;
        }
    }
    res.sample_peak_linear = max_sp;
    res.sample_peak_dbfs = (max_sp > 0.0) ? (20.0 * keel::log10(max_sp)) : -Limits<f64>::infinity();
    res.true_peak_linear = max_tp;
    res.true_peak_dbtp = (max_tp > 0.0) ? (20.0 * keel::log10(max_tp)) : -Limits<f64>::infinity();

    // 1. Two-stage gated Integrated Loudness (ITU-R BS.1770-5)
    // Stage 1: mean over all blocks > -70.0 LUFS (all bins in `integrated_hist`)
    u64 count_abs = 0;
    f64 sum_abs = 0.0;
    for (usize b = 0; b < kHistBins; ++b) {
        count_abs += m_state->integrated_hist[b].count;
        sum_abs += m_state->integrated_hist[b].energy_sum;
    }
    if (count_abs > 0u && sum_abs > 0.0) {
        const f64 gamma_r = energy_to_lufs(sum_abs / as<f64>(count_abs)) - 10.0;
        const f64 z_rel = lufs_to_energy(gamma_r);
        u64 count_rel = 0;
        f64 sum_rel = 0.0;
        for (usize b = 0; b < kHistBins; ++b) {
            const HistBin& hb = m_state->integrated_hist[b];
            if (hb.count == 0u) continue;
            const f64 bin_mean_z = hb.energy_sum / as<f64>(hb.count);
            if (bin_mean_z > z_rel) {
                count_rel += hb.count;
                sum_rel += hb.energy_sum;
            }
        }
        if (count_rel > 0u && sum_rel > 0.0) {
            res.integrated_lufs = energy_to_lufs(sum_rel / as<f64>(count_rel));
        }
    }

    // 2. Loudness Range LRA (EBU Tech 3342: 3s Short-Term blocks, -70 LUFS abs & -20 LU rel gate,
    //    10th to 95th percentile range)
    u64 st_abs_count = 0;
    f64 st_abs_sum = 0.0;
    for (usize b = 0; b < kHistBins; ++b) {
        st_abs_count += m_state->lra_hist[b].count;
        st_abs_sum += m_state->lra_hist[b].energy_sum;
    }
    if (st_abs_count >= 2u && st_abs_sum > 0.0) {
        const f64 lra_rel_lufs = energy_to_lufs(st_abs_sum / as<f64>(st_abs_count)) - 20.0;
        const f64 z_lra_rel = lufs_to_energy(lra_rel_lufs);

        usize start_bin = kHistBins;
        u64 gated_total = 0;
        for (usize b = 0; b < kHistBins; ++b) {
            const HistBin& hb = m_state->lra_hist[b];
            if (hb.count == 0u) continue;
            if ((hb.energy_sum / as<f64>(hb.count)) >= z_lra_rel) {
                if (start_bin == kHistBins) start_bin = b;
                gated_total += hb.count;
            }
        }
        if (gated_total >= 2u && start_bin < kHistBins) {
            const f64 target_10 = 0.10 * as<f64>(gated_total);
            const f64 target_95 = 0.95 * as<f64>(gated_total);
            u64 cum = 0;
            f64 p10_lufs = kHistMinLufs;
            f64 p95_lufs = kHistMinLufs;
            bool got_10 = false;
            bool got_95 = false;
            for (usize b = start_bin; b < kHistBins; ++b) {
                const HistBin& hb = m_state->lra_hist[b];
                if (hb.count == 0u) continue;
                const f64 bin_mean_z = hb.energy_sum / as<f64>(hb.count);
                if (bin_mean_z < z_lra_rel) continue;
                cum += hb.count;
                const f64 bin_lufs = energy_to_lufs(bin_mean_z);
                if (!got_10 && as<f64>(cum) >= target_10) {
                    p10_lufs = bin_lufs;
                    got_10 = true;
                }
                if (as<f64>(cum) >= target_95) {
                    p95_lufs = bin_lufs;
                    got_95 = true;
                    break;
                }
            }
            if (got_10 && got_95 && p95_lufs > p10_lufs) {
                res.loudness_range_lu = p95_lufs - p10_lufs;
            }
        }
    }

    return res;
}

f64 EbuR128Meter::channel_sample_peak_linear(u32 channel) const noexcept {
    if (m_state == nullptr || channel >= m_state->num_channels) {
        return 0.0;
    }
    return m_state->tracks[channel].sample_peak;
}

f64 EbuR128Meter::channel_true_peak_linear(u32 channel) const noexcept {
    if (m_state == nullptr || channel >= m_state->num_channels) {
        return 0.0;
    }
    return m_state->tracks[channel].true_peak;
}

f64 EbuR128Meter::channel_true_peak_dbtp(u32 channel) const noexcept {
    const f64 tp = channel_true_peak_linear(channel);
    return (tp > 0.0) ? (20.0 * keel::log10(tp)) : -Limits<f64>::infinity();
}

Result<LoudnessResult> measure_loudness_mono(ArrayRef<f64> samples, f64 sample_rate,
                                             bool compute_true_peak, Allocator* alloc) {
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, 1u, ChannelArrangement::Mono,
                                         compute_true_peak, alloc));
    const ArrayRef<f64> planes[1] = {samples};
    KEEL_TRY(meter.process_planar(ArrayRef<ArrayRef<f64>>(planes, 1)));
    return meter.snapshot();
}

Result<LoudnessResult> measure_loudness_mono(ArrayRef<f32> samples, f64 sample_rate,
                                             bool compute_true_peak, Allocator* alloc) {
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, 1u, ChannelArrangement::Mono,
                                         compute_true_peak, alloc));
    const ArrayRef<f32> planes[1] = {samples};
    KEEL_TRY(meter.process_planar(ArrayRef<ArrayRef<f32>>(planes, 1)));
    return meter.snapshot();
}

Result<LoudnessResult> measure_loudness_interleaved(ArrayRef<f64> interleaved_samples, u32 channels,
                                                    f64 sample_rate, ChannelArrangement arrangement,
                                                    bool compute_true_peak, Allocator* alloc) {
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, channels, arrangement, compute_true_peak,
                                         alloc));
    KEEL_TRY(meter.process_interleaved(interleaved_samples));
    return meter.snapshot();
}

Result<LoudnessResult> measure_loudness_interleaved(ArrayRef<f32> interleaved_samples, u32 channels,
                                                    f64 sample_rate, ChannelArrangement arrangement,
                                                    bool compute_true_peak, Allocator* alloc) {
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, channels, arrangement, compute_true_peak,
                                         alloc));
    KEEL_TRY(meter.process_interleaved(interleaved_samples));
    return meter.snapshot();
}

Result<LoudnessResult> measure_loudness_planar(ArrayRef<ArrayRef<f64>> channel_planes,
                                               f64 sample_rate, ChannelArrangement arrangement,
                                               bool compute_true_peak, Allocator* alloc) {
    if (channel_planes.empty() || channel_planes.size() > EbuR128Meter::kMaxChannels) {
        return ErrorCode::InvalidArgument;
    }
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, as<u32>(channel_planes.size()), arrangement,
                                         compute_true_peak, alloc));
    KEEL_TRY(meter.process_planar(channel_planes));
    return meter.snapshot();
}

Result<LoudnessResult> measure_loudness_planar(ArrayRef<ArrayRef<f32>> channel_planes,
                                               f64 sample_rate, ChannelArrangement arrangement,
                                               bool compute_true_peak, Allocator* alloc) {
    if (channel_planes.empty() || channel_planes.size() > EbuR128Meter::kMaxChannels) {
        return ErrorCode::InvalidArgument;
    }
    KEEL_TRY_ASSIGN(EbuR128Meter meter,
                    EbuR128Meter::create(sample_rate, as<u32>(channel_planes.size()), arrangement,
                                         compute_true_peak, alloc));
    KEEL_TRY(meter.process_planar(channel_planes));
    return meter.snapshot();
}

} // namespace stem::audio
