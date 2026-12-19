/*
 * sst-filters - A header-only collection of SIMD filter
 * implementations by the Surge Synth Team
 *
 * Copyright 2019-2025, various authors, as described in the GitHub
 * transaction log.
 *
 * sst-filters is released under the Gnu General Public Licens
 * version 3 or later. Some of the filters in this package
 * originated in the version of Surge open sourced in 2018.
 *
 * All source in sst-filters available at
 * https://github.com/surge-synthesizer/sst-filters
 */

/*
 * An important note on licensing. sst-filters is, by and large,
 * GPL3 code, but this filter is Andy Simper's SVF and his two core 24 dB
 * formulation, which he kindly made available to everyone, so this header
 * file is available for you to copy in an MIT licensed context. You will have
 * to implement your own FastTan SSE, but basically go ahead and use it however
 * you want, in the same spirit as Andy's sharing the work.
 */

#ifndef INCLUDE_SST_FILTERS_DETAIL_CYTOMICSVFCLEAN24DETAILS_H
#define INCLUDE_SST_FILTERS_DETAIL_CYTOMICSVFCLEAN24DETAILS_H

#include <algorithm>
#include <cmath>

#include "CytomicSVFCascadeDetails.h"

/*
 * The coefficient layout and per sample kernel behind CytomicSVFClean24 and
 * its QuadFilterUnit form. Not public api; include CytomicSVFClean24.h.
 */

namespace sst::filters::cytomic_clean24
{
using Mode = cytomic_cascade::Mode;

namespace detail
{
static constexpr double resonanceMax = 0.99;

struct Coeff
{
    // not an enum to avoid annoying casts
    static constexpr int g = 0;
    static constexpr int k = 1;
    static constexpr int count = 2;
};

// per stage damping; res 0 is an LR4 pair and the top matches the 12 dB svf peak
inline double kForResonance(double res)
{
    return std::sqrt(2.0 - 2.0 * std::clamp(res, 0.0, resonanceMax));
}

// freq in Hz; res is 0..1
inline void makeCoeffs(double freq, double res, double srInv, float *out)
{
    out[Coeff::g] = (float)std::tan(M_PI * std::clamp(freq * srInv, 5.0 * srInv, 0.49));
    out[Coeff::k] = (float)kForResonance(res);
}

#define ADD(a, b) SIMD_MM(add_ps)(a, b)
#define SUB(a, b) SIMD_MM(sub_ps)(a, b)
#define DIV(a, b) SIMD_MM(div_ps)(a, b)
#define MUL(a, b) SIMD_MM(mul_ps)(a, b)
#define SETALL(a) SIMD_MM(set1_ps)(a)

inline void advanceCoeffs(SIMD_M128 *__restrict C, const SIMD_M128 *__restrict dC)
{
    for (int i = 0; i < Coeff::count; ++i)
        C[i] = ADD(C[i], dC[i]);
}

/*
 * One sample. ic1 and ic2 are two registers each. Coefficients are not
 * advanced here; see advanceCoeffs.
 */
template <Mode M>
inline SIMD_M128 step(const SIMD_M128 *__restrict C, SIMD_M128 *__restrict ic1,
                      SIMD_M128 *__restrict ic2, SIMD_M128 x)
{
    const auto one = SETALL(1.f);
    const auto g = C[Coeff::g];
    const auto k = C[Coeff::k];

    // rebuilt each sample from the ramped g and k so the mixes see the cores' k
    const auto a1 = DIV(one, ADD(one, MUL(g, ADD(g, k))));
    const auto a2 = MUL(g, a1);
    const auto a3 = MUL(g, a2);

    auto v3a = SUB(x, ic2[0]);
    auto v1a = ADD(MUL(a1, ic1[0]), MUL(a2, v3a));
    auto v2a = ADD(ADD(ic2[0], MUL(a2, ic1[0])), MUL(a3, v3a));

    // core b runs off core a's band, so its state is the same in every mode
    auto v3b = SUB(v1a, ic2[1]);
    auto v1b = ADD(MUL(a1, ic1[1]), MUL(a2, v3b));
    auto v2b = ADD(ADD(ic2[1], MUL(a2, ic1[1])), MUL(a3, v3b));

    ic1[0] = SUB(ADD(v1a, v1a), ic1[0]);
    ic2[0] = SUB(ADD(v2a, v2a), ic2[0]);
    ic1[1] = SUB(ADD(v1b, v1b), ic1[1]);
    ic2[1] = SUB(ADD(v2b, v2b), ic2[1]);

    // with D = s^2 + k s + 1: v1a = s/D, v2a = 1/D, v1b = s^2/D^2, v2b = s/D^2
    if constexpr (M == Mode::Lowpass)
    {
        // 1 / D^2
        return SUB(SUB(v2a, MUL(k, v2b)), v1b);
    }
    else if constexpr (M == Mode::Highpass)
    {
        // s^4 / D^2
        auto ha = SUB(SUB(x, MUL(k, v1a)), v2a);
        auto hb = SUB(SUB(v1a, MUL(k, v1b)), v2b);
        return SUB(SUB(ha, MUL(k, hb)), v1b);
    }
    else if constexpr (M == Mode::Bandpass)
    {
        // k^2 s^2 / D^2, unity at fc
        return MUL(MUL(k, k), v1b);
    }
    else if constexpr (M == Mode::Allpass)
    {
        // (s^2 - k s + 1)^2 / D^2
        auto k2 = ADD(k, k);
        return ADD(SUB(x, MUL(ADD(k2, k2), v1a)), MUL(MUL(k2, k2), v1b));
    }
    else
    {
        // (s^2 + 1)^2 / D^2
        auto out = ADD(SUB(x, MUL(ADD(k, k), v1a)), MUL(MUL(k, k), v1b));
        if constexpr (M == Mode::Peak)
        {
            // (s^2 - 1)^2 / D^2, the 12 dB peak squared
            out = SUB(out, MUL(SETALL(4.f), v1b));
        }
        return out;
    }
}

// per sample g for audio rate cutoff
inline void rebuildCoeffsFromFreq(SIMD_M128 *C, SIMD_M128 freq, float srInv)
{
    auto fn = SIMD_MM(min_ps)(SIMD_MM(max_ps)(MUL(freq, SETALL(srInv)), SETALL(5.f * srInv)),
                              SETALL(0.49f));
    C[Coeff::g] = sst::basic_blocks::dsp::fasttanSSE(MUL(fn, SETALL((float)M_PI)));
}

#undef ADD
#undef SUB
#undef DIV
#undef MUL
#undef SETALL
} // namespace detail
} // namespace sst::filters::cytomic_clean24

#endif // INCLUDE_SST_FILTERS_DETAIL_CYTOMICSVFCLEAN24DETAILS_H
