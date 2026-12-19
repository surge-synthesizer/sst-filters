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

#ifndef INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24_H
#define INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24_H

#include <algorithm>

#include "detail/CytomicSVFClean24Details.h"

/*
 * Two identical Cytomic trapezoidal SVF cores (Simper, SvfLinearTrapOptimised2),
 * the second fed from the first's bandpass, mixed into the square of the
 * 12 dB SVF response. There is no global feedback, so unlike CytomicSVFCascade
 * it never self-oscillates and loses no passband level as resonance rises.
 */

namespace sst::filters
{
template <cytomic_clean24::Mode M> struct CytomicSVFClean24
{
    using Coeff = cytomic_clean24::detail::Coeff;
    static constexpr int nCoeff = Coeff::count;

    SIMD_M128 ic1[2], ic2[2];
    SIMD_M128 C[nCoeff], dC[nCoeff];
    float srInv{1.f / 48000.f};
    bool firstBlock{true};

    CytomicSVFClean24()
    {
        init();
        for (int i = 0; i < nCoeff; ++i)
        {
            C[i] = SIMD_MM(setzero_ps)();
            dC[i] = SIMD_MM(setzero_ps)();
        }
    }

    void init()
    {
        for (int i = 0; i < 2; ++i)
        {
            ic1[i] = SIMD_MM(setzero_ps)();
            ic2[i] = SIMD_MM(setzero_ps)();
        }
    }

    void setCoeff(float freq, float res, float srInvIn)
    {
        srInv = srInvIn;
        float c[nCoeff];
        cytomic_clean24::detail::makeCoeffs(freq, res, srInv, c);
        for (int i = 0; i < nCoeff; ++i)
            C[i] = SIMD_MM(set1_ps)(c[i]);
    }

    void setCoeff(float freqL, float freqR, float resL, float resR, float srInvIn)
    {
        srInv = srInvIn;
        float cL[nCoeff], cR[nCoeff];
        cytomic_clean24::detail::makeCoeffs(freqL, resL, srInv, cL);
        cytomic_clean24::detail::makeCoeffs(freqR, resR, srInv, cR);
        for (int i = 0; i < nCoeff; ++i)
            C[i] = SIMD_MM(set_ps)(0, 0, cR[i], cL[i]);
    }

    template <int blockSize> void setCoeffForBlock(float freq, float res, float srInvIn)
    {
        SIMD_M128 prior[nCoeff];
        std::copy(C, C + nCoeff, prior);
        setCoeff(freq, res, srInvIn);
        rampFrom<blockSize>(prior);
    }

    template <int blockSize>
    void setCoeffForBlock(float freqL, float freqR, float resL, float resR, float srInvIn)
    {
        SIMD_M128 prior[nCoeff];
        std::copy(C, C + nCoeff, prior);
        setCoeff(freqL, freqR, resL, resR, srInvIn);
        rampFrom<blockSize>(prior);
    }

    template <int blockSize> void retainCoeffForBlock()
    {
        for (int i = 0; i < nCoeff; ++i)
            dC[i] = SIMD_MM(setzero_ps)();
    }

    SIMD_M128 processBlockStepSSE(SIMD_M128 vin)
    {
        auto res = cytomic_clean24::detail::step<M>(C, ic1, ic2, vin);
        cytomic_clean24::detail::advanceCoeffs(C, dC);
        return res;
    }

    void processBlockStep(float &L)
    {
        float r4 alignas(16)[4];
        SIMD_MM(store_ps)(r4, processBlockStepSSE(SIMD_MM(set_ps)(0, 0, 0, L)));
        L = r4[0];
    }

    void processBlockStep(float &L, float &R)
    {
        float r4 alignas(16)[4];
        SIMD_MM(store_ps)(r4, processBlockStepSSE(SIMD_MM(set_ps)(0, 0, R, L)));
        L = r4[0];
        R = r4[1];
    }

    template <int blockSize> void processBlock(const float *const inL, float *outL)
    {
        for (int i = 0; i < blockSize; ++i)
        {
            outL[i] = inL[i];
            processBlockStep(outL[i]);
        }
    }

    template <int blockSize>
    void processBlock(const float *const inL, const float *const inR, float *outL, float *outR)
    {
        for (int i = 0; i < blockSize; ++i)
        {
            outL[i] = inL[i];
            outR[i] = inR[i];
            processBlockStep(outL[i], outR[i]);
        }
    }

    /*
     * Audio rate cutoff (filter fm). freq is the per sample cutoff in Hz;
     * resonance still comes from setCoeffForBlock and ramps across the block.
     */
    SIMD_M128 processBlockStepFMSSE(SIMD_M128 vin, SIMD_M128 freq)
    {
        cytomic_clean24::detail::rebuildCoeffsFromFreq(C, freq, srInv);
        auto res = cytomic_clean24::detail::step<M>(C, ic1, ic2, vin);
        C[Coeff::k] = SIMD_MM(add_ps)(C[Coeff::k], dC[Coeff::k]);
        return res;
    }

    template <int blockSize>
    void processBlockFM(const float *const inL, const float *const freqL, float *outL)
    {
        float r4 alignas(16)[4];
        for (int i = 0; i < blockSize; ++i)
        {
            SIMD_MM(store_ps)(r4, processBlockStepFMSSE(SIMD_MM(set_ps)(0, 0, 0, inL[i]),
                                                        SIMD_MM(set_ps)(0, 0, 0, freqL[i])));
            outL[i] = r4[0];
        }
    }

    template <int blockSize>
    void processBlockFM(const float *const inL, const float *const inR, const float *const freqL,
                        const float *const freqR, float *outL, float *outR)
    {
        float r4 alignas(16)[4];
        for (int i = 0; i < blockSize; ++i)
        {
            SIMD_MM(store_ps)(r4, processBlockStepFMSSE(SIMD_MM(set_ps)(0, 0, inR[i], inL[i]),
                                                        SIMD_MM(set_ps)(0, 0, freqR[i], freqL[i])));
            outL[i] = r4[0];
            outR[i] = r4[1];
        }
    }

  private:
    template <int blockSize> void rampFrom(SIMD_M128 *prior)
    {
        if (firstBlock)
        {
            std::copy(C, C + nCoeff, prior);
            firstBlock = false;
        }

        static constexpr float obsf = 1.f / blockSize;
        auto obs = SIMD_MM(set1_ps)(obsf);
        for (int i = 0; i < nCoeff; ++i)
        {
            dC[i] = SIMD_MM(mul_ps)(SIMD_MM(sub_ps)(C[i], prior[i]), obs);
            C[i] = prior[i];
        }
    }
};
} // namespace sst::filters

/*
 * The math
 * --------
 *
 * One core. Simper's trapezoidal SVF with g = tan(pi fc / fs) and damping k is
 * exactly, in the prewarped bilinear s,
 *
 *     low = 1/D,  band = s/D,  high = s^2/D,   D = s^2 + k s + 1
 *
 * Two cores. Core a takes the input x, core b takes core a's band. Then
 *
 *     v2a = 1/D,  v1a = s/D,  v2b = s/D^2,  v1b = s^2/D^2,  hb = s^3/D^2
 *
 * and, after Andy, every 24 dB response is a mix (numerator over D^2):
 *
 *     Lowpass   v2a - k v2b - v1b               1
 *     Highpass  ha - k hb - v1b                 s^4
 *     Bandpass  k^2 v1b                         k^2 s^2, unity at fc
 *     Notch     x - 2k v1a + k^2 v1b            (s^2 + 1)^2 = (D - k s)^2
 *     Peak      notch - 4 v1b                   (s^2 - 1)^2
 *     Allpass   x - 4k v1a + 4k^2 v1b           (s^2 - k s + 1)^2 = (D - 2 k s)^2
 *
 * so each mode is the 12 dB SVF response squared. Feeding core b from band,
 * not low, is what lets one pair of cores serve every mode: the state does not
 * depend on the mode, only the output mix does. The identities need the k in
 * the mix to be the cores' k, so g and k ramp and a1..a3 are rebuilt from them
 * each sample, as in CytomicSVFCascade.
 *
 * Resonance. Squaring doubles the peak in dB, so the per stage damping is
 * k = sqrt(2 - 2 res), the square root of the 12 dB SVF's k. Then stage Q is
 * the square root of the 12 dB Q and the lowpass peak height matches the 12 dB
 * SVF at the same res. At res 0, k = sqrt(2) and each core is a Butterworth, so
 * the lowpass and highpass are Linkwitz-Riley LR4 (-6 dB at fc) and
 * low + high = (s^2 - k s + 1) / D, the 12 dB allpass.
 *
 * There is no loop, so the lowpass is unity at dc for every res and the filter
 * cannot self-oscillate. As with the 12 dB SVF the lowpass peak sits a little
 * below fc at low resonance, where CytomicSVFCascade peaks exactly on fc.
 */

#endif // INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24_H
