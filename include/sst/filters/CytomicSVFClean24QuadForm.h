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

#ifndef INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24QUADFORM_H
#define INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24QUADFORM_H

#include "QuadFilterUnit.h"
#include "CytomicSVFClean24.h"

/*
 * The QuadFilterUnit form of CytomicSVFClean24. The subtype is the mode, in
 * the order of the fut_cytomic_svf subtypes.
 */

namespace sst::filters::cytomic_clean24_quadform
{
using Mode = cytomic_clean24::Mode;

template <typename TuningProvider>
void makeCoefficients(FilterCoefficientMaker<TuningProvider> *cm, float freq, float res,
                      float sampleRateInv, TuningProvider *provider)
{
    float lC[n_cm_coeffs]{};
    auto hz = 440 * FilterCoefficientMaker<TuningProvider>::provider_note_to_pitch_ignoring_tuning(
                        provider, freq);
    cytomic_clean24::detail::makeCoeffs(hz, res, sampleRateInv, lC);
    cm->FromDirect(lC);
}

template <Mode M> inline SIMD_M128 process(QuadFilterUnitState *__restrict f, SIMD_M128 in)
{
    cytomic_clean24::detail::advanceCoeffs(f->C, f->dC);
    return cytomic_clean24::detail::step<M>(f->C, &f->R[0], &f->R[2], in);
}

inline FilterUnitQFPtr processForSubtype(int subtype)
{
    switch (subtype)
    {
    case st_cytomic_lp:
        return process<Mode::Lowpass>;
    case st_cytomic_hp:
        return process<Mode::Highpass>;
    case st_cytomic_bp:
        return process<Mode::Bandpass>;
    case st_cytomic_notch:
        return process<Mode::Notch>;
    case st_cytomic_peak:
        return process<Mode::Peak>;
    case st_cytomic_allpass:
        return process<Mode::Allpass>;
    }
    return nullptr;
}
} // namespace sst::filters::cytomic_clean24_quadform

#endif // INCLUDE_SST_FILTERS_CYTOMICSVFCLEAN24QUADFORM_H
