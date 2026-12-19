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

#include "TestUtils.h"
#include "sst/filters/CytomicSVFClean24.h"

#include <cmath>
#include <complex>
#include <random>
#include <vector>

namespace
{
namespace sccd = sst::filters::cytomic_clean24::detail;
using Mode = sst::filters::cytomic_clean24::Mode;
template <Mode M> using Clean24 = sst::filters::CytomicSVFClean24<M>;

constexpr double sr = 48000.0;
constexpr float srInv = 1.f / 48000.f;

std::vector<float> testSignal(int len)
{
    std::vector<float> res(len);
    std::minstd_rand gen(8675309);
    std::uniform_real_distribution<float> dist(-1.f, 1.f);
    double saw{0};
    for (int i = 0; i < len; ++i)
    {
        saw += 110.0 / sr;
        if (saw > 1)
            saw -= 2;
        res[i] = (i == 0 ? 1.f : 0.f) + 0.3f * dist(gen) + 0.5f * (float)saw;
    }
    return res;
}

// prewarped bilinear s at frequency f for cutoff fc
std::complex<double> sAt(double fc, double f)
{
    auto g = std::tan(M_PI * fc / sr);
    auto zi = std::exp(std::complex<double>(0, -2.0 * M_PI * f / sr));
    return (1. - zi) / (g * (1. + zi));
}

// the 12 dB svf response squared, per mode
template <Mode M> std::complex<double> analytic(double fc, double k, double f)
{
    auto s = sAt(fc, f);
    auto D = s * s + k * s + 1.;
    std::complex<double> n;
    switch (M)
    {
    case Mode::Lowpass:
        n = 1.;
        break;
    case Mode::Highpass:
        n = s * s * s * s;
        break;
    case Mode::Bandpass:
        n = k * k * s * s;
        break;
    case Mode::Notch:
        n = (s * s + 1.) * (s * s + 1.);
        break;
    case Mode::Peak:
        n = (s * s - 1.) * (s * s - 1.);
        break;
    case Mode::Allpass:
        n = (s * s - k * s + 1.) * (s * s - k * s + 1.);
        break;
    }
    return n / (D * D);
}

template <Mode M> double analyticError(double fc, double res)
{
    float c[sccd::Coeff::count];
    sccd::makeCoeffs(fc, res, srInv, c);
    SIMD_M128 C[sccd::Coeff::count], ic1[2], ic2[2];
    for (int i = 0; i < sccd::Coeff::count; ++i)
        C[i] = SIMD_MM(set1_ps)(c[i]);
    for (int i = 0; i < 2; ++i)
        ic1[i] = ic2[i] = SIMD_MM(setzero_ps)();

    std::vector<double> ir(1 << 16);
    float r4 alignas(16)[4];
    for (size_t i = 0; i < ir.size(); ++i)
    {
        auto o = sccd::step<M>(C, ic1, ic2, SIMD_MM(set1_ps)(i == 0 ? 1.f : 0.f));
        SIMD_MM(store_ps)(r4, o);
        ir[i] = r4[0];
    }

    double maxErr{0}, maxH{0};
    for (int i = 0; i < 60; ++i)
    {
        auto f = 20.0 * std::pow(2.0, i * std::log2(23000.0 / 20.0) / 59);
        auto rot = std::exp(std::complex<double>(0, -2.0 * M_PI * f / sr));
        std::complex<double> zn{1, 0}, dtft{0, 0};
        for (auto v : ir)
        {
            dtft += v * zn;
            zn *= rot;
        }
        auto h = analytic<M>(fc, c[sccd::Coeff::k], f);
        maxErr = std::max(maxErr, std::abs(dtft - h));
        maxH = std::max(maxH, std::abs(h));
    }
    return maxErr / maxH;
}

// peak of |h| in dB over a fine log sweep
template <typename H> double peakDB(H &&h)
{
    double p{0};
    for (int i = 0; i < 20000; ++i)
    {
        auto f = 20.0 * std::pow(2.0, i * std::log2(23000.0 / 20.0) / 19999);
        p = std::max(p, std::abs(h(f)));
    }
    return 20 * std::log10(p);
}

template <Mode M> void stressFilter(bool fm, bool sawLfo, double lfoHz, double seconds = 10)
{
    constexpr int bs = 16;
    const int blocks = (int)(seconds * sr / bs);
    Clean24<M> f;
    std::minstd_rand gen(2112);
    std::uniform_real_distribution<float> dist(-1.f, 1.f);

    double saw{0}, lfo{0}, maxOut{0};
    float in[bs], freq[bs], out[bs];
    for (int b = 0; b < blocks; ++b)
    {
        auto res = 0.495f + 0.495f * std::sin(b * 0.001f);
        for (int i = 0; i < bs; ++i)
        {
            saw += 110 / sr;
            if (saw > 1)
                saw -= 2;
            in[i] = b % 2 ? (float)saw : dist(gen);
            lfo += lfoHz / sr;
            if (lfo > 1)
                lfo -= 1;
            auto l = sawLfo ? lfo : 0.5 + 0.5 * std::sin(2 * M_PI * lfo);
            freq[i] = (float)(20.0 * std::pow(0.49 * sr / 20.0, l));
        }
        f.template setCoeffForBlock<bs>(freq[0], res, srInv);
        if (fm)
            f.template processBlockFM<bs>(in, freq, out);
        else
            f.template processBlock<bs>(in, out);
        for (int i = 0; i < bs; ++i)
        {
            REQUIRE(std::isfinite(out[i]));
            maxOut = std::max(maxOut, (double)std::fabs(out[i]));
        }
    }
    // peak is 4 / k^2 at the cutoff, 200 at the top of the range
    auto limit = M == Mode::Peak ? 2 * 4 / (sccd::kForResonance(1) * sccd::kForResonance(1)) : 100;
    INFO("mode=" << (int)M << " maxOut=" << maxOut);
    REQUIRE(maxOut < limit);
}
} // namespace

TEST_CASE("Cytomic Clean24 Analytic Response")
{
    for (auto fc : {100.0, 1000.0, 8000.0})
    {
        for (auto res : {0.0, 0.5, 0.8, 0.95})
        {
            DYNAMIC_SECTION("fc=" << fc << " res=" << res)
            {
                // float state rounds harder at small g
                auto tol = fc < 500 ? 2e-4 : 5e-5;
                REQUIRE(analyticError<Mode::Lowpass>(fc, res) < tol);
                REQUIRE(analyticError<Mode::Highpass>(fc, res) < tol);
                REQUIRE(analyticError<Mode::Bandpass>(fc, res) < tol);
                REQUIRE(analyticError<Mode::Notch>(fc, res) < tol);
                REQUIRE(analyticError<Mode::Peak>(fc, res) < tol);
                REQUIRE(analyticError<Mode::Allpass>(fc, res) < tol);
            }
        }
    }
}

TEST_CASE("Cytomic Clean24 Response Identities")
{
    for (auto res : {0.0, 0.5, 0.95})
    {
        auto k = sccd::kForResonance(res);
        INFO("res=" << res);

        // no loop, so no passband loss
        REQUIRE(std::abs(analytic<Mode::Lowpass>(1000, k, 0)) == Approx(1).epsilon(1e-9));
        REQUIRE(std::abs(analytic<Mode::Bandpass>(1000, k, 1000)) == Approx(1).epsilon(1e-9));

        for (auto f : {0.0, 50.0, 300.0, 1000.0, 2500.0, 12000.0, 23900.0})
            REQUIRE(std::abs(analytic<Mode::Allpass>(1000, k, f)) == Approx(1).epsilon(1e-9));

        REQUIRE(std::abs(analytic<Mode::Notch>(1000, k, 1000)) < 1e-9);
        REQUIRE(std::abs(analytic<Mode::Notch>(1000, k, 0)) == Approx(1).epsilon(1e-9));
        REQUIRE(std::abs(analytic<Mode::Notch>(1000, k, 24000)) == Approx(1).epsilon(1e-9));

        // the 12 dB peak squared: unity at dc and nyquist, (2/k)^2 at the cutoff
        REQUIRE(analytic<Mode::Peak>(1000, k, 0).real() == Approx(1).epsilon(1e-9));
        REQUIRE(analytic<Mode::Peak>(1000, k, 24000).real() == Approx(1).epsilon(1e-9));
        REQUIRE(std::abs(analytic<Mode::Peak>(1000, k, 1000)) == Approx(4 / (k * k)).epsilon(1e-9));
    }

    SECTION("Zero resonance is a Linkwitz-Riley LR4 pair")
    {
        auto k = sccd::kForResonance(0);
        REQUIRE(k == Approx(std::sqrt(2.0)).epsilon(1e-12));
        REQUIRE(std::abs(analytic<Mode::Lowpass>(1000, k, 1000)) == Approx(0.5).epsilon(1e-9));
        REQUIRE(std::abs(analytic<Mode::Highpass>(1000, k, 1000)) == Approx(0.5).epsilon(1e-9));
        for (auto f : {10.0, 300.0, 1000.0, 2500.0, 12000.0})
        {
            auto s = sAt(1000, f);
            auto all2 = (s * s - k * s + 1.) / (s * s + k * s + 1.);
            auto sum = analytic<Mode::Lowpass>(1000, k, f) + analytic<Mode::Highpass>(1000, k, f);
            REQUIRE(std::abs(sum - all2) < 1e-9);
        }
    }

    SECTION("Lowpass peak tracks the 12 dB svf at high resonance")
    {
        for (auto res : {0.9, 0.95, 0.99})
        {
            auto k = sccd::kForResonance(res);
            auto k12 = 2 - 2 * res;
            auto p24 = peakDB([&](double f) { return analytic<Mode::Lowpass>(1000, k, f); });
            auto p12 = peakDB([&](double f) {
                auto s = sAt(1000, f);
                return 1. / (s * s + k12 * s + 1.);
            });
            INFO("res=" << res << " p24=" << p24 << " p12=" << p12);
            REQUIRE(p24 == Approx(p12).margin(0.5));
        }
    }
}

TEST_CASE("Cytomic Clean24 State Is Mode Independent")
{
    auto sig = testSignal(4096);
    Clean24<Mode::Lowpass> lp;
    Clean24<Mode::Allpass> ap;
    lp.setCoeff(700, 0.8, srInv);
    ap.setCoeff(700, 0.8, srInv);
    for (auto s : sig)
    {
        float a = s, b = s;
        lp.processBlockStep(a);
        ap.processBlockStep(b);
    }
    float l4 alignas(16)[4], a4 alignas(16)[4];
    for (int i = 0; i < 2; ++i)
    {
        SIMD_MM(store_ps)(l4, lp.ic1[i]);
        SIMD_MM(store_ps)(a4, ap.ic1[i]);
        REQUIRE(l4[0] == a4[0]);
        SIMD_MM(store_ps)(l4, lp.ic2[i]);
        SIMD_MM(store_ps)(a4, ap.ic2[i]);
        REQUIRE(l4[0] == a4[0]);
    }
}

TEST_CASE("Cytomic Clean24 Lanes")
{
    auto sig = testSignal(4096);
    Clean24<Mode::Lowpass> mono, stereo, right;
    mono.setCoeff(1200, 0.7, srInv);
    stereo.setCoeff(1200, 300, 0.7, 0.2, srInv);
    right.setCoeff(300, 0.2, srInv);
    for (auto s : sig)
    {
        float m = s, l = s, r = s, rr = s;
        mono.processBlockStep(m);
        stereo.processBlockStep(l, r);
        right.processBlockStep(rr);
        REQUIRE(l == m);
        REQUIRE(r == rr);
    }
}

TEST_CASE("Cytomic Clean24 FM")
{
    // a constant fm frequency matches block coefficients, up to fast tan
    constexpr int bs = 32;
    auto sig = testSignal(bs * 1000);
    Clean24<Mode::Highpass> block, fm;
    block.setCoeffForBlock<bs>(2000, 0.8, srInv);
    fm.setCoeffForBlock<bs>(2000, 0.8, srInv);

    float freq[bs];
    std::fill(freq, freq + bs, 2000.f);
    double maxErr{0}, maxV{0};
    for (int b = 0; b < 1000; ++b)
    {
        float ob[bs], of[bs];
        block.processBlock<bs>(sig.data() + b * bs, ob);
        fm.processBlockFM<bs>(sig.data() + b * bs, freq, of);
        block.retainCoeffForBlock<bs>();
        fm.retainCoeffForBlock<bs>();
        for (int i = 0; i < bs; ++i)
        {
            maxErr = std::max(maxErr, (double)std::fabs(ob[i] - of[i]));
            maxV = std::max(maxV, (double)std::fabs(ob[i]));
        }
    }
    REQUIRE(maxErr / maxV < 1e-3);
}

TEST_CASE("Cytomic Clean24 Cutoff Jumps")
{
    // a saw lfo snaps 23k to 20hz inside one block ramp; the mixes need exact cores there
    stressFilter<Mode::Highpass>(false, true, 5, 1);
    stressFilter<Mode::Notch>(false, true, 5, 1);
    stressFilter<Mode::Allpass>(false, true, 5, 1);
}

TEST_CASE("Cytomic Clean24 Modulation Stress", "[.stress]")
{
    for (auto fm : {false, true})
    {
        for (auto saw : {false, true})
        {
            for (auto hz : {1000.0, 5000.0})
            {
                INFO("fm=" << fm << " saw=" << saw << " hz=" << hz);
                stressFilter<Mode::Lowpass>(fm, saw, hz);
                stressFilter<Mode::Highpass>(fm, saw, hz);
                stressFilter<Mode::Bandpass>(fm, saw, hz);
                stressFilter<Mode::Notch>(fm, saw, hz);
                stressFilter<Mode::Peak>(fm, saw, hz);
                stressFilter<Mode::Allpass>(fm, saw, hz);
            }
        }
    }
}

namespace
{
template <Mode M> void quadMatchesStandalone(int subtype)
{
    using tp_t = sst::filters::detail::BasicTuningProvider;
    constexpr float pitch = 7.f, res = 0.7f;
    auto type = sst::filters::fut_cytomic_clean24;

    auto qfu = sst::filters::QuadFilterUnitState{};
    for (int i = 0; i < 4; ++i)
        qfu.active[i] = (int)0xffffffff;
    std::fill(qfu.R, qfu.R + sst::filters::n_filter_registers, SIMD_MM(setzero_ps)());

    sst::filters::FilterCoefficientMaker<tp_t> cm;
    cm.setSampleRateAndBlockSize(sr, 32);
    cm.MakeCoeffs(pitch, res, type, (sst::filters::FilterSubType)subtype, nullptr, false);
    cm.updateState(qfu);
    auto fn = sst::filters::GetQFPtrFilterUnit(type, (sst::filters::FilterSubType)subtype);
    REQUIRE(fn);

    Clean24<M> sa;
    sa.setCoeff(440.f * tp_t::note_to_pitch_ignoring_tuning(pitch), res, srInv);

    float r4 alignas(16)[4];
    for (auto s : testSignal(4096))
    {
        SIMD_MM(store_ps)(r4, fn(&qfu, SIMD_MM(set1_ps)(s)));
        float o = s;
        sa.processBlockStep(o);
        REQUIRE(r4[0] == o);
        REQUIRE(r4[3] == o);
    }
}
} // namespace

TEST_CASE("Cytomic Clean24 Quad Form")
{
    using namespace sst::filters;

    SECTION("Quad form matches standalone for every subtype")
    {
        quadMatchesStandalone<Mode::Lowpass>(st_cytomic_lp);
        quadMatchesStandalone<Mode::Highpass>(st_cytomic_hp);
        quadMatchesStandalone<Mode::Bandpass>(st_cytomic_bp);
        quadMatchesStandalone<Mode::Notch>(st_cytomic_notch);
        quadMatchesStandalone<Mode::Peak>(st_cytomic_peak);
        quadMatchesStandalone<Mode::Allpass>(st_cytomic_allpass);
    }

    SECTION("Subtype bounds")
    {
        REQUIRE(fut_subcount[fut_cytomic_clean24] == 6);
        REQUIRE(GetQFPtrFilterUnit(fut_cytomic_clean24, st_cytomic_allpass));
        REQUIRE_FALSE(GetQFPtrFilterUnit(fut_cytomic_clean24, st_cytomic_bell));
    }

    SECTION("Filters++ clean configurations all resolve")
    {
        namespace sfpp = sst::filtersplusplus;
        auto configs =
            sfpp::Filter::availableModelConfigurations(sfpp::FilterModel::CytomicCascade);
        int clean{0};
        for (const auto &c : configs)
        {
            if (c.dt != sfpp::DriveMode::Clean)
                continue;
            clean++;
            auto filter = sfpp::Filter();
            filter.setFilterModel(sfpp::FilterModel::CytomicCascade);
            filter.setModelConfiguration(c);
            filter.setSampleRateAndBlockSize(48000, 16);
            REQUIRE(filter.prepareInstance());
        }
        REQUIRE(clean == 6);
    }
}

TEST_CASE("Cytomic Clean24 RMS")
{
    using namespace TestUtils;
    namespace sfpp = sst::filtersplusplus;
    using sfpp::DriveMode, sfpp::Passband, sfpp::Slope, sfpp::FilterSubModel;
    using sst::filters::FilterType, sst::filters::FilterSubType;

    auto check = [](FilterSubType st, Passband pb, const RMSSet &r) {
        runTest({FilterType::fut_cytomic_clean24, st, r});
        runTest(sfpp::FilterModel::CytomicCascade,
                {pb, Slope::Slope_24dB, DriveMode::Clean, FilterSubModel::UNSUPPORTED}, 0.f, 0.5f,
                r);
    };

    SECTION("LP")
    {
        check(FilterSubType::st_cytomic_lp, Passband::LP,
              {-2.71233f, -1.53849f, -3.13789f, -26.9471f, -52.2308f});
    }
    SECTION("HP")
    {
        check(FilterSubType::st_cytomic_hp, Passband::HP,
              {-41.1999f, -26.9693f, -3.19507f, -1.55629f, -3.00014f});
    }
    SECTION("BP")
    {
        check(FilterSubType::st_cytomic_bp, Passband::BP,
              {-31.3739f, -15.1111f, -3.21439f, -15.718f, -53.9758f});
    }
    SECTION("Notch")
    {
        check(FilterSubType::st_cytomic_notch, Passband::Notch,
              {-3.29255f, -5.51532f, -26.7354f, -5.2926f, -3.02473f});
    }
    SECTION("Peak")
    {
        check(FilterSubType::st_cytomic_peak, Passband::Peak,
              {-2.1369f, 1.75067f, 8.83766f, 1.54644f, -2.97518f});
    }
    SECTION("Allpass")
    {
        check(FilterSubType::st_cytomic_allpass, Passband::Allpass,
              {-3.11636f, -3.25433f, -3.31199f, -3.04927f, -3.01266f});
    }
}
