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

#include "catch2/catch2.hpp"
#include "sst/filters/CytomicSVF.h"
#include "TestUtils.h"

#include <iostream>
#include <cmath>
#include <utility>
#include <vector>
#include <complex>
#include <fstream>

std::vector<std::pair<float, float>> rmsCurve(int mode, double cutoffFreq, double bellAmp = 0.f)
{
    double sr{48000}, sri{1.0 / sr};

    sst::filters::CytomicSVF cy;

    std::vector<std::pair<float, float>> res;

    for (int key = 0; key < 128; ++key)
    {
        auto freq = 440.0 * pow(2.0, (key - 69.0) / 12);

        cy.setCoeff((sst::filters::CytomicSVF::Mode)mode, cutoffFreq, 0.7, sri, bellAmp);
        cy.init();

        float rmsIn{0}, rmsOut{0};
        int npoints = sr * 0.1;
        for (int i = 0; i < npoints; ++i)
        {
            auto t = i * sri;
            float sinv = sin(2 * M_PI * t * freq);
            float s = sinv;
            sst::filters::CytomicSVF::step(cy, s, s);
            rmsIn += sinv * sinv;
            rmsOut += s * s;
        }
        rmsIn = sqrt(rmsIn / npoints);
        rmsOut = sqrt(rmsOut / npoints);
        res.emplace_back(freq, rmsOut / rmsIn);
    }
    return res;
}

TEST_CASE("Cytomic SVF")
{
    SECTION("Lowpass")
    {
        auto curve = rmsCurve((int)sst::filters::CytomicSVF::Mode::Lowpass, 440.0);
        float lastRMS = curve[0].second;
        for (auto [f, out] : curve)
        {
            INFO(f);

            if (f >= 440.0)
            {
                // decreasing beyond peak
                REQUIRE(lastRMS >= out);
            }
            lastRMS = out;
        }
    }

    SECTION("Highpass")
    {
        auto curve = rmsCurve((int)sst::filters::CytomicSVF::Mode::Highpass, 440.0);
        float lastRMS = curve[0].second;
        for (auto [f, out] : curve)
        {
            INFO(f);

            if (f <= 440.0)
            {
                // decreasing beyond peak
                REQUIRE(lastRMS <= out);
            }
            lastRMS = out;
        }
    }
}

TEST_CASE("Cytomic SVF Response Curves")
{
    REQUIRE(true);
#define MAKE_GNUPLOT 0

    for (int modei = (int)sst::filters::CytomicSVF::Mode::Lowpass;
         modei <= (int)sst::filters::CytomicSVF::Mode::HighShelf; ++modei)
    {
        auto mode = (sst::filters::CytomicSVF::Mode)modei;

        for (auto res = 0.0; res <= 1.0; res += 0.25)
        {
            DYNAMIC_SECTION("Mode: " << (int)mode << ", Res: " << res)
            {
                res = std::clamp(res, 0., 0.999999);

                static constexpr int nOut{6}, nPts{128};
                float freq[nPts], out[nOut][nPts], outBrute[nOut][nPts];

                /* Frequency Sweep */
                float fr = 220;
                auto res = 0.4;
                auto amp = 0.8;
                for (int idx = 0; idx < nOut; ++idx)
                {
                    float diff{0.f};
                    sst::filters::CytomicSVFGainProfile(mode, fr, res, amp, freq, out[idx], nPts);

                    // brute force it

                    for (int i = 0; i < nPts; ++i)
                    {
                        auto sr = 48000;
                        auto sri = 1.0 / sr;
                        sst::filters::CytomicSVF svf;
                        svf.setCoeff(mode, fr, res, sri, amp);
                        auto s = 2.0 * M_PI * freq[i] * sri;
                        auto t = 0.;
                        for (int j = 0; j < 100; ++j)
                        {
                            float v = sin(t);
                            auto r = v;
                            t += s;
                            sst::filters::CytomicSVF::step(svf, v, r);
                        }

                        double irms{0}, orms{0};
                        for (int j = 0; j < 1000; ++j)
                        {
                            float v = sin(t);
                            auto r = v;
                            t += s;
                            irms += v * v;
                            sst::filters::CytomicSVF::step(svf, v, r);
                            orms += v * v;
                        }
                        outBrute[idx][i] = std::sqrt(orms / irms);
                        diff += std::abs(out[idx][i] - outBrute[idx][i]);
                    }

                    if (mode == sst::filters::CytomicSVF::Mode::LowShelf ||
                        mode == sst::filters::CytomicSVF::Mode::HighShelf)
                    {
                        // Thr shelf is a bit frequency nudged
                        REQUIRE(diff / nPts < 0.02);
                    }
                    else
                    {
                        REQUIRE(diff / nPts < 0.0025);
                    }

                    fr = fr * 2;
                }
#if MAKE_GNUPLOT
                std::ofstream outFile("/tmp/cy.csv");
                if (outFile.is_open())
                {
                    for (auto i = 0U; i < nPts; ++i)
                    {
                        outFile << freq[i];
                        for (auto j = 0U; j < nOut; ++j)
                        {
                            outFile << ", " << out[j][i] << ", " << outBrute[j][i];
                        }
                        outFile << "\n";
                    }
                    outFile.close();
                }
#endif
            }
        }
    }
}

TEST_CASE("Cytomic SVF Quad Filter Test")
{
    using namespace TestUtils;
    namespace sfpp = sst::filtersplusplus;

    std::vector<RMSSet> ans = {
        {-2.81053f, -2.27167f, -3.09009f, -16.3563f, -51.5564f},
        {-31.4792f, -15.8393f, -3.12771f, -2.2901f, -3.00617f},
        {-17.8248f, -9.17934f, -3.11892f, -9.39847f, -31.4778f},
        {-3.10104f, -4.26682f, -23.7251f, -4.15931f, -3.01845f},
        {-2.52717f, -0.639164f, 2.90231f, -0.742297f, -2.99382f},
        {-2.99243f, -3.0779f, -3.15685f, -3.02565f, -3.01241f},
    };
    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_lp, ans[0]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::LP, 0, 0.5, ans[0]);

    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_hp, ans[1]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::HP, 0, 0.5, ans[1]);

    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_bp, ans[2]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::BP, 0, 0.5, ans[2]);

    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_notch, ans[3]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::Notch, 0, 0.5, ans[3]);

    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_peak, ans[4]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::Peak, 0, 0.5, ans[4]);

    runTest({FilterType::fut_cytomic_svf, FilterSubType::st_cytomic_allpass, ans[5]});
    runTest(sfpp::FilterModel::CytomicSVF, sfpp::Passband::Allpass, 0, 0.5, ans[5]);
}

namespace
{
// g and k placing the svf's poles exactly at f hz decaying 60 db in t60 seconds
void exactModeGK(double f, double t60, double sr, float &g, float &k)
{
    auto theta = 2.0 * M_PI * f / sr;
    auto r = std::pow(10.0, -3.0 / (t60 * sr));
    auto p = std::polar(r, theta);
    auto sp = (p - 1.0) / (p + 1.0);
    g = (float)std::abs(sp);
    k = (float)(-2.0 * sp.real() / std::abs(sp));
}
} // namespace

TEST_CASE("Cytomic SVF with g and k set per lane")
{
    using svf_t = sst::filters::CytomicSVF;
    double sr{96000};
    // q of 600 to 800, each lane its own, far past the 25 or so the res setters reach
    double freqs[4]{220, 880, 3500, 9000}, t60s[4]{6, 2, 0.5, 0.15};
    float g[4], k[4];
    for (int i = 0; i < 4; ++i)
        exactModeGK(freqs[i], t60s[i], sr, g[i], k[i]);

    SECTION("Each lane rings at its own frequency and decay")
    {
        svf_t cy;
        cy.init();
        cy.setCoeffGK(svf_t::Mode::Bandpass, g, k);
        cy.retainCoeffForBlock<1>();

        int n = (int)(sr * 3);
        std::vector<float> out[4];
        for (int s = 0; s < n; ++s)
        {
            float v[4];
            for (auto &x : v)
                x = s == 0 ? 1.f : 0.f;
            cy.processBlockStep(v[0], v[1], v[2], v[3]);
            for (int i = 0; i < 4; ++i)
                out[i].push_back(v[i]);
        }

        for (int i = 0; i < 4; ++i)
        {
            INFO("lane " << i << " at " << freqs[i] << " hz, t60 " << t60s[i]);
            // measured over half the t60, well above float noise
            auto end = (int)(sr * t60s[i] * 0.5);
            double first{-1}, last{-1};
            int crossings{0};
            for (int s = 1; s < end; ++s)
                if (out[i][s - 1] < 0 && out[i][s] >= 0)
                {
                    auto t = s - 1 + out[i][s - 1] / (out[i][s - 1] - out[i][s]);
                    if (first < 0)
                        first = t;
                    last = t;
                    crossings++;
                }
            auto measuredF = (crossings - 1) * sr / (last - first);
            REQUIRE(measuredF == Approx(freqs[i]).epsilon(1e-4));

            auto rmsDb = [&](int from, int len) {
                double sq{0};
                for (int s = from; s < from + len; ++s)
                    sq += out[i][s] * out[i][s];
                return 10 * std::log10(sq / len);
            };
            auto len = (int)(sr * 0.02);
            auto a = (int)(sr * t60s[i] * 0.05), b = (int)(sr * t60s[i] * 0.45);
            auto dbPerSecond = (rmsDb(a, len) - rmsDb(b, len)) * sr / (b - a);
            REQUIRE(60 / dbPerSecond == Approx(t60s[i]).epsilon(0.02));
        }
    }

    SECTION("The block form glides to the same coefficients")
    {
        float g2[4], k2[4];
        for (int i = 0; i < 4; ++i)
            exactModeGK(freqs[i] * 1.5, t60s[i] * 0.5, sr, g2[i], k2[i]);

        static constexpr int bs{16};
        svf_t glide, target;
        glide.init();
        glide.setCoeffForBlockGK<bs>(svf_t::Mode::Bandpass, g, k);
        for (int s = 0; s < bs; ++s)
        {
            float a{0}, b{0}, c{0}, d{0};
            glide.processBlockStep(a, b, c, d);
        }
        glide.setCoeffForBlockGK<bs>(svf_t::Mode::Bandpass, g2, k2);
        target.setCoeffGK(svf_t::Mode::Bandpass, g2, k2);
        for (int s = 0; s < bs; ++s)
        {
            float a{0}, b{0}, c{0}, d{0};
            glide.processBlockStep(a, b, c, d);
        }

        float got[4], want[4];
        for (auto [x, y] : {std::pair{glide.a1, target.a1}, std::pair{glide.a2, target.a2},
                            std::pair{glide.a3, target.a3}})
        {
            SIMD_MM(storeu_ps)(got, x);
            SIMD_MM(storeu_ps)(want, y);
            for (int i = 0; i < 4; ++i)
                REQUIRE(got[i] == Approx(want[i]).epsilon(1e-5));
        }
    }
}
