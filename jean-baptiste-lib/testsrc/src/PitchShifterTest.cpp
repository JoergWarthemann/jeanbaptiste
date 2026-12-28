#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numbers>
#include <span>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "AlgorithmFactory.hpp"
#include "Options.hpp"
#include "spectrum/PitchShifter.hpp"

namespace jb::testing {

namespace {

using Complex = std::complex<double>;

constexpr std::size_t kStage{6};
constexpr std::size_t kFrameSize{1 << kStage};
constexpr std::size_t kHopSize{kFrameSize / 4};
constexpr double kTolerance{1e-9};

using Shifter = spectrum::PitchShifter<
    std::integral_constant<std::size_t, kFrameSize>,
    std::integral_constant<std::size_t, kHopSize>,
    Complex>;
constexpr std::size_t kNumBins{Shifter::kNumBins};
using Bins = std::array<Complex, kNumBins>;

// The spectra of consecutive frames of a cosine at `frequency` bins, as the forward transform of inspect creates them.
std::vector<Bins> createSpectra(const double frequency, const std::size_t numFrames)
{
    auto forward =
        AlgorithmFactory<
            kStage,
            kStage + 1,
            options::Radix_2,
            options::Decimation_In_Time,
            options::Direction_Forward,
            options::Window_Cosine,
            options::Normalization_No,
            Complex,
            options::Data_Real,
            options::Window_Before>{}
            .getAlgorithm(kStage);

    std::vector<Bins> spectra(numFrames);
    for (std::size_t frame = 0; frame < numFrames; ++frame) {
        std::vector<Complex> data(kFrameSize);
        for (std::size_t idx = 0; idx < kFrameSize; ++idx) {
            const auto sample = static_cast<double>(frame * kHopSize + idx);
            data[idx] = Complex(std::cos(2.0 * std::numbers::pi * frequency * sample / kFrameSize), 0.0);
        }

        (*forward)(data);
        std::copy_n(data.begin(), kNumBins, spectra[frame].begin());
    }

    return spectra;
}

std::size_t strongestBin(const Bins& bins)
{
    const auto strongest = std::ranges::max_element(bins, {}, [](const Complex& bin) {
        return std::abs(bin);
    });

    return static_cast<std::size_t>(strongest - bins.begin());
}

} // namespace

TEST(PitchShifterTest, ShiftsASinusoidUpByAnOctave)
{
    Shifter shifter;
    auto spectra = createSpectra(5.0, 4);

    for (auto& bins : spectra) {
        shifter.process(bins, 2.0);
        EXPECT_EQ(strongestBin(bins), 10U);
    }
}

TEST(PitchShifterTest, ShiftsASinusoidDownByAFifth)
{
    Shifter shifter;
    auto spectra = createSpectra(12.0, 4);

    for (auto& bins : spectra) {
        shifter.process(bins, 2.0 / 3.0);
        EXPECT_EQ(strongestBin(bins), 8U);
    }
}

// The output phase of the shifted peak has to advance by the shifted frequency from frame to frame.
TEST(PitchShifterTest, KeepsThePhaseOfTheShiftedSinusoidConsistent)
{
    constexpr double kFrequency{5.3};
    constexpr double kRatio{1.5};
    Shifter shifter;
    auto spectra = createSpectra(kFrequency, 4);

    for (auto& bins : spectra) {
        shifter.process(bins, kRatio);
    }

    const std::size_t peak = strongestBin(spectra.back());
    const double advance = std::arg(spectra[3][peak]) - std::arg(spectra[2][peak]);
    // The leakage of the cosine's negative frequency limits the frequency estimate to about 1e-3 bins.
    EXPECT_NEAR(
        tools::internal::reduceRange(advance - Shifter::Estimator::kPhasePerHop * kFrequency * kRatio), 0.0, 1e-2);
}

TEST(PitchShifterTest, DiscardsContentShiftedAboveNyquist)
{
    Shifter shifter;
    auto spectra = createSpectra(20.0, 2);

    for (auto& bins : spectra) {
        shifter.process(bins, 2.0);
    }

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_NEAR(std::abs(spectra.back()[bin]), 0.0, kTolerance) << "bin " << bin;
    }
}

TEST(PitchShifterTest, PassThroughLeavesTheFrameUntouched)
{
    Shifter shifter;
    spectrum::IPitchShifter<std::integral_constant<std::size_t, kFrameSize>, Complex>& interface = shifter;
    const auto spectra = createSpectra(5.3, 1);
    const auto bins = spectra.front();

    interface.passThrough(bins);

    EXPECT_EQ(bins, spectra.front());
}

// Resuming after unshifted frames must continue the phase of the sinusoid instead of starting from scratch.
TEST(PitchShifterTest, ResumesSeamlesslyAfterPassThrough)
{
    constexpr double kFrequency{5.3};
    Shifter shifter;
    auto spectra = createSpectra(kFrequency, 3);

    shifter.passThrough(spectra[0]);
    shifter.passThrough(spectra[1]);
    const auto unshifted = spectra[2];
    shifter.process(spectra[2], 1.0);

    for (std::size_t bin = 3; bin <= 8; ++bin) {
        EXPECT_NEAR(std::abs(spectra[2][bin] - unshifted[bin]), 0.0, 1e-6) << "bin " << bin;
    }
}

TEST(PitchShifterTest, ResetStartsANewStream)
{
    Shifter shifter;
    const auto spectra = createSpectra(5.3, 2);

    auto first = spectra[1];
    shifter.process(first, 1.5);

    auto earlier = spectra[0];
    shifter.process(earlier, 1.5);
    shifter.reset();
    auto second = spectra[1];
    shifter.process(second, 1.5);

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_NEAR(std::abs(second[bin] - first[bin]), 0.0, kTolerance) << "bin " << bin;
    }
}

} // namespace jb::testing
