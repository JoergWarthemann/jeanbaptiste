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
#include "spectrum/PhaseAdvanceEstimator.hpp"
#include "tools/SineCosine.hpp"

namespace jb::testing {

namespace {

using Complex = std::complex<double>;

template <std::size_t SampleCnt, std::size_t HopSize>
using Estimator = spectrum::PhaseAdvanceEstimator<
    std::integral_constant<std::size_t, SampleCnt>,
    std::integral_constant<std::size_t, HopSize>,
    double>;

constexpr std::size_t kSampleCnt{16};
constexpr std::size_t kHopSize{kSampleCnt / 4};
constexpr std::size_t kNumBins{Estimator<kSampleCnt, kHopSize>::kNumBins};
constexpr double kTolerance{1e-9};

using Phases = std::array<double, kNumBins>;

// The phases of frame `frame` of a stationary sinusoid at `frequency` bins, with an arbitrary start phase per bin.
Phases createStationaryPhases(const double frequency, const std::size_t frame)
{
    Phases phases{};
    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        phases[bin] = tools::internal::reduceRange(
            0.3 * static_cast<double>(bin) + Estimator<kSampleCnt, kHopSize>::kPhasePerHop * frequency * static_cast<double>(frame));
    }

    return phases;
}

} // namespace

TEST(PhaseAdvanceEstimatorTest, ReportsTheBinCentresWithoutAPreviousFrame)
{
    Estimator<kSampleCnt, kHopSize> estimator;
    const auto phases = createStationaryPhases(3.3, 0);
    Phases trueFrequencies{};

    estimator(std::span<const double, kNumBins>(phases), trueFrequencies);

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_DOUBLE_EQ(trueFrequencies[bin], static_cast<double>(bin));
    }
}

TEST(PhaseAdvanceEstimatorTest, EstimatesTheFrequencyOfAStationarySinusoid)
{
    constexpr double kFrequency{3.3};
    Estimator<kSampleCnt, kHopSize> estimator;
    Phases trueFrequencies{};

    for (std::size_t frame = 0; frame < 3; ++frame) {
        const auto phases = createStationaryPhases(kFrequency, frame);
        estimator(std::span<const double, kNumBins>(phases), trueFrequencies);
    }

    // At 75 % overlap the estimate is unambiguous within 2 bins of the frequency.
    for (std::size_t bin = 2; bin <= 5; ++bin) {
        EXPECT_NEAR(trueFrequencies[bin], kFrequency, kTolerance) << "bin " << bin;
    }
}

// 12 does not divide 64, so the expected phase advances are not just multiples of pi / 2. Bins 4 and 5 advance by
// more than pi before wrapping.
TEST(PhaseAdvanceEstimatorTest, EstimatesTheFrequencyWhenTheHopDoesNotDivideTheFrame)
{
    using Wrapped = Estimator<64, 12>;
    constexpr double kFrequency{4.4};
    Wrapped estimator;
    std::array<double, Wrapped::kNumBins> trueFrequencies{};

    for (std::size_t frame = 0; frame < 2; ++frame) {
        std::array<double, Wrapped::kNumBins> phases{};
        for (std::size_t bin = 0; bin < Wrapped::kNumBins; ++bin) {
            phases[bin] = tools::internal::reduceRange(
                0.3 * static_cast<double>(bin) + Wrapped::kPhasePerHop * kFrequency * static_cast<double>(frame));
        }
        estimator(std::span<const double, Wrapped::kNumBins>(phases), trueFrequencies);
    }

    for (std::size_t bin = 4; bin <= 5; ++bin) {
        EXPECT_NEAR(trueFrequencies[bin], kFrequency, kTolerance) << "bin " << bin;
    }
}

TEST(PhaseAdvanceEstimatorTest, SyncProvidesThePreviousFrame)
{
    constexpr double kFrequency{6.8};
    Estimator<kSampleCnt, kHopSize> estimator;
    const auto first = createStationaryPhases(kFrequency, 0);
    const auto second = createStationaryPhases(kFrequency, 1);
    Phases trueFrequencies{};

    estimator.sync(std::span<const double, kNumBins>(first));
    estimator(std::span<const double, kNumBins>(second), trueFrequencies);

    EXPECT_NEAR(trueFrequencies[7], kFrequency, kTolerance);
}

TEST(PhaseAdvanceEstimatorTest, ResetForgetsThePreviousFrame)
{
    Estimator<kSampleCnt, kHopSize> estimator;
    const auto first = createStationaryPhases(3.3, 0);
    const auto second = createStationaryPhases(3.3, 1);
    Phases trueFrequencies{};

    estimator.sync(std::span<const double, kNumBins>(first));
    estimator.reset();
    estimator(std::span<const double, kNumBins>(second), trueFrequencies);

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_DOUBLE_EQ(trueFrequencies[bin], static_cast<double>(bin));
    }
}

// Uses the library's real forward FFT, so the sign convention of kPhasePerHop is verified as well.
TEST(PhaseAdvanceEstimatorTest, EstimatesTheFrequencyFromForwardFftFrames)
{
    constexpr std::size_t kStage{6};
    constexpr std::size_t kFrameSize{1 << kStage};
    constexpr std::size_t kHop{kFrameSize / 4};
    constexpr std::size_t kBins{kFrameSize / 2 + 1};
    constexpr double kFrequency{10.25};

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
    Estimator<kFrameSize, kHop> estimator;
    std::array<double, kBins> trueFrequencies{};

    for (std::size_t frame = 0; frame < 2; ++frame) {
        std::vector<Complex> data(kFrameSize);
        for (std::size_t idx = 0; idx < kFrameSize; ++idx) {
            const auto sample = static_cast<double>(frame * kHop + idx);
            data[idx] = Complex(std::cos(2.0 * std::numbers::pi * kFrequency * sample / kFrameSize), 0.0);
        }

        (*forward)(data);

        std::array<double, kBins> phases{};
        for (std::size_t bin = 0; bin < kBins; ++bin) {
            phases[bin] = std::arg(data[bin]);
        }
        estimator(std::span<const double, kBins>(phases), trueFrequencies);
    }

    for (std::size_t bin = 9; bin <= 11; ++bin) {
        EXPECT_NEAR(trueFrequencies[bin], kFrequency, 1e-2) << "bin " << bin;
    }
}

} // namespace jb::testing
