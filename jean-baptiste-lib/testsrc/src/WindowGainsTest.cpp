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
#include "tools/OverlapAdd.hpp"
#include "windows/SelectedWindow.hpp"
#include "windows/WindowGains.hpp"

namespace jb::testing {

namespace {

using Complex = std::complex<double>;

constexpr std::size_t kStage{6};
constexpr std::size_t kFrameSize{1 << kStage};
constexpr std::size_t kHopSize{kFrameSize / 4};
constexpr double kTolerance{1e-9};

using FrameSize = std::integral_constant<std::size_t, kFrameSize>;
using Hop = std::integral_constant<std::size_t, kHopSize>;

template <typename WindowOption>
using Window = windows::SelectedWindow<WindowOption, FrameSize, Complex>;

template <typename WindowOption>
auto createForward()
{
    return AlgorithmFactory<
        kStage,
        kStage + 1,
        options::Radix_2,
        options::Decimation_In_Time,
        options::Direction_Forward,
        WindowOption,
        options::Normalization_No,
        Complex,
        options::Data_Real,
        options::Window_Before>{}
        .getAlgorithm(kStage);
}

template <typename WindowOption>
auto createInverse()
{
    return AlgorithmFactory<
        kStage,
        kStage + 1,
        options::Radix_2,
        options::Decimation_In_Time,
        options::Direction_Backward,
        WindowOption,
        options::Normalization_Division_By_Length,
        Complex,
        options::Data_Real,
        options::Window_After>{}
        .getAlgorithm(kStage);
}

} // namespace

// The sine window's overlap sum is N / (2 * H) = 2 at 75 % overlap, which is what inspect used as a fixed gain.
TEST(WindowGainsTest, GivesTheSineWindowAConstantGainOfOneHalfAt75PercentOverlap)
{
    constexpr auto gains = windows::overlapAddGains<Window<options::Window_Cosine>, Hop>();

    for (std::size_t position = 0; position < gains.size(); ++position) {
        EXPECT_NEAR(gains[position], 0.5, kTolerance) << "position " << position;
    }
}

TEST(WindowGainsTest, SumsTheSineWindowToItsClosedForm)
{
    constexpr auto sum = windows::coherentSum<Window<options::Window_Cosine>>();

    // sum(sin(pi * n / N)) = cot(pi / (2 * N))
    EXPECT_NEAR(sum, 1.0 / std::tan(std::numbers::pi / (2.0 * kFrameSize)), kTolerance);
}

TEST(WindowGainsTest, GivesNoWindowTheReciprocalOfTheNumberOfOverlappingFrames)
{
    constexpr auto gains = windows::overlapAddGains<Window<options::Window_None>, Hop>();

    for (const auto gain : gains) {
        EXPECT_DOUBLE_EQ(gain, 0.25);
    }
}

// The squared Blackman windows don't add up to a constant at 75 % overlap, so a single gain would leave a ripple.
TEST(WindowGainsTest, ReconstructsTheSignalWithAWindowWhoseOverlapSumVaries)
{
    using Option = options::Window_Blackman;
    constexpr auto gains = windows::overlapAddGains<Window<Option>, Hop>();
    ASSERT_GT(std::ranges::max(gains) - std::ranges::min(gains), 0.01);

    auto forward = createForward<Option>();
    auto inverse = createInverse<Option>();
    tools::OverlapAdd<FrameSize, Hop, Complex> overlapAdd;

    constexpr std::size_t kNumFrames{12};
    std::vector<double> signal(kHopSize * (kNumFrames - 1) + kFrameSize);
    for (std::size_t idx = 0; idx < signal.size(); ++idx) {
        signal[idx] = std::sin(0.37 * static_cast<double>(idx)) + 0.25 * static_cast<double>(idx % 3);
    }

    std::vector<double> output;
    for (std::size_t frame = 0; frame < kNumFrames; ++frame) {
        std::vector<Complex> data(kFrameSize);
        for (std::size_t idx = 0; idx < kFrameSize; ++idx) {
            data[idx] = Complex(signal[frame * kHopSize + idx], 0.0);
        }

        (*forward)(data);
        (*inverse)(data);

        std::array<double, kHopSize> out{};
        overlapAdd(std::span<const Complex, kFrameSize>(data), out);
        for (std::size_t position = 0; position < kHopSize; ++position) {
            output.push_back(out[position] * gains[position]);
        }
    }

    // From the fourth hop on every output sample is covered by all overlapping frames.
    for (std::size_t idx = kFrameSize - kHopSize; idx < output.size(); ++idx) {
        EXPECT_NEAR(output[idx], signal[idx], kTolerance) << "sample " << idx;
    }
}

// The periodic Hann window doesn't leak into bins two or more bins away, so the sinusoid's mirror at -k doesn't disturb
// bin k and the scaled magnitude is exactly the amplitude.
TEST(WindowGainsTest, ScalesAFullScaleSinusoidToOne)
{
    using Option = options::Window_vonHann;
    constexpr double kScale = 2.0 / windows::coherentSum<Window<Option>>();
    constexpr std::size_t kBin{8};

    auto forward = createForward<Option>();
    std::vector<Complex> data(kFrameSize);
    for (std::size_t idx = 0; idx < kFrameSize; ++idx) {
        data[idx] = Complex(std::sin(2.0 * std::numbers::pi * kBin * static_cast<double>(idx) / kFrameSize), 0.0);
    }

    (*forward)(data);

    EXPECT_NEAR(std::abs(data[kBin]) * kScale, 1.0, kTolerance);
}

} // namespace jb::testing
