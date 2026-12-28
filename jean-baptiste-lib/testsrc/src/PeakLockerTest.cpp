#include <array>
#include <complex>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "spectrum/PeakLocker.hpp"
#include "tools/SineCosine.hpp"

namespace jb::testing {

namespace {

using Complex = std::complex<double>;
using Locker = spectrum::PeakLocker<
    std::integral_constant<std::size_t, 16>,
    std::integral_constant<std::size_t, 4>,
    Complex>;

constexpr std::size_t kNumBins{Locker::kNumBins};
constexpr double kTolerance{1e-9};

using Values = std::array<double, kNumBins>;
using Bins = std::array<Complex, kNumBins>;

Values createPhases(const double offset = 0.0)
{
    Values phases{};
    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        phases[bin] = tools::internal::reduceRange(0.3 * static_cast<double>(bin) + offset);
    }

    return phases;
}

Values createBinCentres()
{
    Values frequencies{};
    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        frequencies[bin] = static_cast<double>(bin);
    }

    return frequencies;
}

Bins shift(Locker& locker, const Values& magnitudes, const Values& phases, const Values& trueFrequencies,
    const std::vector<std::size_t>& peaks, const double ratio)
{
    Bins bins{};
    locker(std::span<const double, kNumBins>(magnitudes), std::span<const double, kNumBins>(phases),
        std::span<const double, kNumBins>(trueFrequencies), std::span<const std::size_t>(peaks), ratio, bins);

    return bins;
}

} // namespace

TEST(PeakLockerTest, RatioOneReproducesAStationaryFrameAfterSync)
{
    constexpr double kFrequency{4.2};
    Locker locker;
    const Values magnitudes{1, 0, 1, 2, 5, 2, 1, 0, 1};
    const auto previous = createPhases();
    const auto current = createPhases(Locker::Estimator::kPhasePerHop * kFrequency);
    auto trueFrequencies = createBinCentres();
    trueFrequencies[4] = kFrequency;

    locker.sync(std::span<const double, kNumBins>(previous));
    const auto bins = shift(locker, magnitudes, current, trueFrequencies, {4}, 1.0);

    for (std::size_t bin = 1; bin + 1 < kNumBins; ++bin) {
        EXPECT_NEAR(std::abs(bins[bin] - std::polar(magnitudes[bin], current[bin])), 0.0, kTolerance) << "bin " << bin;
    }
    EXPECT_DOUBLE_EQ(bins.front().imag(), 0.0);
    EXPECT_DOUBLE_EQ(bins.back().imag(), 0.0);
}

TEST(PeakLockerTest, MovesTheRegionOfAPeakByTheSameOffset)
{
    Locker locker;
    const Values magnitudes{0, 1, 2, 5, 2, 1, 0, 0, 0};

    const auto bins = shift(locker, magnitudes, createPhases(), createBinCentres(), {3}, 2.0);

    // Peak 3 moves to bin 6, so every bin moves up by 3. The Nyquist bin is left out as its imaginary part is dropped.
    const std::array<double, kNumBins - 1> expected{0, 0, 0, 0, 1, 2, 5, 2};
    for (std::size_t bin = 0; bin < expected.size(); ++bin) {
        EXPECT_NEAR(std::abs(bins[bin]), expected[bin], kTolerance) << "bin " << bin;
    }
}

TEST(PeakLockerTest, KeepsThePhaseRelationsWithinARegion)
{
    Locker locker;
    const Values magnitudes{0, 1, 2, 5, 2, 1, 0, 0, 0};
    const auto phases = createPhases();

    const auto bins = shift(locker, magnitudes, phases, createBinCentres(), {3}, 2.0);

    // Bin 5 lands on Nyquist, whose imaginary part is dropped, so it is left out.
    for (std::size_t bin = 1; bin <= 4; ++bin) {
        EXPECT_NEAR(
            tools::internal::reduceRange(std::arg(bins[bin + 3]) - std::arg(bins[6]) - (phases[bin] - phases[3])),
            0.0, kTolerance)
            << "bin " << bin;
    }
}

TEST(PeakLockerTest, AdvancesThePeakPhaseByTheScaledTrueFrequency)
{
    constexpr double kFrequency{3.1};
    constexpr double kRatio{2.0};
    Locker locker;
    const Values magnitudes{0, 1, 2, 5, 2, 1, 0, 0, 0};
    auto trueFrequencies = createBinCentres();
    trueFrequencies[3] = kFrequency;

    const auto first = shift(locker, magnitudes, createPhases(), trueFrequencies, {3}, kRatio);
    const auto second = shift(locker, magnitudes, createPhases(), trueFrequencies, {3}, kRatio);

    EXPECT_NEAR(
        tools::internal::reduceRange(
            std::arg(second[6]) - std::arg(first[6]) - Locker::Estimator::kPhasePerHop * kFrequency * kRatio),
        0.0, kTolerance);
}

TEST(PeakLockerTest, DiscardsPeaksShiftedAboveNyquist)
{
    Locker locker;
    const Values magnitudes{0, 0, 0, 1, 2, 5, 2, 1, 0};

    const auto bins = shift(locker, magnitudes, createPhases(), createBinCentres(), {5}, 2.0);

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_DOUBLE_EQ(std::abs(bins[bin]), 0.0) << "bin " << bin;
    }
}

TEST(PeakLockerTest, ResolvesCollisionsInFavourOfTheStrongerBinAndThePeak)
{
    Locker locker;
    const Values magnitudes{0, 0, 1, 3, 6, 3, 5, 2, 1};

    // Peak 4 moves to 2 (offset -2, region 0 ... 6), peak 8 moves to 4 (offset -4, region 7 ... 8).
    const auto bins = shift(locker, magnitudes, createPhases(), createBinCentres(), {4, 8}, 0.5);

    EXPECT_NEAR(std::abs(bins[2]), 6.0, kTolerance);
    // Bin 5 (3) and bin 7 (2) both land on 3, the stronger one stays.
    EXPECT_NEAR(std::abs(bins[3]), 3.0, kTolerance);
    // Bin 6 (5) and peak 8 (1) both land on 4, the peak wins.
    EXPECT_NEAR(std::abs(bins[4]), 1.0, kTolerance);
}

TEST(PeakLockerTest, ResetForgetsTheOutputPhases)
{
    Locker locker;
    const Values magnitudes{0, 1, 2, 5, 2, 1, 0, 0, 0};
    const auto phases = createPhases();

    const auto first = shift(locker, magnitudes, phases, createBinCentres(), {3}, 1.5);
    locker.reset();
    const auto second = shift(locker, magnitudes, phases, createBinCentres(), {3}, 1.5);

    for (std::size_t bin = 0; bin < kNumBins; ++bin) {
        EXPECT_NEAR(std::abs(second[bin] - first[bin]), 0.0, kTolerance) << "bin " << bin;
    }
}

} // namespace jb::testing
