#include <array>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "spectrum/PeakDetector.hpp"

namespace jb::testing {

namespace {

template <std::size_t NumBins, std::size_t PeakRadius>
using Detector = spectrum::PeakDetector<
    std::integral_constant<std::size_t, NumBins>,
    std::integral_constant<std::size_t, PeakRadius>,
    double>;

template <std::size_t NumBins, std::size_t PeakRadius>
std::vector<std::size_t> detect(const std::array<double, NumBins>& magnitudes)
{
    Detector<NumBins, PeakRadius> detector;
    const auto peaks = detector(std::span<const double, NumBins>(magnitudes));
    return {peaks.begin(), peaks.end()};
}

} // namespace

TEST(PeakDetectorTest, FindsPeaks)
{
    static constexpr std::size_t kNumBins = 9;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{0, 1, 5, 2, 1, 3, 3, 0, 4};

    EXPECT_EQ((detect<kNumBins, kPeakRadius>(magnitudes)), (std::vector<std::size_t>{2, 8}));
}

TEST(PeakDetectorTest, FindsPeaksAtBothBorders)
{
    static constexpr std::size_t kNumBins = 7;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{5, 1, 0, 0, 0, 1, 5};

    EXPECT_EQ((detect<kNumBins, kPeakRadius>(magnitudes)), (std::vector<std::size_t>{0, 6}));
}

TEST(PeakDetectorTest, IgnoresPlateaus)
{
    static constexpr std::size_t kNumBins = 7;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{0, 1, 4, 4, 1, 0, 0};

    EXPECT_TRUE((detect<kNumBins, kPeakRadius>(magnitudes)).empty());
}

TEST(PeakDetectorTest, KeepsOnlyTheStrongerOfTwoPeaksWithinTheRadius)
{
    static constexpr std::size_t kNumBins = 9;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{0, 0, 3, 1, 4, 0, 0, 0, 0};

    EXPECT_EQ((detect<kNumBins, kPeakRadius>(magnitudes)), (std::vector<std::size_t>{4}));
}

TEST(PeakDetectorTest, KeepsBothPeaksJustBeyondTheRadius)
{
    static constexpr std::size_t kNumBins = 9;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{0, 0, 3, 1, 1, 4, 0, 0, 0};

    EXPECT_EQ((detect<kNumBins, kPeakRadius>(magnitudes)), (std::vector<std::size_t>{2, 5}));
}

TEST(PeakDetectorTest, FindsNoPeakInSilence)
{
    static constexpr std::size_t kNumBins = 8;
    static constexpr std::size_t kPeakRadius = 2;
    const std::array<double, kNumBins> magnitudes{};

    EXPECT_TRUE((detect<kNumBins, kPeakRadius>(magnitudes)).empty());
}

TEST(PeakDetectorTest, HoldsTheMaximumNumberOfPeaks)
{
    // Every second bin is a peak for a radius of one, which is the densest possible spacing.
    static constexpr std::size_t kNumBins = 7;
    static constexpr std::size_t kPeakRadius = 1;
    const std::array<double, kNumBins> magnitudes{1, 0, 1, 0, 1, 0, 1};

    const auto peaks = detect<kNumBins, kPeakRadius>(magnitudes);

    EXPECT_EQ(peaks, (std::vector<std::size_t>{0, 2, 4, 6}));
    EXPECT_EQ(peaks.size(), (Detector<kNumBins, kPeakRadius>::kMaxNumPeaks));
}

TEST(PeakDetectorTest, ForgetsThePeaksOfThePreviousFrame)
{
    static constexpr std::size_t kNumBins = 5;
    static constexpr std::size_t kPeakRadius = 1;
    Detector<kNumBins, kPeakRadius> detector;
    const std::array<double, kNumBins> first{1, 0, 1, 0, 1};
    const std::array<double, kNumBins> second{0, 0, 1, 0, 0};

    detector(std::span<const double, kNumBins>(first));
    const auto peaks = detector(std::span<const double, kNumBins>(second));

    EXPECT_EQ((std::vector<std::size_t>{peaks.begin(), peaks.end()}), (std::vector<std::size_t>{2}));
}

} // namespace jb::testing
