#include <cmath>

#include <gtest/gtest.h>

#include "tools/SineCosine.hpp"

namespace jb::testing {
class SinCosTest
    : public ::testing::Test {
public:
    SinCosTest(void) = default;
    ~SinCosTest(void) = default;
};

TEST_F(SinCosTest, SuccessfullyCalculatesSineFromMinus2PiToPlus2Pi)
{
    constexpr auto floatPrecision{0.00001};
    constexpr auto doublePrecision{0.000000000001};

    // Running sine computation in float range [-2pi ... 2pi].
    for (float x = -constants::two_pi<float>(); x <= constants::two_pi<float>(); x += 0.1) {
        EXPECT_NEAR(std::sin(x), tools::sine<float>(x), floatPrecision);
    }

    // Running sine computation in double range [-2pi ... 2pi].
    for (double x = -constants::two_pi<double>(); x <= constants::two_pi<double>(); x += 0.1) {
        EXPECT_NEAR(std::sin(x), tools::sine<double>(x), doublePrecision);
    }
}

TEST_F(SinCosTest, SuccessfullyCalculatesCosineFromMinus2PiToPlus2Pi)
{
    constexpr auto floatPrecision{0.0001};
    constexpr auto doublePrecision{0.00000000001};

    // Running cosine computation in float range [-2pi ... 2pi].
    for (float x = -constants::two_pi<float>(); x <= constants::two_pi<float>(); x += 0.1) {
        EXPECT_NEAR(std::cos(x), tools::cosine<float>(x), floatPrecision);
    }

    // Running cosine computation in double range [-2pi ... 2pi].
    for (double x = -constants::two_pi<double>(); x <= constants::two_pi<double>(); x += 0.1) {
        EXPECT_NEAR(std::cos(x), tools::cosine<double>(x), doublePrecision);
    }
}

TEST_F(SinCosTest, SuccessfullyReducesAnArgumentsRange)
{
    constexpr auto precision{0.000000001};

    // Check some specific values.
    ASSERT_NEAR(-2.566370614, tools::internal::reduceRange<double>(10), precision);
    ASSERT_NEAR(-0.265482457, tools::internal::reduceRange<double>(50), precision);
    ASSERT_NEAR(-0.530964915, tools::internal::reduceRange<double>(100), precision);
    ASSERT_NEAR(-2.654824574, tools::internal::reduceRange<double>(500), precision);
    ASSERT_NEAR(0.973536158, tools::internal::reduceRange<double>(1000), precision);
}

TEST_F(SinCosTest, ReducesIntoMinusPiToPlusPi)
{
    constexpr auto precision{0.000000001};

    for (double x = -100.0; x <= 100.0; x += 0.37) {
        const auto reduced = tools::internal::reduceRange<double>(x);
        EXPECT_LE(std::abs(reduced), constants::pi<double>() + precision) << "x " << x;
        EXPECT_NEAR(std::sin(reduced), std::sin(x), precision) << "x " << x;
    }
}

TEST_F(SinCosTest, ReducesLargeArgumentsPrecisely)
{
    constexpr auto precision{0.000000001};

    // About 160000 periods are subtracted here, so an inexact 2*pi would accumulate a visible error.
    for (const long double x : {1.0e5L, 1.0e6L, -1.0e6L}) {
        const auto expected = std::remainder(x, constants::two_pi<long double>());
        EXPECT_NEAR(static_cast<double>(expected), static_cast<double>(tools::internal::reduceRange<long double>(x)), precision)
            << "x " << static_cast<double>(x);
    }
}

TEST_F(SinCosTest, FailsWhenTryingToReduceAnOutOfScopeArgumentsRange)
{
    constexpr auto precision{0.000000001};
    constexpr auto expected{1.967870092};
    constexpr auto difference = std::abs(expected - tools::internal::reduceRange<double>(1001));

    ASSERT_GT(tools::internal::reduceRange<double>(difference), precision);
}

} // namespace jb::testing