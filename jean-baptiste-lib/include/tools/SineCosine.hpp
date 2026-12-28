#ifndef JB_BASIC_SINECOSINE_HPP_
#define JB_BASIC_SINECOSINE_HPP_

#include <boost/math/constants/constants.hpp>
#include <cstdint>
#include <type_traits>

#include "Round.hpp"

/**
 * std::decay returns the underlying type by removing reference and const.
 * Use the shorthand std::decay_t<const X&> instead of std::decay<const X&>::type.
 * e.g.: std::decay_t<const X&>    returns X
 *       std::decay_t<const X>     returns X
 *       std::decay_t<X&>          returns X
 */

namespace constants = boost::math::constants;

namespace jb::tools {
namespace internal {

/**
 * Recursively calculates a single term of a Horner schematized power series for sin/cos.
 * Causes the recursive calculation of previous terms until (seriesStart >= seriesEnd) - thats where the break
 * condition in the constexpr recursion matches.
 * \param[in] seriesStart ... Calculate series with terms starting with seriesStart.
 * \param[in] seriesEnd ... Calculate series with terms until seriesEnd.
 * \param[in] x ... The value whose sin/cos is to be calculated.
 */
template <typename T = double>
constexpr std::decay_t<T> createHornerPolynomial(const std::size_t seriesStart, const std::size_t seriesEnd, const T x)
{
    return (seriesStart >= seriesEnd)
        ? 1.0
        : 1.0 - x * x / seriesStart / (seriesStart + 1) * createHornerPolynomial(seriesStart + 2, seriesEnd, x);
}

/**
 * Executes Cody-Waite range reduction on x to keep it within [-pi, pi].
 */
template <typename T = double>
constexpr std::decay_t<T> reduceRange(T x)
{
    // We reduce x into [-pi, pi], so c=2*pi and c=c1+c2. c1 has a good binary representation: the count of significant
    // digits generates little rounding error when consumed.
    constexpr auto c1{6.283203125L};
    constexpr auto c2{-1.7817820413523074713233440994232e-5L};
    // How many times is 2*pi in x? Rounding to the nearest multiple leaves the remainder within [-pi, pi].
    int32_t numPeriods = static_cast<int32_t>(tools::round(x * constants::one_div_two_pi<long double>()));

    // Return x within the reduced range.
    return (x - numPeriods * c1) - numPeriods * c2;
}
} // namespace internal

template <typename T = double>
constexpr std::decay_t<T> sine(const T x)
{
    static_assert(std::is_floating_point<T>::value, "Trying to generate sine using a non floating point type.");

    auto reducedX = internal::reduceRange<T>(x);

    // Sine starts with the 2nd element of the power series: x^1 = x.
    // The number of terms affects the precision of the calculated sin value.
    // It differs when dealing with 4 or 8 byte datatypes respecting rounding errors.
    return reducedX * internal::createHornerPolynomial<T>(2, (sizeof(T) > 4) ? 34 : 24, reducedX);
}

template <typename T = double>
constexpr std::decay_t<T> cosine(const T x)
{
    static_assert(std::is_floating_point<T>::value, "Trying to generate sine using a non floating point type.");

    auto reducedX = internal::reduceRange<T>(x);

    // Cosine starts with the 1st element of the power series : x^0 = 1.
    // The number of terms affects the precision of the calculated cos value.
    // It differs when dealing with 4 or 8 byte datatypes respecting rounding errors.
    return internal::createHornerPolynomial<T>(1, (sizeof(T) > 4) ? 33 : 23, reducedX);
}
} // namespace jb::tools

#endif // JB_BASIC_SINECOSINE_HPP_
