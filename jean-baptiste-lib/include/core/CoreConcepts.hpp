#ifndef JB_CORE_CONCEPTS_HPP_
#define JB_CORE_CONCEPTS_HPP_

#include <concepts>
#include <type_traits>

namespace jb::core {

/**
 * A compile-time integer like std::integral_constant<int, 8>: an integral value_type and a constant ::value of it.
 */
template <typename T>
concept IntegralConstant =
    std::is_integral_v<typename T::value_type> &&
    requires { typename std::integral_constant<typename T::value_type, T::value>; };

/**
 * A complex number type like std::complex<double>: real and imaginary part of a floating point value_type, which
 * can be read, written and used in the arithmetic of the transforms.
 */
template <typename T>
concept ComplexLike =
    std::is_floating_point_v<typename T::value_type> &&
    std::constructible_from<T, typename T::value_type, typename T::value_type> &&
    requires(T mutableComplex, const T constComplex, typename T::value_type scalar) {
        { constComplex.real() } -> std::convertible_to<typename T::value_type>;
        { constComplex.imag() } -> std::convertible_to<typename T::value_type>;
        mutableComplex.real(scalar);
        mutableComplex.imag(scalar);
        { constComplex + constComplex } -> std::convertible_to<T>;
        { constComplex - constComplex } -> std::convertible_to<T>;
        { constComplex * constComplex } -> std::convertible_to<T>;
        { constComplex * scalar } -> std::convertible_to<T>;
    };

template <typename SampleCnt, typename DirectionFactor, typename Complex>
concept FftParameters = IntegralConstant<SampleCnt> &&
    IntegralConstant<DirectionFactor> &&
    ComplexLike<Complex>;

} // namespace jb::core

#endif // JB_CORE_CONCEPTS_HPP_
