#ifndef JB_WINDOWS_WINDOWGAINS_HPP_
#define JB_WINDOWS_WINDOWGAINS_HPP_

#include <array>
#include <cstddef>
#include <stdexcept>

#include "core/CoreConcepts.hpp"

namespace jb::windows {

/**
 * Sums the samples of a window, i.e. sum(w(n)).
 *
 * A sinusoid of amplitude A at the centre of bin k reads A / 2 * sum(w(n)) at bin k of the windowed transform, so
 * 2 / sum(w(n)) scales the magnitudes so that a full-scale sinusoid reads 1.0.
 *
 * \tparam Window ... The window class, e.g. SelectedWindow<options::Window_Cosine, SampleCnt, Complex>.
 */
template <typename Window>
consteval auto coherentSum()
{
    typename decltype(Window::samples())::value_type sum{};
    for (const auto sample : Window::samples()) {
        sum += sample;
    }

    return sum;
}

/**
 * Calculates the gains which undo the window of an STFT whose analysis and synthesis apply the same window w, for
 * frames which advance by HopSize samples and are overlap-added (tools::OverlapAdd).
 *
 * Example: SampleCnt = 8, HopSize = 2
 *     Output sample j of a hop is the sum of the frames which overlap there. Each frame was windowed twice, so it
 *     contributes w² at its position j, j + 2, j + 4 or j + 6:
 *
 *         S(0) = w²(0) + w²(2) + w²(4) + w²(6)
 *         S(1) = w²(1) + w²(3) + w²(5) + w²(7)
 *
 *     gain[j] = 1 / S(j) restores the input. For windows whose S(j) is constant at the chosen overlap, e.g. the sine
 *     window at 50 % or 75 % overlap, all gains are equal.
 *
 * Multiplying the j-th output sample of every hop by gain[j] reconstructs the input exactly as long as the spectra
 * aren't changed. Fails to compile if a sum is zero, as the window can't be undone at that position then.
 *
 * \tparam Window ... The window class, e.g. SelectedWindow<options::Window_Cosine, SampleCnt, Complex>.
 * \tparam HopSize ... The number of samples which the frames advance by, as std::integral_constant.
 * \return The gain of every position within a hop.
 */
template <typename Window, typename HopSize>
    requires core::IntegralConstant<HopSize> && (HopSize::value > 0)
consteval auto overlapAddGains()
{
    using Value = typename decltype(Window::samples())::value_type;
    constexpr std::size_t kSampleCnt = decltype(Window::samples())::extent;
    static_assert(HopSize::value <= kSampleCnt, "The hop must not be longer than the window.");

    std::array<Value, HopSize::value> gains{};
    for (std::size_t position = 0; position < HopSize::value; ++position) {
        Value sum{};
        for (std::size_t sample = position; sample < kSampleCnt; sample += HopSize::value) {
            sum += Window::samples()[sample] * Window::samples()[sample];
        }

        if (sum <= Value{}) {
            throw std::logic_error("The overlapping windows sum to zero, so the window can't be undone.");
        }
        gains[position] = 1 / sum;
    }

    return gains;
}

} // namespace jb::windows

#endif // JB_WINDOWS_WINDOWGAINS_HPP_
