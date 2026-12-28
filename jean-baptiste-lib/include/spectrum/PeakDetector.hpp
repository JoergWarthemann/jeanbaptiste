#ifndef JB_SPECTRUM_PEAKDETECTOR_HPP_
#define JB_SPECTRUM_PEAKDETECTOR_HPP_

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <span>

#include "core/CoreConcepts.hpp"

namespace jb::spectrum {

/**
 * Finds the peaks of a magnitude spectrum, i.e. the bins which are stronger than every other bin within PeakRadius.
 *
 * Example: PeakRadius = 2
 *     magnitudes:  [ 0 | 1 | 5 | 2 | 1 | 3 | 3 | 0 | 4 ]
 *     peaks:               ▲                           ▲
 *                          2                           8
 *     Bins 5 and 6 form a plateau, so neither is stronger than the other and neither is a peak.
 *     Bin 8 is a peak although it is at the border, only the existing bins are compared.
 *
 * Bins with a magnitude of zero are never peaks. Two peaks are always more than PeakRadius bins apart, which
 * bounds the number of peaks to kMaxNumPeaks. The peaks are kept in an internal buffer, so nothing allocates.
 *
 * \tparam NumBins ... The number of bins of the spectrum, as std::integral_constant.
 * \tparam PeakRadius ... The distance within which a peak has to be the strongest bin, as std::integral_constant.
 * \tparam Value ... The floating point type of the magnitudes.
 */
template <typename NumBins, typename PeakRadius, typename Value>
    requires core::IntegralConstant<NumBins> &&
    core::IntegralConstant<PeakRadius> &&
    std::floating_point<Value> &&
    (NumBins::value > 0) &&
    (PeakRadius::value > 0)
class PeakDetector {
public:
    static constexpr std::size_t kNumBins = NumBins::value;
    static constexpr std::size_t kPeakRadius = PeakRadius::value;
    static constexpr std::size_t kMaxNumPeaks = (kNumBins + kPeakRadius) / (kPeakRadius + 1);

    /**
     * Finds the peaks in the magnitudes of a frame.
     * \param[in] magnitudes ... The magnitudes of all bins.
     * \return The ascending bin indices of the peaks. The span is valid until the next call.
     */
    std::span<const std::size_t> operator()(std::span<const Value, kNumBins> magnitudes) noexcept
    {
        std::size_t numPeaks = 0;
        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            const std::size_t first = bin >= kPeakRadius ? bin - kPeakRadius : 0;
            const std::size_t last = std::min(bin + kPeakRadius, kNumBins - 1);
            bool isPeak = magnitudes[bin] > Value{};

            // Checks whether the current bin is stronger than all other bins within the peak radius.
            for (std::size_t other = first; isPeak && other <= last; ++other) {
                isPeak = other == bin || magnitudes[bin] > magnitudes[other];
            }

            if (isPeak) {
                mPeaks[numPeaks++] = bin;
            }
        }

        return {mPeaks.data(), numPeaks};
    }

private:
    std::array<std::size_t, kMaxNumPeaks> mPeaks{};
};

} // namespace jb::spectrum

#endif // JB_SPECTRUM_PEAKDETECTOR_HPP_
