#ifndef JB_SPECTRUM_PEAKLOCKER_HPP_
#define JB_SPECTRUM_PEAKLOCKER_HPP_

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <span>

#include "core/CoreConcepts.hpp"
#include "spectrum/PhaseAdvanceEstimator.hpp"
#include "tools/Round.hpp"
#include "tools/SineCosine.hpp"

namespace jb::spectrum {

/**
 * Example: ratio = 2, peaks at bins 3 and 8
 *     Every peak owns the bins up to the middle to its neighbouring peaks (its region):
 *
 *     input:     [ 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | ... ]
 *                ╰───── region of 3 ─────╯╰──── region of 8 ────...
 *                              ▲                   ▲
 *                            peak 3              peak 8
 *
 *     Peak 3 moves to round(3 * 2) = 6, so its whole region moves by +3 bins.
 *     Peak 8 moves to round(8 * 2) = 16, so its whole region moves by +8 bins.
 *     Where two regions land on the same output bin, the stronger bin wins, but a peak always wins.
 */

/**
 * Shifts the frequencies of a frame by moving every spectral peak together with its region (identity phase locking
 * after Laroche and Dolson).
 *
 * Only the phase of a peak is accumulated from frame to frame: it advances from the previous output phase at the
 * target bin by its true frequency scaled with the ratio. The other bins of the region keep their phase relation to
 * the peak, which keeps the shape of a sinusoid's main lobe intact and avoids the "phasiness" of a plain phase
 * vocoder.
 *
 * Output bins which receive nothing have no magnitude, but their phase keeps advancing at the bin's centre
 * frequency, so a peak arriving there later starts from a consistent phase. Content moved above Nyquist is
 * discarded.
 *
 * The instance holds the output phases of exactly one stream and has to see every frame of it in order. Nothing
 * allocates.
 *
 * \tparam SampleCnt ... The number of samples of a frame, as std::integral_constant.
 * \tparam HopSize ... The number of samples which the frames advance by, as std::integral_constant.
 * \tparam Complex ... The complex data type of the bins.
 */
template <typename SampleCnt, typename HopSize, typename Complex>
    requires core::IntegralConstant<SampleCnt> &&
    core::IntegralConstant<HopSize> &&
    core::ComplexLike<Complex>
class PeakLocker {
public:
    using Value = typename Complex::value_type;
    using Estimator = PhaseAdvanceEstimator<SampleCnt, HopSize, Value>;
    static constexpr std::size_t kNumBins = Estimator::kNumBins;

    /**
     * Shifts a frame by the given ratio and writes it to bins.
     * \param[in] magnitudes ... The magnitudes of all bins of the input frame.
     * \param[in] phases ... The phases of all bins of the input frame.
     * \param[in] trueFrequencies ... The true frequency of every bin of the input frame, in bins.
     * \param[in] peaks ... The bin indices of the peaks of the input frame, in ascending order.
     * \param[in] ratio ... The frequency ratio, above 1 shifts up and below 1 shifts down. Must be positive.
     * \param[out] bins ... Receives the shifted frame (DC ... Nyquist).
     */
    void operator()(
        std::span<const Value, kNumBins> magnitudes,
        std::span<const Value, kNumBins> phases,
        std::span<const Value, kNumBins> trueFrequencies,
        std::span<const std::size_t> peaks,
        double ratio,
        std::span<Complex, kNumBins> bins) noexcept
    {
        assert(ratio > 0.0);
        const auto scale = static_cast<Value>(ratio);

        // Bins without content keep advancing at their own centre frequency.
        mOutMagnitudes.fill(Value{});
        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            mOutPhases[bin] = tools::internal::reduceRange(
                mSynthesisPhases[bin] + Estimator::kPhasePerHop * static_cast<Value>(bin));
        }

        for (std::size_t idx = 0; idx < peaks.size(); ++idx) {
            const std::size_t peak = peaks[idx];
            const Value target = tools::round(static_cast<Value>(peak) * scale);
            // The peaks ascend, so all further peaks would land above Nyquist as well.
            if (target >= static_cast<Value>(kNumBins)) {
                break;
            }

            const auto targetPeak = static_cast<std::size_t>(target);
            const std::size_t regionBegin = (idx == 0) ? 0 : ((peaks[idx - 1] + peak) / 2 + 1);
            const std::size_t regionEnd = (idx + 1 == peaks.size()) ? kNumBins - 1 : (peak + peaks[idx + 1]) / 2;

            const Value peakPhase = tools::internal::reduceRange(
                mSynthesisPhases[targetPeak] + Estimator::kPhasePerHop * trueFrequencies[peak] * scale);

            for (std::size_t bin = regionBegin; bin <= regionEnd; ++bin) {
                // Every bin moves by the same whole-bin offset as the peak. Comparing before subtracting keeps the
                // unsigned arithmetic from wrapping around for bins which would land below DC.
                if (bin + targetPeak < peak) {
                    continue;
                }

                const std::size_t out = bin + targetPeak - peak;
                if (out >= kNumBins) {
                    continue;
                }

                if (bin == peak || magnitudes[bin] > mOutMagnitudes[out]) {
                    mOutMagnitudes[out] = magnitudes[bin];
                    mOutPhases[out] = tools::internal::reduceRange(peakPhase + phases[bin] - phases[peak]);
                }
            }
        }

        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            mSynthesisPhases[bin] = mOutPhases[bin];
            bins[bin] = Complex(
                mOutMagnitudes[bin] * std::cos(mOutPhases[bin]),
                mOutMagnitudes[bin] * std::sin(mOutPhases[bin]));
        }

        // The inverse transform ignores the imaginary parts of DC and Nyquist.
        bins.front().imag(Value{});
        bins.back().imag(Value{});
    }

    /**
     * Takes the phases of an unprocessed frame as the output phases, so shifting can resume without a glitch.
     * \param[in] phases ... The phases of all bins.
     */
    void sync(std::span<const Value, kNumBins> phases) noexcept
    {
        std::ranges::copy(phases, mSynthesisPhases.begin());
    }

    /**
     * Forgets the output phases, so the next frame starts a new stream.
     */
    void reset() noexcept
    {
        mSynthesisPhases.fill(Value{});
    }

private:
    std::array<Value, kNumBins> mSynthesisPhases{}; // the accumulated output phase of every bin

    // Scratch buffers of one frame.
    std::array<Value, kNumBins> mOutMagnitudes{};
    std::array<Value, kNumBins> mOutPhases{};
};

} // namespace jb::spectrum

#endif // JB_SPECTRUM_PEAKLOCKER_HPP_
