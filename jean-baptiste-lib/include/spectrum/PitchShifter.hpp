#ifndef JB_SPECTRUM_PITCHSHIFTER_HPP_
#define JB_SPECTRUM_PITCHSHIFTER_HPP_

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>

#include "core/CoreConcepts.hpp"
#include "spectrum/IPitchShifter.hpp"
#include "spectrum/PeakDetector.hpp"
#include "spectrum/PeakLocker.hpp"
#include "spectrum/PhaseAdvanceEstimator.hpp"

namespace jb::spectrum {

/**
 * Phase vocoder pitch shifter working on the spectra of consecutive STFT frames of one channel.
 *
 * Every frame passes through three stages:
 *
 *     bins ──► magnitudes, phases
 *                  │         │
 *                  │         ▼
 *                  │   PhaseAdvanceEstimator ──► true frequencies
 *                  ▼                                  │
 *            PeakDetector ──► peaks                   │
 *                  │                                  │
 *                  └──────────► PeakLocker ◄──────────┘
 *                                   │
 *                                   ▼
 *                                 bins
 *
 * The true frequency of every bin is estimated from the phase advance since the previous frame. The spectral peaks
 * are moved to the bins at their shifted frequencies, each together with the bins around it, and the phase of every
 * peak is rebuilt by accumulating its shifted frequency while the surrounding bins keep their phase relation to it
 * (identity phase locking after Laroche and Dolson). This keeps the phases of consecutive frames consistent, so the
 * overlap-add of the synthesis doesn't smear.
 *
 * The instance holds the phase state of exactly one channel and has to see every frame of that channel in order.
 * Nothing allocates or locks, so all methods may run on the audio thread.
 *
 * \tparam SampleCnt ... The number of samples of a frame, as std::integral_constant.
 * \tparam HopSize ... The number of samples which the frames advance by, as std::integral_constant. The frames have
 *                     to overlap by at least 75 %, otherwise the true frequencies are ambiguous.
 * \tparam Complex ... The complex data type of the bins.
 * \tparam PeakRadius ... The distance within which a peak has to be the strongest bin, as std::integral_constant.
 */
template <typename SampleCnt, typename HopSize, typename Complex,
    typename PeakRadius = std::integral_constant<std::size_t, 2>>
    requires core::IntegralConstant<SampleCnt> &&
    core::IntegralConstant<HopSize> &&
    core::ComplexLike<Complex> &&
    core::IntegralConstant<PeakRadius> &&
    (HopSize::value > 0) &&
    (4 * HopSize::value <= SampleCnt::value)
class PitchShifter final : public IPitchShifter<SampleCnt, Complex> {
public:
    using Value = typename Complex::value_type;
    using Estimator = PhaseAdvanceEstimator<SampleCnt, HopSize, Value>;
    using Detector = PeakDetector<std::integral_constant<std::size_t, Estimator::kNumBins>, PeakRadius, Value>;
    using Locker = PeakLocker<SampleCnt, HopSize, Complex>;

    static constexpr std::size_t kNumBins = IPitchShifter<SampleCnt, Complex>::kNumBins;
    static_assert(kNumBins == Estimator::kNumBins && kNumBins == Locker::kNumBins);

    /**
     * Forgets the phase history, so the next frame starts a new stream.
     */
    void reset() noexcept override
    {
        mEstimator.reset();
        mLocker.reset();
    }

    /**
     * Shifts all frequencies of a frame by the given ratio, in place.
     * Content shifted above Nyquist is discarded, bins which receive nothing become zero.
     *
     * \param bins The non-redundant half of the spectrum (DC ... Nyquist).
     * \param ratio The frequency ratio, above 1 shifts up and below 1 shifts down. Must be positive.
     */
    void process(std::span<Complex, kNumBins> bins, double ratio) noexcept override
    {
        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            mMagnitudes[bin] = std::hypot(bins[bin].real(), bins[bin].imag());
            mPhases[bin] = std::atan2(bins[bin].imag(), bins[bin].real());
        }

        mEstimator(mPhases, mTrueFrequencies);
        const auto peaks = mDetector(mMagnitudes);
        mLocker(mMagnitudes, mPhases, mTrueFrequencies, peaks, ratio, bins);
    }

    /**
     * Leaves the frame untouched, but keeps the phase state in sync with it.
     * Call this for frames which aren't shifted, so that shifting can resume without a glitch.
     *
     * \param bins The non-redundant half of the spectrum (DC ... Nyquist).
     */
    void passThrough(std::span<const Complex, kNumBins> bins) noexcept override
    {
        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            mPhases[bin] = std::atan2(bins[bin].imag(), bins[bin].real());
        }

        mEstimator.sync(mPhases);
        mLocker.sync(mPhases);
    }

private:
    Estimator mEstimator;
    Detector mDetector;
    Locker mLocker;

    // Scratch buffers of one frame.
    std::array<Value, kNumBins> mMagnitudes{};
    std::array<Value, kNumBins> mPhases{};
    std::array<Value, kNumBins> mTrueFrequencies{}; // in bins
};

} // namespace jb::spectrum

#endif // JB_SPECTRUM_PITCHSHIFTER_HPP_
