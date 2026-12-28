#ifndef JB_SPECTRUM_PHASEADVANCEESTIMATOR_HPP_
#define JB_SPECTRUM_PHASEADVANCEESTIMATOR_HPP_

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <numbers>
#include <span>

#include "core/CoreConcepts.hpp"
#include "tools/SineCosine.hpp"

namespace jb::spectrum {

/**
 * Estimates the true frequency of every bin from the phase advance since the previous frame of the same stream.
 *
 * A sinusoid exactly at the centre of bin k advances by k * kPhasePerHop per hop. The deviation from that advance,
 * wrapped to [-pi, pi], gives the offset of the true frequency from the bin centre:
 *
 *     deviation      = wrap(phase - previousPhase - k * kPhasePerHop)
 *     trueFrequency  = k + deviation / kPhasePerHop    (in bins)
 *
 * The forward transform of jean-baptiste-lib uses the conjugate of the usual convention, so the phase of a
 * stationary sinusoid decreases from frame to frame and kPhasePerHop is negative.
 *
 * The estimate is unambiguous for sinusoids less than kSampleCnt / (2 * kHopSize) bins away from the bin centre,
 * e.g. 2 bins at 75 % overlap. Without a previous frame every bin reports its centre.
 *
 * The instance holds the phases of exactly one stream and has to see every frame of it in order. Nothing allocates.
 *
 * \tparam SampleCnt ... The number of samples of a frame, as std::integral_constant.
 * \tparam HopSize ... The number of samples which the frames advance by, as std::integral_constant.
 * \tparam Value ... The floating point type of the phases.
 */
template <typename SampleCnt, typename HopSize, typename Value>
    requires core::IntegralConstant<SampleCnt> &&
    core::IntegralConstant<HopSize> &&
    std::floating_point<Value> &&
    (SampleCnt::value >= 2) && (SampleCnt::value % 2 == 0) &&
    (HopSize::value > 0) && (HopSize::value <= SampleCnt::value)
class PhaseAdvanceEstimator {
public:
    static constexpr std::size_t kSampleCnt = SampleCnt::value;
    static constexpr std::size_t kHopSize = HopSize::value;

    // The non-redundant half of the spectrum (DC ... Nyquist).
    static constexpr std::size_t kNumBins = kSampleCnt / 2 + 1;

    // The phase change per hop of a sinusoid exactly at the centre of bin 1.
    static constexpr Value kPhasePerHop =
        -2 * std::numbers::pi_v<Value> * static_cast<Value>(kHopSize) / static_cast<Value>(kSampleCnt);

    static constexpr Value kBinsPerRadian = 1 / kPhasePerHop;

    /**
     * Estimates the true frequencies of a frame and keeps its phases for the next frame.
     * \param[in] phases ... The phases of all bins.
     * \param[out] trueFrequencies ... Receives the true frequency of every bin, in bins.
     */
    void operator()(std::span<const Value, kNumBins> phases, std::span<Value, kNumBins> trueFrequencies) noexcept
    {
        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            const Value deviation =
                mHasHistory ? tools::internal::reduceRange(phases[bin] - mPreviousPhases[bin] - kBinPhaseAdvance[bin]) : Value{};
            trueFrequencies[bin] = static_cast<Value>(bin) + deviation * kBinsPerRadian;
        }

        sync(phases);
    }

    /**
     * Keeps the phases of a frame for the next frame without estimating, e.g. for frames which aren't processed.
     * \param[in] phases ... The phases of all bins.
     */
    void sync(std::span<const Value, kNumBins> phases) noexcept
    {
        std::ranges::copy(phases, mPreviousPhases.begin());
        mHasHistory = true;
    }

    /**
     * Forgets the previous frame, so the next frame starts a new stream.
     */
    void reset() noexcept
    {
        mPreviousPhases.fill(Value{});
        mHasHistory = false;
    }

private:
    // Stores how far the phase of a sinusoid sitting exactly at the centre of that bin moves (advances) in one hop,
    // wrapped to [-pi, pi].
    static constexpr std::array<Value, kNumBins> kBinPhaseAdvance = [] {
        std::array<Value, kNumBins> advance{};

        for (std::size_t bin = 0; bin < kNumBins; ++bin) {
            // Whole turns of 2π keep the phase unchanged, so we only need the remainder of the bin's phase advance
            // within one sample period.
            const std::size_t remainder = (bin * kHopSize) % kSampleCnt;
            // The remainder represents the phase advance in the range [0, 2π).
            // We need to map it to the range [-pi, pi] which is done by checking if the remainder is greater than half the sample count.
            advance[bin] = remainder > kSampleCnt / 2
                ? 2 * std::numbers::pi_v<Value> * static_cast<Value>(kSampleCnt - remainder) / static_cast<Value>(kSampleCnt)
                : -2 * std::numbers::pi_v<Value> * static_cast<Value>(remainder) / static_cast<Value>(kSampleCnt);
        }

        return advance;
    }();

    std::array<Value, kNumBins> mPreviousPhases{};
    bool mHasHistory{false};
};

} // namespace jb::spectrum

#endif // JB_SPECTRUM_PHASEADVANCEESTIMATOR_HPP_
