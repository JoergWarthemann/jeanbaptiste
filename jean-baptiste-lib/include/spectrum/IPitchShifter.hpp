#ifndef JB_SPECTRUM_IPITCHSHIFTER_HPP_
#define JB_SPECTRUM_IPITCHSHIFTER_HPP_

#include <cstddef>
#include <span>

namespace jb::spectrum {

template <typename SampleCnt, typename Complex>
class IPitchShifter {
public:
    static constexpr std::size_t kNumBins = SampleCnt::value / 2 + 1;

    virtual ~IPitchShifter() = default;

    /**
     * Forgets the phase history, so the next frame starts a new stream.
     */
    virtual void reset() noexcept = 0;

    /**
     * Shifts all frequencies of a frame by the given ratio, in place.
     * Content shifted above Nyquist is discarded, bins which receive nothing become zero.
     *
     * \param bins The non-redundant half of the spectrum (DC ... Nyquist).
     * \param ratio The frequency ratio, above 1 shifts up and below 1 shifts down.
     */
    virtual void process(std::span<Complex, kNumBins> bins, double ratio) noexcept = 0;

    /**
     * Leaves the frame untouched, but keeps the phase state in sync with it.
     * Call this for frames which aren't shifted, so that shifting can resume without a glitch.
     *
     * \param bins The non-redundant half of the spectrum (DC ... Nyquist).
     */
    virtual void passThrough(std::span<const Complex, kNumBins> bins) noexcept = 0;
};

} // namespace jb::spectrum

#endif // JB_SPECTRUM_IPITCHSHIFTER_HPP_
