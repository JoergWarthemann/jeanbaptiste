#ifndef JB_WINDOWS_NOWINDOW_HPP_
#define JB_WINDOWS_NOWINDOW_HPP_

#include <array>
#include <span>

#include "core/CoreConcepts.hpp"
#include "tools/SubTask.hpp"

namespace jb::windows {

/**
 * Creates an empty window (rectangular) for a specified sample count.
 * \param SampleCnt ... The count of samples to be processed in this recursion level (stage)
 * \param Complex ... The complex type.
 */
template <typename SampleCnt, typename Complex>
    requires core::IntegralConstant<SampleCnt> &&
    core::ComplexLike<Complex>
class NoWindow
    : public tools::SubTask<NoWindow<SampleCnt, Complex>, Complex> {
public:
    void operator()(std::span<Complex, SampleCnt::value> data) const
    {}

    /**
     * Gets the window samples w(0) ... w(SampleCnt - 1), which are all one.
     */
    static constexpr std::span<const typename Complex::value_type, SampleCnt::value> samples() noexcept
    {
        return kWindowSamples;
    }

private:
    static constexpr auto kWindowSamples = [] {
        std::array<typename Complex::value_type, SampleCnt::value> ones{};
        ones.fill(1);
        return ones;
    }();
};

} // namespace jb::windows

#endif // JB_WINDOWS_NOWINDOW_HPP_