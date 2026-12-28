#ifndef JB_WINDOWS_SELECTEDWINDOW_HPP_
#define JB_WINDOWS_SELECTEDWINDOW_HPP_

#include "Options.hpp"
#include "windows/BartlettWindow.hpp"
#include "windows/BlackmanHarrisWindow.hpp"
#include "windows/BlackmanWindow.hpp"
#include "windows/CosineWindow.hpp"
#include "windows/FlatTopWindow.hpp"
#include "windows/HammingWindow.hpp"
#include "windows/NoWindow.hpp"
#include "windows/VonHannWindow.hpp"
#include "windows/WelchWindow.hpp"

namespace jb::windows {

/**
 * Selects the window class of a window option, e.g. options::Window_Cosine -> CosineWindow.
 * Options without a window class of their own, like options::Window_None, select NoWindow.
 */
template <typename Option, typename SampleCnt, typename Complex>
struct WindowSelector {
    using Type = NoWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_Bartlett, SampleCnt, Complex> {
    using Type = BartlettWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_Blackman, SampleCnt, Complex> {
    using Type = BlackmanWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_BlackmanHarris, SampleCnt, Complex> {
    using Type = BlackmanHarrisWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_Cosine, SampleCnt, Complex> {
    using Type = CosineWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_FlatTop, SampleCnt, Complex> {
    using Type = FlatTopWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_Hamming, SampleCnt, Complex> {
    using Type = HammingWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_vonHann, SampleCnt, Complex> {
    using Type = VonHannWindow<SampleCnt, Complex>;
};

template <typename SampleCnt, typename Complex>
struct WindowSelector<options::Window_Welch, SampleCnt, Complex> {
    using Type = WelchWindow<SampleCnt, Complex>;
};

/**
 * The window class of a window option for SampleCnt samples of type Complex.
 */
template <typename Option, typename SampleCnt, typename Complex>
using SelectedWindow = typename WindowSelector<Option, SampleCnt, Complex>::Type;

} // namespace jb::windows

#endif // JB_WINDOWS_SELECTEDWINDOW_HPP_
