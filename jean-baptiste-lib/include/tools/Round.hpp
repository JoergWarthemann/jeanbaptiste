#ifndef JB_TOOLS_ROUND_HPP_
#define JB_TOOLS_ROUND_HPP_

#include "Abs.hpp"
#include "Floor.hpp"

namespace jb::tools {

template <typename T = double>
constexpr std::decay_t<T> round(const T& value)
{
    auto temp = floor<T>(abs<T>(value) + 0.5);
    return (T{} < value) ? temp : -temp;
}

} // namespace jb::tools

#endif // JB_TOOLS_ROUND_HPP_
