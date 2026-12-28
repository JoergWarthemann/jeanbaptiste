#ifndef JB_TOOLS_FLOOR_HPP_
#define JB_TOOLS_FLOOR_HPP_

#include <cstdint>
#include <type_traits>
namespace jb::tools {

template <typename T = double>
constexpr std::decay_t<T> floor(const T& value)
{
    return (static_cast<float>(static_cast<int32_t>(value)) == value)
        ? value
        : static_cast<std::decay_t<T>>(static_cast<int32_t>(value) - ((T{} < value) ? T{} : 1));
}

} // namespace jb::tools

#endif // JB_TOOLS_FLOOR_HPP_
