/*
 * requirements.hpp
 *
 *  Created on: Dec 3, 2026
 *      Author: connor
 */

#ifndef GENERAL_CC_INCLUDE_GENERAL_CC_REQUIREMENTS_HPP_
#define GENERAL_CC_INCLUDE_GENERAL_CC_REQUIREMENTS_HPP_

#include <concepts>
#include <memory>
#include <type_traits>
#include <utility>

namespace psi::general_cc::detail {

template <typename T>
concept BooleanTestableImpl = std::convertible_to<T, bool>;

template <typename T>
concept BooleanTestable = BooleanTestableImpl<T> && requires(T&& t) {
    { !std::forward<T>(t) } -> BooleanTestableImpl;
};

template <typename T>
concept NullablePointer = std::equality_comparable<T> && std::is_default_constructible_v<T> &&
                          std::is_copy_constructible_v<T> && std::is_copy_assignable_v<T> && std::is_swappable_v<T> &&
                          std::is_destructible_v<T> && requires(std::nullptr_t np, T p, T q) {
                              T(np);
                              { p = np } -> std::same_as<T&>;

                              { p != q } -> BooleanTestable;
                              { p == np } -> BooleanTestable;
                              { np == p } -> BooleanTestable;
                              { p != np } -> BooleanTestable;
                              { np != p } -> BooleanTestable;
                          };

template <typename Alloc>
struct IsAllocator {
    constexpr static bool value = false;
};

template <typename Alloc>
    requires requires { typename Alloc::value_type; }
struct IsAllocator<Alloc> {
    using traits = std::allocator_traits<Alloc>;
    using pointer = typename traits::pointer;
    using const_pointer = typename traits::const_pointer;
    using void_pointer = typename traits::void_pointer;
    using const_void_pointer = typename traits::const_void_pointer;
    using T = typename Alloc::value_type;
    using reference = decltype(*std::declval<pointer>());
    using size_type = typename traits::size_type;
    using difference_type = typename traits::difference_type;

    constexpr static bool value =
        NullablePointer<pointer> && std::random_access_iterator<pointer> && std::contiguous_iterator<pointer> &&
        NullablePointer<const_pointer> && std::random_access_iterator<const_pointer> &&
        std::contiguous_iterator<const_pointer> && std::convertible_to<pointer, const_pointer> &&
        NullablePointer<void_pointer> && std::convertible_to<pointer, void_pointer> &&
        NullablePointer<const_void_pointer> && std::convertible_to<pointer, const_void_pointer> &&
        std::convertible_to<const_pointer, const_void_pointer> &&
        std::convertible_to<void_pointer, const_void_pointer> && std::unsigned_integral<size_type> &&
        std::signed_integral<difference_type> && std::same_as<typename traits::template rebind_alloc<T>, Alloc> &&
        requires(Alloc a, Alloc a2, Alloc&& ra, pointer p, const_pointer cp, void_pointer vp, const_void_pointer cvp,
                 int* xp, reference r, size_type n) {
            { *p } -> std::same_as<T&>;
            { *cp } -> std::same_as<const T&>;
            { static_cast<pointer>(vp) } -> std::same_as<pointer>;
            { static_cast<const_pointer>(cvp) } -> std::same_as<const_pointer>;
            { a.allocate(n) } -> std::same_as<pointer>;
            a.deallocate(p, n);
            { a == a2 } -> std::same_as<bool>;
            { a != a2 } -> std::same_as<bool>;
            Alloc(a);
            Alloc(ra);
        };
};

template <typename Alloc>
constexpr inline bool IsAllocatorV = IsAllocator<Alloc>::value;

template <typename Alloc>
concept Allocator = IsAllocatorV<Alloc>;

}  // namespace psi::general_cc::detail

#endif /* GENERAL_CC_INCLUDE_GENERAL_CC_REQUIREMENTS_HPP_ */
