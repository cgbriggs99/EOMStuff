/*
 * max_n_values.hpp
 *
 *  Created on: Dec 3, 2026
 *      Author: connor
 */

#ifndef GENERAL_CC_MAX_N_VALUES
#define GENERAL_CC_MAX_N_VALUES

#include <cstddef>
#include <vector>
#include <algorithm>
#include <general_cc/requirements.hpp>

namespace psi::general_cc {

namespace detail {

template <typename Compare, typename T>
constexpr inline bool IsComparator = requires(Compare compare, T val) {
    Compare();
    Compare(compare);

    { compare(val, val) } -> BooleanTestable;
};

template <typename Cont>
concept MaxValueContainer = requires(Cont cont, size_t n) {
    typename Cont::value_type;
    typename Cont::size_type;
    typename Cont::reference;
    typename Cont::const_reference;
    typename Cont::iterator;

    Cont();
    Cont(cont);
    Cont(std::move(cont));

    cont.resize(n);
    cont.begin();
    cont.end();
    cont.cbegin();
    cont.cend();
    cont.insert(std::declval<typename Cont::iterator>(), std::declval<typename Cont::value_type>());
    cont.pop_back();

    std::swap(cont, cont);
};

template <typename Compare, typename T>
concept Comparator = IsComparator<Compare, T>;

}  // namespace detail

template <typename T, typename Container = std::vector<T>,
          typename Compare = std::greater<typename Container::value_type>>
    requires requires {
        requires detail::MaxValueContainer<Container>;
        requires detail::Comparator<Compare, T>;
    }
class max_values {
   public:
    using container_type = Container;
    using value_compare = Compare;
    using value_type = typename Container::value_type;
    using size_type = typename Container::size_type;
    using reference = typename Container::reference;
    using const_reference = typename Container::const_reference;
    using iterator = typename Container::iterator;
    using const_iterator = typename Container::const_iterator;

    max_values(size_type max_size, const Compare& compare, const Container& container)
        : max_size_{max_size}, container_{container}, compare_{compare} {
        if constexpr (has_reserve) {
            container_.reserve(max_size + 1);
        }

        if (container.size() > 0) {
            // Sort goes least to greatest, but we want greatest to least.
            std::sort(container_.begin(), container_.end(),
                      [&](const_reference a, const_reference b) { return compare_(b, a); });
        }
    }

    max_values(size_t max_size, const Compare& compare, Container&& container)
        : max_size_{max_size}, container_{std::move(container)}, compare_{compare} {}

    max_values() : max_values(0, Compare(), Container()) {}

    max_values(size_t max_size) : max_values(max_size, Compare(), Container()) {}

    max_values(size_t max_size, const Compare& compare) : max_values(max_size, compare, Container()) {}

    explicit max_values(const Compare& compare) : max_values(0, compare, Container()) {}

    template <std::input_iterator InputIt>
    max_values(size_t max_size, InputIt first, InputIt last, const Compare& compare, const Container& container)
        : max_values(max_size, compare, container) {
        for (auto it = first; it != last; ++it) {
            push(*it);
        }
    }

    template <std::input_iterator InputIt>
    max_values(size_t max_size, InputIt first, InputIt last, const Compare& compare, Container&& container)
        : max_values(max_size, compare, std::move(container)) {
        for (auto it = first; it != last; ++it) {
            push(*it);
        }
    }

    template <std::input_iterator InputIt>
    max_values(size_t max_size, InputIt first, InputIt last)
        : max_values(max_size, first, last, Compare(), Container()) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(size_t max_size, const Compare& compare, const Container& container, const Alloc& alloc)
        : max_values(max_size, compare, Container(container, alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(size_t max_size, const Compare& compare, Container&& container, const Alloc& alloc)
        : max_values(max_size, compare, Container(std::move(container), alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(const Compare& compare, const Container& container, const Alloc& alloc)
        : max_values(0, compare, Container(container, alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(const Compare& compare, Container&& container, const Alloc& alloc)
        : max_values(0, compare, Container(std::move(container), alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(size_t max_size, const Compare& compare, const Alloc& alloc)
        : max_values(max_size, compare, Container(alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(const Compare& compare, const Alloc& alloc) : max_values(0, compare, Container(alloc)) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(const max_values& other, const Alloc& alloc)
        : max_values(other.max_size_, other.compare_, other.container_, alloc) {}

    template <typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(max_values&& other, const Alloc& alloc)
        : max_values(other.max_size_, other.compare_, std::move(other.container_), alloc) {}

    template <std::input_iterator InputIt, typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(size_t max_size, InputIt first, InputIt last, const Compare& compare, const Alloc& alloc)
        : max_values(max_size, first, last, compare, Container(alloc)) {}

    template <std::input_iterator InputIt, typename Alloc>
        requires(std::uses_allocator<Container, Alloc>::value)
    max_values(size_t max_size, InputIt first, InputIt last, const Alloc& alloc)
        : max_values(max_size, first, last, Compare(), Container(alloc)) {}

    constexpr const_reference top() const { return container_.front(); }

    constexpr const_reference bottom() const { return container_.back(); }

    constexpr bool empty() const { return container_.empty(); }

    constexpr size_type size() const { return container_.size(); }

    constexpr size_type max_size() const { return max_size_; }

    constexpr void set_max_size(size_type size) {
        if (size < max_size_) {
            container_.resize(size + 1);
        } else {
            if constexpr (has_reserve) {
                container_.reserve(size + 1);
            }
        }
        max_size_ = size;
    }

    void push(const value_type& value) {
        // Upper bound because of switched logic.
        auto position = std::upper_bound(container_.cbegin(), container_.cend(), value, compare_);

        container_.insert(position, value);

        if (container_.size() > max_size_) {
            container_.pop_back();
        }
    }

    void push(value_type&& value) {
        auto position = std::upper_bound(container_.cbegin(), container_.cend(), value, compare_);

        container_.insert(position, std::forward<value_type>(value));

        if (container_.size() > max_size_) {
            container_.pop_back();
        }
    }

    template <typename... Args>
    void emplace(Args&&... args) {
        value_type value{std::forward<Args>(args)...};
        auto position = std::upper_bound(container_.cbegin(), container_.cend(), value, compare_);

        container_.insert(position, std::forward<value_type>(value));

        if (container_.size() > max_size_) {
            container_.pop_back();
        }
    }

    void pop() {
        for (auto it = container_.begin(); std::next(it) != container_.end(); ++it) {
            std::swap(*it, *std::next(it));
        }
        container_.pop_back();
    }

    void swap(max_values& other) noexcept(std::is_nothrow_swappable_v<Container> &&
                                          std::is_nothrow_swappable_v<Compare>) {
        std::swap(container_, other.container_);
        std::swap(compare_, other.compare_);
        std::swap(max_size_, other.max_size_);
    }

    constexpr iterator begin() { return container_.begin(); }

    constexpr const_iterator begin() const { return container_.begin(); }

    constexpr const_iterator cbegin() const { return container_.cbegin(); }

    constexpr iterator end() { return container_.end(); }

    constexpr const_iterator end() const { return container_.end(); }

    constexpr const_iterator cend() const { return container_.cend(); }

   protected:
    constexpr static bool has_reserve = requires(Container cont, size_type value) { cont.reserve(value); };
    constexpr Container& container() & noexcept { return container_; }

    constexpr Container const& container() const& noexcept { return container_; }

    constexpr Container&& container() && noexcept { return std::move(container_); }

    constexpr Compare& compare() & noexcept { return compare_; }

    constexpr Compare const& compare() const& noexcept { return compare_; }

    constexpr Compare&& compare() && noexcept { return std::move(compare_); }

   private:
    Container container_;
    Compare compare_;
    size_type max_size_;
};

template <std::integral Size, class Compare, detail::MaxValueContainer Container>
    requires(detail::Comparator<Compare, typename Container::value_type>)
max_values(Size, Compare, Container) -> max_values<typename Container::value_type, Container, Compare>;

template <std::integral Size, std::input_iterator InputIt,
          class Compare = std::greater<typename std::iterator_traits<InputIt>::value_type>,
          detail::MaxValueContainer Container = std::vector<typename std::iterator_traits<InputIt>::value_type>>
    requires(detail::Comparator<Compare, typename Container::value_type>)
max_values(Size, InputIt, InputIt, Compare = Compare(), Container = Container())
    -> max_values<typename std::iterator_traits<InputIt>::value_type, Container, Compare>;

template <std::integral Size, class Compare, detail::MaxValueContainer Container, detail::Allocator Alloc>
    requires(detail::Comparator<Compare, typename Container::value_type>)
max_values(Size, Compare, Container, Alloc) -> max_values<typename Container::value_type, Container, Compare>;

template <std::integral Size, std::input_iterator InputIt, class Compare, detail::Allocator Alloc>
    requires(detail::Comparator<Compare, typename std::iterator_traits<InputIt>::value_type>)
max_values(Size, InputIt, InputIt, Compare, Alloc)
    -> max_values<typename std::iterator_traits<InputIt>::value_type,
                  std::vector<typename std::iterator_traits<InputIt>::value_type, Alloc>, Compare>;

template <std::integral Size, std::input_iterator InputIt, class Compare, detail::MaxValueContainer Container,
          detail::Allocator Alloc>
    requires(detail::Comparator<Compare, typename Container::value_type>)
max_values(Size, InputIt, InputIt, Compare, Container, Alloc)
    -> max_values<typename Container::value_type, Container, Compare>;
}  // namespace psi::general_cc

namespace std {
template <class T, class Container, class Compare>
void swap(psi::general_cc::max_values<T, Container, Compare>& lhs,
          psi::general_cc::max_values<T, Container, Compare>& rhs) {
    lhs.swap(rhs);
}

template <class T, class Container, class Compare, class Alloc>
struct uses_allocator<psi::general_cc::max_values<T, Compare, Container>, Alloc>
    : std::uses_allocator<Container, Alloc> {};
}  // namespace std

#endif
