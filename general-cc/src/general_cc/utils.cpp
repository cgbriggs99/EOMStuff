/*
 * utils.cpp
 *
 *  Created on: Jun 24, 2026
 *      Author: connor
 */

#include <general_cc/utils.hpp>
#include <unordered_map>
#include <tuple>
#include <cctype>

using namespace einsums;

namespace psi::general_cc {
namespace detail {

size_t pair_hash::operator()(std::pair<unsigned short, unsigned short> const& key) const {
    size_t const n = std::get<0>(key);
    size_t const k = std::get<1>(key);

    return (n * (n + 1)) / 2 + k;
}

size_t binomial_coefficient_driver(unsigned short n, unsigned short in_k, binomial_storage_type* dynamic_list) {
    unsigned short k = in_k;

    if (n < k) {
        return 0;
    }

    if (n == 0) {
        return 0;
    }

    if (k > n - k) {
        k = n - k;
    }

    // Base case: (n C 0) = 1 and (n C n) = 1
    if (k == 0 || k == n) {
        return 1;
    }

    // Optimized case: (n C 1) = n
    if (k == 1) {
        return n;
    }

    // Dynamic step: see if we've already handled this case.
    auto has_pair = dynamic_list->find(std::pair<unsigned short, unsigned short>{n, k});

    if (has_pair != dynamic_list->cend()) {
        return std::get<1>(*has_pair);
    }

    size_t retval =
        binomial_coefficient_driver(n - 1, k, dynamic_list) + binomial_coefficient_driver(n - 1, k - 1, dynamic_list);

    (*dynamic_list)[std::pair<unsigned short, unsigned short>{n, k}] = retval;

    return retval;
}
}  // namespace detail

void zero_tensor(einsums::DiskTensor<double, 2>* tensor) {
    constexpr size_t block_size = 512;

    size_t const A_blocks = tensor->dim(0) / block_size;
    size_t const I_blocks = tensor->dim(1) / block_size;
    size_t const A_remainder = tensor->dim(0) % block_size;
    size_t const I_remainder = tensor->dim(1) % block_size;

    for (size_t A = 0; A < A_blocks; A++) {
        for (size_t I = 0; I < I_blocks; I++) {
            auto view =
                (*tensor)(Range{A * block_size, (A + 1) * block_size}, Range{I * block_size, (I + 1) * block_size});
            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        auto view = (*tensor)(Range{A * block_size, (A + 1) * block_size},
                              Range{I_blocks * block_size, I_blocks * block_size + I_remainder});
        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    for (size_t I = 0; I < I_blocks; I++) {
        auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                              Range{I * block_size, (I + 1) * block_size});
        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                          Range{I_blocks * block_size, I_blocks * block_size + I_remainder});
    auto& view_tensor = view.get();
    view_tensor.zero();
}

void zero_tensor(einsums::DiskTensor<double, 4>* tensor) {
    constexpr size_t block_size = 128;

    size_t const A_blocks = tensor->dim(0) / block_size;
    size_t const I_blocks = tensor->dim(1) / block_size;
    size_t const C_blocks = tensor->dim(2) / block_size;
    size_t const K_blocks = tensor->dim(3) / block_size;
    size_t const A_remainder = tensor->dim(0) % block_size;
    size_t const I_remainder = tensor->dim(1) % block_size;
    size_t const C_remainder = tensor->dim(2) % block_size;
    size_t const K_remainder = tensor->dim(3) % block_size;

    for (size_t A = 0; A < A_blocks; A++) {
        for (size_t I = 0; I < I_blocks; I++) {
            for (size_t C = 0; C < C_blocks; C++) {
                for (size_t K = 0; K < K_blocks; K++) {
                    auto view = (*tensor)(
                        Range{A * block_size, (A + 1) * block_size}, Range{I * block_size, (I + 1) * block_size},
                        Range{C * block_size, (C + 1) * block_size}, Range{K * block_size, (K + 1) * block_size});

                    auto& view_tensor = view.get();
                    view_tensor.zero();
                }
                auto view =
                    (*tensor)(Range{A * block_size, (A + 1) * block_size}, Range{I * block_size, (I + 1) * block_size},
                              Range{C * block_size, (C + 1) * block_size},
                              Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

                auto& view_tensor = view.get();
                view_tensor.zero();
            }
            for (size_t K = 0; K < K_blocks; K++) {
                auto view =
                    (*tensor)(Range{A * block_size, (A + 1) * block_size}, Range{I * block_size, (I + 1) * block_size},
                              Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                              Range{K * block_size, (K + 1) * block_size});

                auto& view_tensor = view.get();
                view_tensor.zero();
            }
            auto view =
                (*tensor)(Range{A * block_size, (A + 1) * block_size}, Range{I * block_size, (I + 1) * block_size},
                          Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                          Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        for (size_t C = 0; C < C_blocks; C++) {
            for (size_t K = 0; K < K_blocks; K++) {
                auto view =
                    (*tensor)(Range{A * block_size, (A + 1) * block_size},
                              Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                              Range{C * block_size, (C + 1) * block_size}, Range{K * block_size, (K + 1) * block_size});

                auto& view_tensor = view.get();
                view_tensor.zero();
            }
            auto view = (*tensor)(Range{A * block_size, (A + 1) * block_size},
                                  Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                                  Range{C * block_size, (C + 1) * block_size},
                                  Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        for (size_t K = 0; K < K_blocks; K++) {
            auto view = (*tensor)(Range{A * block_size, (A + 1) * block_size},
                                  Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                                  Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                                  Range{K * block_size, (K + 1) * block_size});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        auto view = (*tensor)(Range{A * block_size, (A + 1) * block_size},
                              Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                              Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                              Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    for (size_t I = 0; I < I_blocks; I++) {
        for (size_t C = 0; C < C_blocks; C++) {
            for (size_t K = 0; K < K_blocks; K++) {
                auto view =
                    (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                              Range{I * block_size, (I + 1) * block_size}, Range{C * block_size, (C + 1) * block_size},
                              Range{K * block_size, (K + 1) * block_size});

                auto& view_tensor = view.get();
                view_tensor.zero();
                view.put();
            }
            auto view =
                (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                          Range{I * block_size, (I + 1) * block_size}, Range{C * block_size, (C + 1) * block_size},
                          Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        for (size_t K = 0; K < K_blocks; K++) {
            auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                                  Range{I * block_size, (I + 1) * block_size},
                                  Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                                  Range{K * block_size, (K + 1) * block_size});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                              Range{I * block_size, (I + 1) * block_size},
                              Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                              Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    for (size_t C = 0; C < C_blocks; C++) {
        for (size_t K = 0; K < K_blocks; K++) {
            auto view =
                (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                          Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                          Range{C * block_size, (C + 1) * block_size}, Range{K * block_size, (K + 1) * block_size});

            auto& view_tensor = view.get();
            view_tensor.zero();
        }
        auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                              Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                              Range{C * block_size, (C + 1) * block_size},
                              Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    for (size_t K = 0; K < K_blocks; K++) {
        auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                              Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                              Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                              Range{K * block_size, (K + 1) * block_size});

        auto& view_tensor = view.get();
        view_tensor.zero();
    }
    auto view = (*tensor)(Range{A_blocks * block_size, A_blocks * block_size + A_remainder},
                          Range{I_blocks * block_size, I_blocks * block_size + I_remainder},
                          Range{C_blocks * block_size, C_blocks * block_size + C_remainder},
                          Range{K_blocks * block_size, K_blocks * block_size + K_remainder});

    auto& view_tensor = view.get();
    view_tensor.zero();
}

char* to_upper(char* dest, const char* src, size_t buffer_size) {
    if (src == nullptr || dest == nullptr) {
        return nullptr;
    }
    for (size_t i = 0; i < buffer_size; i++) {
        dest[i] = std::toupper(src[i]);
        if (src[i] == 0) {
            break;
        }
    }

    return dest;
}

}  // namespace psi::general_cc
