/*
 * Fia.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {
void GeneralCC::contract_Fia(diagram::triplet const& amps_spec, einsums::DiskTensor<double, 4>* out,
                             int denominator) const {
    std::shared_ptr<Tensor<double, 2> const> Fock;

    // Select which F to use.
    if (t1_transformed_) {
        Fock = t1_F_ia_;
    } else {
        Fock = F_ia_;
    }

    if (!Fock) {
        return;
    }

    int At_inds, It_inds, B_inds, J_inds;
    size_t num_At, num_It, num_B, num_J, num_C, num_K;

    std::shared_ptr<einsums::DiskTensor<double, 2>> t_amps;

    if (amps_spec.amplitude > 1) {
        t_amps = tn_amps_[amps_spec.amplitude - 2];
    }

    if (out->dim(2) == 1) {
        if (out->dim(3) == 1) {
            // No outside lines.
            find_loop_parameters(amps_spec, 0, 0, 0, 0, &At_inds, &It_inds, nullptr, nullptr, &num_At, nullptr, &num_It,
                                 nullptr, nullptr, nullptr, nullptr, nullptr);
            auto [L_mult, L_index] = get_product_table(1, It_inds, nocc_);
            auto [D_mult, D_index] = get_product_table(1, At_inds, nvirt_);
            num_B = nvirt_;
            num_J = nocc_;
            num_C = 0;
            num_K = 0;

            std::vector<Tensor<double, 2>> F_list;

            F_list.reserve(omp_get_max_threads());

            for (size_t i = 0; i < omp_get_max_threads(); i++) {
                F_list.emplace_back("F", num_B, num_J);
            }

#pragma omp parallel for collapse(2)
            for (size_t at = 0; at < num_At; at++) {
                for (size_t it = 0; it < num_It; it++) {
                    auto& F = F_list[omp_get_thread_num()];

                    F.zero();

                    if (amps_spec.amplitude == 1) {
                        for (size_t j = 0; j < num_J; j++) {
                            if (L_mult.subscript(j, it) == 0) {
                                continue;
                            }

                            for (size_t b = 0; b < num_B; b++) {
                                if (D_mult.subscript(b, at) == 0) {
                                    continue;
                                }

                                F.subscript(b, j) =
                                    L_mult.subscript(j, it) * D_mult.subscript(b, at) *
                                    (*t1_amps_).subscript(D_index.subscript(b, at), L_index.subscript(j, it));
                            }
                        }
                    } else {
                        for (size_t j = 0; j < num_J; j++) {
                            if (L_mult.subscript(j, it) == 0) {
                                continue;
                            }

                            auto tn_view = t_amps->operator()(All, L_index(j, it));
                            auto& tn_tensor = tn_view.get();

                            for (size_t b = 0; b < num_B; b++) {
                                if (D_mult.subscript(b, at) == 0) {
                                    continue;
                                }

                                F.subscript(b, j) = L_mult.subscript(j, it) * D_mult.subscript(b, at) *
                                                    tn_tensor.subscript(D_index.subscript(b, at));
                            }
                        }
                    }

                    // Form W.

                    auto out_view = (*out)(at, it, All, All);
                    auto& out_tensor = out_view.get();

                    tensor_algebra::einsum(1.0, Indices{}, out_tensor.data(0, 0), 1.0 / denominator,
                                           Indices{index::J, index::B}, Fock, Indices{index::B, index::J}, F);
                }
            }
        } else {
            // Contract virtual line.
            find_loop_parameters(amps_spec, 0, 0, 0, 1, &At_inds, &It_inds, nullptr, nullptr, &num_At, nullptr, &num_It,
                                 nullptr, nullptr, nullptr, nullptr, nullptr);
            auto [L_mult, L_index] = get_product_table(1, It_inds, nocc_);
            num_B = 0;
            num_J = nocc_;
            num_C = nvirt_;
            num_K = 0;

            std::vector<Tensor<double, 1>> F_list;

            F_list.reserve(omp_get_max_threads());

            for (size_t i = 0; i < omp_get_max_threads(); i++) {
                F_list.emplace_back("F", num_J);
            }
#pragma omp parallel for collapse(2)
            for (size_t at = 0; at < num_At; at++) {
                for (size_t it = 0; it < num_It; it++) {
                    auto& F = F_list[omp_get_thread_num()];
                    F.zero();

                    if (amps_spec.amplitude == 1) {
                        for (size_t j = 0; j < num_J; j++) {
                            F.subscript(j) = (*t1_amps_).subscript(at, j);
                        }

                    } else {
                        auto tn_view = t_amps->operator()(at, All);
                        auto& tn_tensor = tn_view.get();
                        for (size_t j = 0; j < num_J; j++) {
                            if (L_mult(j, it) == 0) {
                                continue;
                            }

                            F.subscript(j) = L_mult.subscript(j, it) * tn_tensor.subscript(L_index.subscript(j, it));
                        }
                    }

                    auto out_view = (*out)(at, it, All, 0);
                    auto& out_tensor = out_view.get();

                    tensor_algebra::einsum(1.0, Indices{index::C}, &out_tensor, 1.0 / denominator,
                                           Indices{index::J, index::C}, Fock, Indices{index::J}, F);
                }
            }
        }
    } else {
        // Contract occupied line.
        find_loop_parameters(amps_spec, 0, 0, 1, 0, &At_inds, &It_inds, nullptr, nullptr, &num_At, nullptr, &num_It,
                             nullptr, nullptr, nullptr, nullptr, nullptr);

        auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);

        num_B = nvirt_;
        num_J = 0;
        num_C = 0;
        num_K = nocc_;

        std::vector<Tensor<double, 1>> F_list;

        F_list.reserve(omp_get_max_threads());

        for (size_t i = 0; i < omp_get_max_threads(); i++) {
            F_list.emplace_back("F", num_B);
        }

#pragma omp parallel for collapse(2)
        for (size_t at = 0; at < num_At; at++) {
            for (size_t it = 0; it < num_It; it++) {
                auto& F = F_list[omp_get_thread_num()];
                F.zero();

                if (amps_spec.amplitude == 1) {
                    for (size_t b = 0; b < num_B; b++) {
                        F.subscript(b) = (*t1_amps_).subscript(b, it);
                    }

                } else {
                    auto tn_view = t_amps->operator()(All, it);
                    auto& tn_tensor = tn_view.get();

                    for (size_t b = 0; b < num_B; b++) {
                        if (D_mult.subscript(b, at) == 0) {
                            continue;
                        }

                        F.subscript(b) = D_mult.subscript(b, at) * tn_tensor.subscript(D_index.subscript(b, at));
                    }
                }

                auto out_view = (*out)(at, it, 0, All);
                auto& out_tensor = out_view.get();

                tensor_algebra::einsum(1.0, Indices{index::K}, &out_tensor, 1.0 / denominator,
                                       Indices{index::K, index::B}, Fock, Indices{index::B}, F);
            }
        }
    }
}
}  // namespace psi::general_cc
