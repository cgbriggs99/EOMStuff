/*
 * Wiajb.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */
#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {
void GeneralCC::contract_Wiajb(diagram::triplet const& amps_spec, DiskTensor<double, 4>* out, int denominator) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 4>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_a_j_b_i;
        } else {
            integral = integrals_.full->W_a_j_b_i;
        }

        int At_inds, It_inds, B_inds, J_inds, C_inds, K_inds;
        size_t num_At, num_Ao, num_It, num_Io, num_B, num_J, num_C, num_K;

        if (out->dim(2) == 1) {
            C_inds = 0;
        } else {
            C_inds = 1;
        }

        if (out->dim(3) == 1) {
            K_inds = 0;
        } else {
            K_inds = 1;
        }

        find_loop_parameters(amps_spec, 1, 1, C_inds, K_inds, &At_inds, &It_inds, &B_inds, &J_inds, &num_At, &num_Ao,
                             &num_It, &num_Io, &num_B, &num_J, &num_C, &num_K);

        auto [L_mult, L_index] = get_product_table(J_inds, It_inds, nocc_);
        auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);
        auto [In_mult, In_index] = get_product_table(1, It_inds, nocc_);
        auto [An_mult, An_index] = get_product_table(1, At_inds, nvirt_);
        auto [KJ_mult, KJ_index] = get_product_table(K_inds, J_inds, nocc_);
        auto [CB_mult, CB_index] = get_product_table(C_inds, B_inds, nvirt_);

        if (print_ >= 4) {
            outfile->Printf("Contraction parameters:\n");
            outfile->Printf("At_inds: %d\n", At_inds);
            outfile->Printf("It_inds: %d\n", It_inds);
            outfile->Printf("B_inds:  %d\n", B_inds);
            outfile->Printf("J_inds:  %d\n", J_inds);
            outfile->Printf("Ao_inds: %d\n", 1);
            outfile->Printf("Io_inds: %d\n", 1);
            outfile->Printf("C_inds:  %d\n", C_inds);
            outfile->Printf("K_inds:  %d\n", K_inds);
            outfile->Printf("num_At:  %zu\n", num_At);
            outfile->Printf("num_Ao:  %zu\n", num_Ao);
            outfile->Printf("num_It:  %zu\n", num_It);
            outfile->Printf("num_Io:  %zu\n", num_Io);
            outfile->Printf("num_B:   %zu\n", num_B);
            outfile->Printf("num_J:   %zu\n", num_J);
            outfile->Printf("num_C:   %zu\n", num_C);
            outfile->Printf("num_K:   %zu\n", num_K);
            outfile->Printf("Integral dims: (%zu, %zu, %zu, %zu)\n", integral->dim(0), integral->dim(1),
                            integral->dim(2), integral->dim(3));
            outfile->Printf("Triplet: (%d, %d, %d)\n", std::get<0>(amps_spec), std::get<1>(amps_spec),
                            std::get<2>(amps_spec));
            outfile->Printf("Denominator: %d\n", denominator);
        }

        std::vector<Tensor<double, 2>> F_list;
        std::vector<Tensor<double, 4>> W_list;

        F_list.reserve(omp_get_max_threads());
        W_list.reserve(omp_get_max_threads());

        for (size_t i = 0; i < omp_get_max_threads(); i++) {
            F_list.emplace_back("F", num_B, num_J);
            W_list.emplace_back("W", num_C, num_K, num_B, num_J);
        }

//#pragma omp parallel for collapse(2)
        for (size_t at = 0; at < num_At; at++) {
            for (size_t it = 0; it < num_It; it++) {
                auto& F = F_list[omp_get_thread_num()];
                auto& W = W_list[omp_get_thread_num()];
                F.zero();

                if (std::get<0>(amps_spec) == 1) {
                    for (size_t j = 0; j < num_J; j++) {
                        if (L_mult(j, it) == 0) {
                            continue;
                        }

                        for (size_t b = 0; b < num_B; b++) {
                            if (D_mult(b, at) == 0) {
                                continue;
                            }

                            F(b, j) = L_mult(j, it) * D_mult(b, at) * (*t1_amps_)(D_index(b, at), L_index(j, it));
                        }
                    }
                } else {
                    for (size_t j = 0; j < num_J; j++) {
                        if (L_mult(j, it) == 0) {
                            continue;
                        }

                        auto tn_view = (*tn_amps_[std::get<0>(amps_spec) - 2])(All, L_index(j, it));
                        auto& tn_tensor = tn_view.get();

                        for (size_t b = 0; b < num_B; b++) {
                            if (D_mult(b, at) == 0) {
                                continue;
                            }

                            F(b, j) = L_mult(j, it) * D_mult(b, at) * tn_tensor(D_index(b, at));
                        }
                    }
                }

                for (size_t io = 0; io < num_Io; io++) {
                    if (In_mult(io, it) == 0) {
                        continue;
                    }

                    for (size_t ao = 0; ao < num_Ao; ao++) {
                        if (An_mult(ao, at) == 0) {
                            continue;
                        }

                        // Form W.
                        W.zero();
                        auto W_view = (*integral)(ao, io, All, All);
                        for (size_t j = 0; j < num_J; j++) {
                            for (size_t b = 0; b < num_B; b++) {
                                for (size_t k = 0; k < num_K; k++) {
                                    if (KJ_mult(k, j) == 0) {
                                        continue;
                                    }

                                    for (size_t c = 0; c < num_C; c++) {
                                        if (CB_mult(c, b) == 0) {
                                            continue;
                                        }

                                        W(c, k, b, j) =
                                            KJ_mult(k, j) * CB_mult(c, b) * W_view(CB_index(c, b), KJ_index(k, j));
                                    }
                                }
                            }
                        }

                        auto out_view = (*out)(An_index(ao, at), In_index(io, it), All, All);
                        auto& out_tensor = out_view.get();

                        tensor_algebra::einsum(
                            1.0, Indices{index::C, index::K}, &out_tensor,
                            static_cast<double>(An_mult(ao, at) * In_mult(io, it)) / static_cast<double>(denominator),
                            Indices{index::C, index::K, index::B, index::J}, W, Indices{index::B, index::J}, F);
                    }
                }
            }
        }
    } else {
    }
}
}  // namespace psi::general_cc
