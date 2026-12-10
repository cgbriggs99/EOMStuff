/*
 * Wijab.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {

void GeneralCC::contract_Wijab(diagram::triplet const& amps_spec, DiskTensor<double, 4>* out, int denominator) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 2>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_x_x_ab_ij;
        } else {
            integral = integrals_.full->W_x_x_ab_ij;
        }
        int At_inds, It_inds, B_inds, J_inds, C_inds, K_inds;
        size_t num_At, num_It, num_B, num_J, num_C, num_K;

        if (out->dim(2) == 1) {
            C_inds = 0;
        } else if (out->dim(2) == nvirt_) {
            C_inds = 1;
        } else {
            C_inds = 2;
        }

        if (out->dim(3) == 1) {
            K_inds = 0;
        } else if (out->dim(3) == nocc_) {
            K_inds = 1;
        } else {
            K_inds = 2;
        }

        find_loop_parameters(amps_spec, 0, 0, C_inds, K_inds, &At_inds, &It_inds, &B_inds, &J_inds, &num_At, nullptr,
                             &num_It, nullptr, &num_B, &num_J, &num_C, &num_K);

        if (print_ >= 4) {
            outfile->Printf("Contraction parameters:\n");
            outfile->Printf("At_inds: %d\n", At_inds);
            outfile->Printf("It_inds: %d\n", It_inds);
            outfile->Printf("B_inds:  %d\n", B_inds);
            outfile->Printf("J_inds:  %d\n", J_inds);
            outfile->Printf("Ao_inds: %d\n", 0);
            outfile->Printf("Io_inds: %d\n", 0);
            outfile->Printf("C_inds:  %d\n", C_inds);
            outfile->Printf("K_inds:  %d\n", K_inds);
            outfile->Printf("num_At:  %zu\n", num_At);
            outfile->Printf("num_Ao:  %zu\n", 1);
            outfile->Printf("num_It:  %zu\n", num_It);
            outfile->Printf("num_Io:  %zu\n", 1);
            outfile->Printf("num_B:   %zu\n", num_B);
            outfile->Printf("num_J:   %zu\n", num_J);
            outfile->Printf("num_C:   %zu\n", num_C);
            outfile->Printf("num_K:   %zu\n", num_K);
            outfile->Printf("Integral dims: (%zu, %zu)\n", integral->dim(0), integral->dim(1));
            outfile->Printf("Output dims: (%zu, %zu, %zu, %zu)\n", out->dim(0), out->dim(1), out->dim(2), out->dim(3));
            outfile->Printf("Triplet: ");
            outfile->Printf(diagram::triple_raw_string(amps_spec));
            outfile->Printf("\n");
            outfile->Printf("Denominator: %d\n", denominator);
        }

        auto [L_mult, L_index] = get_product_table(J_inds, It_inds, nocc_);
        auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);
        auto [KJ_mult, KJ_index] = get_product_table(K_inds, J_inds, nocc_);
        auto [CB_mult, CB_index] = get_product_table(C_inds, B_inds, nvirt_);

        Tensor<double, 2> F{"F", num_B, num_J};
        Tensor<double, 4> W{"W", num_C, num_K, num_B, num_J};

        // #pragma omp parallel for collapse(2)
        if (amps_spec.amplitude == 1) {
            for (size_t at = 0; at < num_At; at++) {
                for (size_t it = 0; it < num_It; it++) {
                    F.zero();

                    for (size_t b = 0; b < num_B; b++) {
                        if (D_mult(b, at) == 0) {
                            continue;
                        }
                        const double scale = D_mult(b, at);
                        const auto d = D_index(b, at);

                        for (size_t j = 0; j < num_J; j++) {
                            if (L_mult(j, it) == 0) {
                                continue;
                            }

                            F(b, j) = L_mult(j, it) * scale * (*t1_amps_)(d, L_index(j, it));
                        }
                    }

                    // Form W.
                    W.zero();
                    for (size_t c = 0; c < num_C; c++) {
                        for (size_t k = 0; k < num_K; k++) {
                            for (size_t b = 0; b < num_B; b++) {
                                if (CB_mult(c, b) == 0) {
                                    continue;
                                }
                                for (size_t j = 0; j < num_J; j++) {
                                    if (KJ_mult(k, j) == 0) {
                                        continue;
                                    }

                                    W(c, k, b, j) =
                                        KJ_mult(k, j) * CB_mult(c, b) * (*integral)(CB_index(c, b), KJ_index(k, j));
                                }
                            }
                        }
                    }

                    auto out_view = (*out)(at, it, All, All);
                    auto& out_tensor = out_view.get();

                    tensor_algebra::einsum(
                        1.0, Indices{index::C, index::K}, &out_tensor, 1.0 / static_cast<double>(denominator),
                        Indices{index::C, index::K, index::B, index::J}, W, Indices{index::B, index::J}, F);
                }
            }
        } else {
            
            
            for (size_t at = 0; at < num_At; at++) {
                for (size_t it = 0; it < num_It; it++) {
                    F.zero();

                    for (size_t b = 0; b < num_B; b++) {
                        if (D_mult(b, at) == 0) {
                            continue;
                        }
                        auto tn_view = (*tn_amps_[amps_spec.amplitude - 2])(D_index(b, at), All);
                        auto const& tn_tensor = tn_view.get();

                        const double scale = D_mult(b, at);

                        for (size_t j = 0; j < num_J; j++) {
                            if (L_mult(j, it) == 0) {
                                continue;
                            }

                            F(b, j) = L_mult(j, it) * scale * tn_tensor(L_index(j, it));
                        }
                    }

                    // Form W.
                    W.zero();
                    for (size_t c = 0; c < num_C; c++) {
                        for (size_t k = 0; k < num_K; k++) {
                            for (size_t b = 0; b < num_B; b++) {
                                if (CB_mult(c, b) == 0) {
                                    continue;
                                }
                                for (size_t j = 0; j < num_J; j++) {
                                    if (KJ_mult(k, j) == 0) {
                                        continue;
                                    }

                                    W(c, k, b, j) =
                                        KJ_mult(k, j) * CB_mult(c, b) * (*integral)(CB_index(c, b), KJ_index(k, j));
                                }
                            }
                        }
                    }

                    auto out_view = (*out)(at, it, All, All);
                    auto& out_tensor = out_view.get();

                    tensor_algebra::einsum(
                        1.0, Indices{index::C, index::K}, &out_tensor, 1.0 / static_cast<double>(denominator),
                        Indices{index::C, index::K, index::B, index::J}, W, Indices{index::B, index::J}, F);
                }
            }
        }
    } else {
    }
}
}  // namespace psi::general_cc