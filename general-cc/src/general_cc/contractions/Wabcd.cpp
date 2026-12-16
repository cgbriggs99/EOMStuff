/*
 * Wabcd.cpp
 *
 *  Created on: Jul 27, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/orbit-string.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {

void GeneralCC::contract_Wabcd(diagram::triplet const& amps_spec, DiskTensor<double, 4>* out, int denominator) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 2>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_ab_x_cd_x;
        } else {
            integral = integrals_.full->W_ab_x_cd_x;
        }

        int At_inds, It_inds, B_inds, C_inds;
        size_t num_At, num_Ao, num_It, num_Io, num_B, num_C;

        if (out->dim(2) == 1) {
            C_inds = 0;
        } else if (out->dim(2) == nvirt_) {
            C_inds = 1;
        } else {
            C_inds = 2;
        }

        find_loop_parameters(amps_spec, 2, 0, C_inds, 0, &At_inds, &It_inds, &B_inds, nullptr, &num_At, &num_Ao,
                             &num_It, nullptr, &num_B, nullptr, &num_C, nullptr);

        auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);
        auto [An_mult, An_index] = get_product_table(2, At_inds, nvirt_);
        auto [CB_mult, CB_index] = get_product_table(C_inds, B_inds, nvirt_);

        if (print_ >= 4) {
            outfile->Printf("Contraction parameters:\n");
            outfile->Printf("At_inds: %d\n", At_inds);
            outfile->Printf("It_inds: %d\n", It_inds);
            outfile->Printf("B_inds:  %d\n", B_inds);
            outfile->Printf("J_inds:  %d\n", 0);
            outfile->Printf("Ao_inds: %d\n", 2);
            outfile->Printf("Io_inds: %d\n", 0);
            outfile->Printf("C_inds:  %d\n", C_inds);
            outfile->Printf("K_inds:  %d\n", 0);
            outfile->Printf("num_At:  %zu\n", num_At);
            outfile->Printf("num_Ao:  %zu\n", num_Ao);
            outfile->Printf("num_It:  %zu\n", num_It);
            outfile->Printf("num_Io:  %zu\n", 1);
            outfile->Printf("num_B:   %zu\n", num_B);
            outfile->Printf("num_J:   %zu\n", 1);
            outfile->Printf("num_C:   %zu\n", num_C);
            outfile->Printf("num_K:   %zu\n", 1);
            outfile->Printf("Integral dims: (%zu, %zu)\n", integral->dim(0), integral->dim(1));
            outfile->Printf("Output dims: (%zu, %zu, %zu, %zu)\n", out->dim(0), out->dim(1), out->dim(2), out->dim(3));
            outfile->Printf("Triplet: ");
            outfile->Printf(diagram::triple_raw_string(amps_spec));
            outfile->Printf("\n");

            outfile->Printf("Denominator: %d\n", denominator);
        }

        std::unique_ptr<einsums::DiskView<double, 2, 2>> t_cache{nullptr};
        einsums::Dim<2> t_pos;

        std::shared_ptr<einsums::DiskTensor<double, 2>> t_amps;

        if (amps_spec.amplitude > 1) {
            t_amps = tn_amps_[amps_spec.amplitude - 2];
        }

        // #pragma omp parallel for collapse(2)
        if (num_C == 1) {
            einsums::Tensor<double, 1> F{"F temp", num_B};

            std::unique_ptr<einsums::DiskView<double, 4, 4>> out_cache{nullptr};
            einsums::Dim<4> out_pos, out_blocks{default_block_size, default_block_size, 1, 1};

            if (amps_spec.amplitude == 1) {
                for (size_t it = 0; it < num_It; it++) {
                    const size_t It_offset = it % default_block_size;
                    for (size_t ao = 0; ao < num_Ao; ao++) {
                        // Form W.

                        const size_t An_base = ao;
                        const size_t An_offset = An_base % default_block_size;

                        detail::cache_view_tuned(&out_cache, &out_pos, *out, einsums::Dim{An_base, it, 0, 0},
                                                 out_blocks);

                        tensor_algebra::einsum(1.0, Indices{}, out_cache->get().data(An_offset, It_offset, 0, 0),
                                               1.0 / static_cast<double>(denominator), Indices{index::B},
                                               integral->operator()(ao, All), Indices{index::B}, (*t1_amps_)(All, it));
                    }
                }
            } else {
                for (size_t at = 0; at < num_At; at++) {
                    for (size_t it = 0; it < num_It; it++) {
                        const size_t It_offset = it % default_block_size;
                        F.zero();

                        for (size_t b = 0; b < num_B; b++) {
                            const double D_scale = D_mult(b, at);
                            if (D_scale == 0) {
                                continue;
                            }

                            const size_t D_base = D_index.subscript(b, at);
                            const size_t D_offset = D_base % default_block_size;

                            detail::cache_view(&t_cache, &t_pos, *t_amps, einsums::Dim{D_base, it});

                            F.subscript(b) = t_cache->get().subscript(D_offset, It_offset);
                        }

                        for (size_t ao = 0; ao < num_Ao; ao++) {
                            const double An_scale = An_mult.subscript(ao, at);
                            if (An_scale == 0) {
                                continue;
                            }

                            // Form W.

                            const size_t An_base = An_index.subscript(ao, at);
                            const size_t An_offset = An_base % default_block_size;

                            detail::cache_view_tuned(&out_cache, &out_pos, *out, einsums::Dim{An_base, it, 0, 0},
                                                     out_blocks);

                            tensor_algebra::einsum(1.0, Indices{}, out_cache->get().data(An_offset, It_offset, 0, 0),
                                                   An_scale / static_cast<double>(denominator), Indices{index::B},
                                                   integral->operator()(ao, All), Indices{index::B}, F);
                        }
                    }
                }
            }
        } else {
            einsums::Tensor<double, 1> F{"F temp", num_B};
            einsums::Tensor<double, 2> W{"W temp", num_C, num_B};

            for (size_t at = 0; at < num_At; at++) {
                for (size_t it = 0; it < num_It; it++) {
                    F.zero();
                    const size_t It_offset = it % default_block_size;

                    if (amps_spec.amplitude == 1) {
                        for (size_t b = 0; b < num_B; b++) {
                            const double D_scale = D_mult.subscript(b, at);
                            if (D_scale == 0) {
                                continue;
                            }

                            F(b) = D_scale * (*t1_amps_).subscript(D_index(b, at), it);
                        }

                    } else {
                        auto tn_view = (*tn_amps_[amps_spec.amplitude - 2])(All, it);
                        auto& tn_tensor = tn_view.get();

                        for (size_t b = 0; b < num_B; b++) {
                            const double D_scale = D_mult.subscript(b, at);
                            if (D_scale == 0) {
                                continue;
                            }

                            const size_t D_base = D_index.subscript(b, at);
                            const size_t D_offset = D_base % default_block_size;

                            detail::cache_view(&t_cache, &t_pos, *t_amps, einsums::Dim{D_base, it});

                            F.subscript(b) = D_scale * t_cache->get().subscript(D_offset, It_offset);
                        }
                    }

                    OrbitString it_string(it, It_inds, nocc_, OrbitString::ALPHA);

                    for (size_t ao = 0; ao < num_Ao; ao++) {
                        const double An_scale = An_mult.subscript(ao, at);
                        if (An_scale == 0) {
                            continue;
                        }

                        // Form W.
                        W.zero();
                        auto W_view = (*integral)(ao, All);
                        for (size_t c = 0; c < num_C; c++) {
                            for (size_t b = 0; b < num_B; b++) {
                                auto CB_scale = CB_mult.subscript(c, b);
                                if (CB_scale == 0) {
                                    continue;
                                }

                                W.subscript(c, b) = CB_scale * W_view.subscript(CB_index.subscript(c, b));
                            }
                        }

                        auto out_view = (*out)(An_index(ao, at), it, All, All);
                        auto& out_tensor = out_view.get();
                        auto out_view2 = out_tensor(All, 0);

                        tensor_algebra::einsum(1.0, Indices{index::C}, &out_view2,
                                               static_cast<double>(An_scale) / static_cast<double>(denominator),
                                               Indices{index::C, index::B}, W, Indices{index::B}, F);
                    }
                }
            }
        }
    } else {
    }
}

}  // namespace psi::general_cc
