/*
 * Wabic.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {

void GeneralCC::contract_Wabic(diagram::triplet const& amps_spec, DiskTensor<double, 4>* out, int denominator) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 3>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_ab_i_c_x;
        } else {
            integral = integrals_.full->W_ab_i_c_x;
        }

        int At_inds, It_inds, B_inds;
        size_t num_At, num_Ao, num_It, num_Io, num_B;

        find_loop_parameters(amps_spec, 2, 1, 0, 0, &At_inds, &It_inds, &B_inds, nullptr, &num_At, &num_Ao, &num_It,
                             &num_Io, &num_B, nullptr, nullptr, nullptr);

        if (print_ >= 4) {
            outfile->Printf("Contraction parameters:\n");
            outfile->Printf("At_inds: %d\n", At_inds);
            outfile->Printf("It_inds: %d\n", It_inds);
            outfile->Printf("B_inds:  %d\n", B_inds);
            outfile->Printf("J_inds:  %d\n", 0);
            outfile->Printf("Ao_inds: %d\n", 2);
            outfile->Printf("Io_inds: %d\n", 1);
            outfile->Printf("C_inds:  %d\n", 0);
            outfile->Printf("K_inds:  %d\n", 0);
            outfile->Printf("num_At:  %zu\n", num_At);
            outfile->Printf("num_Ao:  %zu\n", num_Ao);
            outfile->Printf("num_It:  %zu\n", num_It);
            outfile->Printf("num_Io:  %zu\n", num_Io);
            outfile->Printf("num_B:   %zu\n", num_B);
            outfile->Printf("num_J:   %zu\n", 1);
            outfile->Printf("num_C:   %zu\n", 1);
            outfile->Printf("num_K:   %zu\n", 1);
            outfile->Printf("Integral dims: (%zu, %zu, %zu)\n", integral->dim(0), integral->dim(1), integral->dim(2));
            outfile->Printf("Output dims: (%zu, %zu, %zu, %zu)\n", out->dim(0), out->dim(1), out->dim(2), out->dim(3));
            outfile->Printf("Triplet: (%d, %d, %d)\n", std::get<0>(amps_spec), std::get<1>(amps_spec),
                            std::get<2>(amps_spec));
            outfile->Printf("Denominator: %d\n", denominator);
        }

        auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);
        auto [In_mult, In_index] = get_product_table(1, It_inds, nocc_);
        auto [An_mult, An_index] = get_product_table(2, At_inds, nvirt_);

        std::vector<Tensor<double, 1>> F_list;
        std::vector<Tensor<double, 1>> W_list;

        F_list.reserve(omp_get_max_threads());

        for (size_t i = 0; i < omp_get_max_threads(); i++) {
            F_list.emplace_back("F", num_B);
        }

        // #pragma omp parallel for collapse(2)
        for (size_t at = 0; at < num_At; at++) {
            for (size_t ao = 0; ao < num_Ao; ao++) {
                if (An_mult(ao, at) == 0) {
                    continue;
                }
                auto out_view = (*out)(An_index(ao, at), All, All, All);
                auto& out_tensor = out_view.get();
                for (size_t it = 0; it < num_It; it++) {
                    auto& F = F_list[omp_get_thread_num()];

                    F.zero();

                    if (std::get<0>(amps_spec) == 1) {
                        for (size_t b = 0; b < num_B; b++) {
                            if (D_mult(b, at) == 0) {
                                continue;
                            }

                            F(b) = D_mult(b, at) * (*t1_amps_)(D_index(b, at), it);
                        }
                    } else {
                        auto tn_view = (*tn_amps_[std::get<0>(amps_spec) - 2])(All, it);
                        auto& tn_tensor = tn_view.get();

                        for (size_t b = 0; b < num_B; b++) {
                            if (D_mult(b, at) == 0) {
                                continue;
                            }

                            F(b) = D_mult(b, at) * tn_tensor(D_index(b, at));
                        }
                    }

                    for (size_t io = 0; io < num_Io; io++) {
                        if (In_mult(io, it) == 0) {
                            continue;
                        }

                        // Form W.
                        auto W_view = (*integral)(ao, io, All);

                        tensor_algebra::einsum(
                            1.0, Indices{}, out_tensor.data(In_index(io, it), 0, 0),
                            static_cast<double>(An_mult(ao, at) * In_mult(io, it)) / static_cast<double>(denominator),
                            Indices{index::B}, W_view, Indices{index::B}, F);
                    }
                }
            }
        }
    } else {
    }
}
}  // namespace psi::general_cc