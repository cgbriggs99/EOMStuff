
#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {

void GeneralCC::contract_Wijkl(diagram::triplet const& amps_spec, DiskTensor<double, 4>* out, int denominator) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 2>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_x_kl_x_ij;
        } else {
            integral = integrals_.full->W_x_kl_x_ij;
        }

        int At_inds, It_inds, J_inds, K_inds;
        size_t num_At, num_It, num_Io, num_J, num_K;

        if (out->dim(3) == 1) {
            K_inds = 0;
        } else if (out->dim(3) == nocc_) {
            K_inds = 1;
        } else {
            K_inds = 2;
        }

        find_loop_parameters(amps_spec, 0, 2, 0, K_inds, &At_inds, &It_inds, nullptr, &J_inds, &num_At, nullptr,
                             &num_It, &num_Io, nullptr, &num_J, nullptr, &num_K);

        if (print_ >= 4) {
            outfile->Printf("Contraction parameters:\n");
            outfile->Printf("At_inds: %d\n", At_inds);
            outfile->Printf("It_inds: %d\n", It_inds);
            outfile->Printf("B_inds:  %d\n", 0);
            outfile->Printf("J_inds:  %d\n", J_inds);
            outfile->Printf("Ao_inds: %d\n", 0);
            outfile->Printf("Io_inds: %d\n", 2);
            outfile->Printf("C_inds:  %d\n", 0);
            outfile->Printf("K_inds:  %d\n", K_inds);
            outfile->Printf("num_At:  %zu\n", num_At);
            outfile->Printf("num_Ao:  %zu\n", 1);
            outfile->Printf("num_It:  %zu\n", num_It);
            outfile->Printf("num_Io:  %zu\n", num_Io);
            outfile->Printf("num_B:   %zu\n", 1);
            outfile->Printf("num_J:   %zu\n", num_J);
            outfile->Printf("num_C:   %zu\n", 1);
            outfile->Printf("num_K:   %zu\n", num_K);
            outfile->Printf("Integral dims: (%zu, %zu, %zu, %zu)\n", integral->dim(0), integral->dim(1),
                            integral->dim(2), integral->dim(3));
            outfile->Printf("Output dims: (%zu, %zu, %zu, %zu)\n", out->dim(0), out->dim(1), out->dim(2), out->dim(3));
            outfile->Printf("Triplet: (%d, %d, %d)\n", std::get<0>(amps_spec), std::get<1>(amps_spec),
                            std::get<2>(amps_spec));
            outfile->Printf("Denominator: %d\n", denominator);
        }

        auto [L_mult, L_index] = get_product_table(J_inds, It_inds, nocc_);
        auto [In_mult, In_index] = get_product_table(2, It_inds, nocc_);
        auto [KJ_mult, KJ_index] = get_product_table(K_inds, J_inds, nocc_);

        std::vector<Tensor<double, 1>> F_list;
        std::vector<Tensor<double, 2>> W_list;

        F_list.reserve(omp_get_max_threads());
        W_list.reserve(omp_get_max_threads());

        for (size_t i = 0; i < omp_get_max_threads(); i++) {
            F_list.emplace_back("F", num_J);
            W_list.emplace_back("W", num_K, num_J);
        }

#pragma omp parallel for collapse(2)
        for (size_t it = 0; it < num_It; it++) {
            for (size_t at = 0; at < num_At; at++) {
                auto& F = F_list[omp_get_thread_num()];
                auto& W = W_list[omp_get_thread_num()];
                F.zero();

                if (std::get<0>(amps_spec) == 1) {
                    for (size_t j = 0; j < num_J; j++) {
                        if (L_mult(j, it) == 0) {
                            continue;
                        }

                        F(j) = L_mult(j, it) * (*t1_amps_)(at, L_index(j, it));
                    }
                } else {
                    auto tn_view = (*tn_amps_[std::get<0>(amps_spec) - 2])(at, All);
                    auto& tn_tensor = tn_view.get();
                    for (size_t j = 0; j < num_J; j++) {
                        if (L_mult(j, it) == 0) {
                            continue;
                        }

                        F(j) = L_mult(j, it) * tn_tensor(L_index(j, it));
                    }
                }

                for (size_t io = 0; io < num_Io; io++) {
                    if (In_mult(io, it) == 0) {
                        continue;
                    }

                    // Form W.
                    W.zero();
                    auto W_view = (*integral)(io, All);
                    for (size_t j = 0; j < num_J; j++) {
                        for (size_t k = 0; k < num_K; k++) {
                            if (KJ_mult(k, j) == 0) {
                                continue;
                            }

                            W(k, j) = KJ_mult(k, j) * W_view(KJ_index(k, j));
                        }
                    }

                    auto out_view = (*out)(at, In_index(io, it), 0, All);
                    auto& out_tensor = out_view.get();

                    tensor_algebra::einsum(1.0, Indices{index::K}, &out_tensor,
                                           static_cast<double>(In_mult(io, it)) / static_cast<double>(denominator),
                                           Indices{index::K, index::J}, W, Indices{index::J}, F);
                }
            }
        }
    } else {
    }
}
}  // namespace psi::general_cc