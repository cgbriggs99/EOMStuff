/*
 * Wabij.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>

using namespace einsums;

namespace psi::general_cc {

void GeneralCC::contract_Wabij(DiskTensor<double, 4>* out) const {
    if (integral_type_ == FULL) {
        std::shared_ptr<Tensor<double, 2>> integral;

        if (t1_transformed_) {
            integral = t1_integrals_.full->W_ab_ij_x_x;
        } else {
            integral = integrals_.full->W_ab_ij_x_x;
        }

        auto out_view = (*out)(All, All, 0, 0);
        auto& out_tensor = out_view.get();
        out_tensor = *integral;
        
        
    } else {
        std::shared_ptr<Tensor<double, 3>> B_Qai, B_aiQ;

        if (t1_transformed_) {
            B_Qai = t1_integrals_.df->B_Qai;
            B_aiQ = t1_integrals_.df->B_aiQ;
        } else {
            B_Qai = integrals_.df->B_Qai;
            B_aiQ = integrals_.df->B_aiQ;
        }

        auto out_view = (*out)(All, All, 0, 0);
        auto& out_tensor = out_view.get();

        std::vector<Tensor<double, 2>> AB_tensors;
        AB_tensors.reserve(omp_get_max_threads());

        for (int i = 0; i < omp_get_max_threads(); i++) {
            AB_tensors.emplace_back("AB tensor", nvirt_, nvirt_);
        }

//#pragma omp parallel for collapse(2)
        for (size_t i = 0; i < nocc_; i++) {
            for (size_t j = 0; j < nocc_; j++) {
                if (j < i) {
                    continue;
                }

                size_t ij = (i * (i - 1)) / 2 + j;

                auto& AB = AB_tensors[omp_get_thread_num()];
                auto i_view = (*B_aiQ)(All, i, All);
                auto j_view = (*B_aiQ)(All, j, All);

                tensor_algebra::einsum(0.0, Indices{index::A, index::B}, &AB, 1.0, Indices{index::a, index::Q}, i_view,
                                       Indices{index::b, index::Q}, j_view);

                auto out_view2 = out_tensor(All, ij);

                for (size_t a = 0, ab = 0; a < nvirt_; a++) {
                    for (size_t b = 0; b < a; b++, ab++) {
                        out_view2(ab) += AB(a, b) - AB(b, a);
                    }
                }
            }
        }
    }
}
}  // namespace psi::general_cc