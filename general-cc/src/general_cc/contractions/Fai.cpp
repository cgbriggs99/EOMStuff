/*
 * Fai.cpp
 *
 *  Created on: Nov 12, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>

using namespace einsums;

namespace psi::general_cc {
void GeneralCC::contract_Fai(einsums::DiskTensor<double, 4>* out) const {
    std::shared_ptr<Tensor<double, 2> const> Fock;

    // Select which F to use.
    if (t1_transformed_) {
        Fock = t1_F_ai_;
    } else {
        Fock = F_ai_;
    }

    if (!Fock) {
        return;
    }

    auto out_view = (*out)(All, All, 0, 0);
    auto& out_tensor = out_view.get();

    out_tensor += *Fock;
}
}  // namespace psi::general_cc
