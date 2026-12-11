/*
 * cc_energy.cpp
 *
 *  Created on: Jul 13, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/tei_transform.hpp>
#include <general_cc/orbit-string.hpp>
#include <general_cc/utils.hpp>
#include <general_cc/diis.hpp>
#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>
#include <Einsums/LinearAlgebra.hpp>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libqt/qt.h"

#include <list>
#include <immintrin.h>

using namespace einsums;
using namespace std;

namespace psi::general_cc {

double GeneralCC::compute_iteration_energy() const { return energy_contract(); }

double GeneralCC::compute_correction_energy() const { return 0; }

double GeneralCC::compute_energy() {
    printf("The MXCSR register is %x\n", _mm_getcsr());
    double prev_energy = 0, energy = 0;
    int cycles = 0;

    std::vector<einsums::DiskTensor<double, 4>> residuals;
    
    

    residuals.emplace_back(temp_file_, "/t1_residual", nvirt_, nocc_, 1, 1);

    for (size_t i = 0; i < tn_files_.size(); i++) {
        size_t num_It = binomial_coefficient(nocc_, i + 2);
        size_t num_At = binomial_coefficient(nvirt_, i + 2);
        residuals.emplace_back(tn_files_[i], "/residual", num_At, num_It, 1, 1);
    }

    std::shared_ptr<DIISMethod<einsums::Tensor<double, 2>>> diis_t1{nullptr}, diis_t2{nullptr};
    std::shared_ptr<DIISMethod<einsums::Tensor<double, 2>, einsums::Tensor<double, 2>>> diis_both{nullptr};

    std::shared_ptr<einsums::Tensor<double, 2>> prev_t1{nullptr}, prev_t2{nullptr};
    if (t1_amps_) {
        prev_t1 = std::make_shared<einsums::Tensor<double, 2>>("previous t1", nvirt_, nocc_);
        prev_t1->zero();
    }
    prev_t2 = std::make_shared<einsums::Tensor<double, 2>>("previous t2", tn_amps_[0]->dim(0), tn_amps_[0]->dim(1));
    prev_t2->zero();

    if (t1_amps_ != nullptr && tn_amps_.size() > 0 && diis_t1_ && diis_t2_ && diis_vectors_ > 0) {
        diis_both =
            std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>, einsums::Tensor<double, 2>>>(diis_vectors_, 1);

    } else if (t1_amps_ != nullptr && diis_t1_ && diis_vectors_ > 0) {
        diis_t1 = std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>>>(diis_vectors_, 1);
    } else if (tn_amps_.size() > 0 && diis_t2_ && diis_vectors_ > 0) {
        diis_t2 = std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>>>(diis_vectors_, 1);
    }

    outfile->Printf("Calculating MP2 energy.\n");

    energy = compute_iteration_energy();

    outfile->Printf("MP2 Energy: %.16lf\nStarting CC iterations.\n\n", energy);

    outfile->Printf(
        "Iter    Energy                  Difference              RMSD                   T1 diagnostic           \n");
    outfile->Printf(
        "-------------------------------------------------------------------------------------------------------\n");

    double rmsd = 0.0;
    do {
        prev_energy = energy;

        if (prev_t1) {
            *prev_t1 = *t1_amps_;
        }

        tensor_algebra::permute(Indices{index::a, index::i}, prev_t2.get(), Indices{index::a, index::i},
                                (*tn_amps_[0])(All, All).get());

        for (int i = 0; i < residual_expressions_.size(); i++) {
            log(3, "Contracting level %d residuals.\n", i + 1);
            zero_tensor(&(residuals[i]));

            contract(residual_expressions_[i], &(residuals[i]), i + 1, i + 1, 0, 0);
        }

        // Handle the T1 separately.
        auto residual_t1_view = residuals[0](All, All, 0, 0);

        auto const& residual_t1_tensor = residual_t1_view.get();

        if (t1_amps_) {
            log(3, "Updating t1 amplitudes\n");
#pragma omp parallel for collapse(2)
            for (size_t a = 0; a < nvirt_; a++) {
                for (size_t i = 0; i < nocc_; i++) {
                    (*t1_amps_)(a, i) =
                        residual_t1_tensor(a, i) / (mo_energies_o_->subscript(i) - mo_energies_v_->subscript(a));
                }
            }
        }

        // Update the rest of the residuals.
        for (int i = 1; i < residual_expressions_.size(); i++) {
            log(3, "Updating t%d amplitudes.\n", i + 1);
            resolvent_contract(i + 1, tn_amps_[i - 1].get(), residuals[i]);
        }

        log(3, "Calculating the energy for the current iteration.\n");
        // Update the energy. Does not depend on the T1-transformed integrals, so do this first.
        energy = compute_iteration_energy();
        log(3, "Calculating the root-mean-squared difference between the current and previous t1 and t2 amplitudes.\n");

        auto t2_view = (*tn_amps_[0])(All, All);
        auto& t2_amps = t2_view.get();

        *prev_t2 -= t2_amps;

        tensor_algebra::einsum(0.0, Indices{}, &rmsd, 1.0 / (prev_t2->dim(0) * prev_t2->dim(1)),
                               Indices{index::A, index::I}, *prev_t2, Indices{index::A, index::I}, *prev_t2);

        if (t1_amps_) {
            *prev_t1 -= *t1_amps_;

            tensor_algebra::einsum(1.0, Indices{}, &rmsd, 1.0 / (prev_t1->dim(0) * prev_t1->dim(1)),
                                   Indices{index::A, index::I}, *prev_t1, Indices{index::A, index::I}, *prev_t1);
        }

        rmsd = std::sqrt(rmsd);

        outfile->Printf("%5d   %.16lf    %16le    %.16le    %.16lf\n", cycles, energy, energy - prev_energy, rmsd,
                        t1_diagnostic());

        if (diis_both != nullptr) {
            log(3, "Extrapolating using DIIS with the t1 and t2 amplitudes.\n");
            diis_both->add_vector(*t1_amps_, t2_amps, *prev_t1, *prev_t2);
            diis_both->compute_vector(*t1_amps_, t2_amps);
        } else if (diis_t1 != nullptr) {
            log(3, "Extrapolating using DIIS with the t1 amplitudes.\n");
            diis_t1->add_vector(*t1_amps_, *prev_t1);
            diis_t1->compute_vector(*t1_amps_);
        } else if (diis_t2 != nullptr) {
            log(3, "Extrapolating using DIIS with the t2 amplitudes.\n");
            diis_t2->add_vector(t2_amps, *prev_t2);
            diis_t2->compute_vector(t2_amps);
        }

        if (t1_transformed_ && t1_amps_) {
            log(3, "T1-transforming with new amplitudes.\n");
            t1_transform();
        }
        log(3, "Finished iteration.\n");

        cycles++;
    } while (cycles < max_iter_ && (std::abs(energy - prev_energy) > e_conv_ || rmsd > r_conv_));

    print_t_amps();

    if (std::abs(energy - prev_energy) > e_conv_ || rmsd > r_conv_) {
        throw std::runtime_error("General CC iterations did not converge!");
    }

    outfile->Printf("Energy converged!\nCC Correlation Energy: %.16lf\nCC Total Energy: %.16lf\n", energy,
                    energy + energy_);
    outfile->Printf("T1 diagnostic: %.16lf\n", t1_diagnostic());
    outfile->Printf("D1 diagnostic: %.16lf\n", d1_diagnostic());
    outfile->Printf("D2 diagnostic: %.16lf\n", d2_diagnostic());
    cc_energy_ = energy;
    this->energy_ = energy + this->energy_;

    return energy;
}

double GeneralCC::t1_diagnostic() const {
    double out = 0;

    if (t1_amps_) {
        tensor_algebra::einsum(0.0, Indices{}, &out, 1.0 / (2 * nocc_), Indices{index::a, index::i}, *t1_amps_,
                               Indices{index::a, index::i}, *t1_amps_);
    }

    return std::sqrt(std::abs(out));
}

double GeneralCC::d1_diagnostic() const {
    double out = 0;

    if (t1_amps_) {
        einsums::Tensor<double, 2> temp{"temp", nocc_, nocc_};

        tensor_algebra::einsum(Indices{index::i, index::j}, &temp, Indices{index::a, index::i}, *t1_amps_,
                               Indices{index::a, index::j}, *t1_amps_);

        einsums::Tensor<double, 1> eigvals{"eigenvalues", nocc_};

        linear_algebra::syev(&temp, &eigvals);

        for (int i = 0; i < nocc_; i++) {
            if (std::abs(eigvals(i)) > out) {
                out = std::abs(eigvals(i));
            }
        }
    }

    return std::sqrt(out);
}

double GeneralCC::d2_diagnostic() const {
    double out = 0.0;

    if (tn_amps_.size() > 0) {
        einsums::Tensor<double, 2> occ{"occupied", nocc_, nocc_}, virt{"virtual", nvirt_, nvirt_};

        auto [L_mult, L_index] = get_product_table(1, 1, nocc_);
        auto [D_mult, D_index] = get_product_table(1, 1, nvirt_);
        size_t B_num = (nvirt_ * (nvirt_ - 1)) / 2, J_num = (nocc_ * (nocc_ - 1)) / 2;

        Tensor<double, 2> temp1{"temp1", B_num, nocc_}, temp2{"temp2", nvirt_, J_num};
        Tensor<double, 3> temp3{"temp3", nocc_, B_num, nocc_}, temp4{"temp4", nvirt_, nvirt_, J_num};

        occ.zero();
        auto tn_view = (*tn_amps_[0])(All, All);
        auto& tn_tensor = tn_view.get();

        for (size_t i = 0; i < nocc_; i++) {
            for (size_t k = 0; k < nocc_; k++) {
                if (L_mult(k, i) == 0) {
                    continue;
                }

                for (size_t B = 0; B < B_num; B++) {
                    temp1(B, k) = L_mult(k, i) * tn_tensor(B, L_index(k, i));
                }
            }

            for (size_t j = 0; j < nocc_; j++) {
                for (size_t B = 0; B < B_num; B++) {
                    for (size_t k = 0; k < nocc_; k++) {
                        if (L_mult(j, k) == 0) {
                            continue;
                        }
                        temp3(j, B, k) = L_mult(j, k) * tn_tensor(B, L_index(j, k));
                    }
                }
            }

            auto occ_view = occ(i, All);

            tensor_algebra::einsum(1.0, Indices{index::j}, &occ_view, 1.0, Indices{index::j, index::B, index::k}, temp3,
                                   Indices{index::B, index::k}, temp1);
        }

        for (size_t a = 0; a < nvirt_; a++) {
            for (size_t c = 0; c < nvirt_; c++) {
                if (D_mult(c, a) == 0) {
                    continue;
                }

                for (size_t J = 0; J < J_num; J++) {
                    temp2(c, J) = D_mult(c, a) * tn_tensor(D_index(c, a), J);
                }
            }

            for (size_t b = 0; b < nvirt_; b++) {
                for (size_t J = 0; J < J_num; J++) {
                    for (size_t c = 0; c < nvirt_; c++) {
                        if (D_mult(b, c) == 0) {
                            continue;
                        }
                        temp4(b, c, J) = D_mult(b, c) * tn_tensor(D_index(b, c), J);
                    }
                }
            }

            auto virt_view = virt(a, All);
            tensor_algebra::einsum(1.0, Indices{index::b}, &virt_view, 1.0, Indices{index::b, index::c, index::J},
                                   temp4, Indices{index::c, index::J}, temp2);
        }

        Tensor<double, 1> occ_evals{"occupied eigenvalues", nocc_}, virt_evals{"virtual eigenvalues", nvirt_};

        linear_algebra::syev(&occ, &occ_evals);
        linear_algebra::syev(&virt, &virt_evals);

        for (int i = 0; i < nocc_; i++) {
            if (std::abs(occ_evals(i)) > out) {
                out = std::abs(occ_evals(i));
            }
        }

        for (int a = 0; a < nvirt_; a++) {
            if (std::abs(virt_evals(a)) > out) {
                out = std::abs(virt_evals(a));
            }
        }
    }

    return std::sqrt(out);
}

}  // namespace psi::general_cc
