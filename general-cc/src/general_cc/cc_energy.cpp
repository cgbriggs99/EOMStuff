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

#include <list>

using namespace einsums;
using namespace std;

namespace psi::general_cc {

double GeneralCC::compute_iteration_energy() const { return energy_contract(); }

double GeneralCC::compute_correction_energy() const { return 0; }

void GeneralCC::print_spin_adapted(einsums::DiskTensor<double, 2> const& t2) {
    einsums::Tensor<double, 4> out{"Spin-adapted t2", nalpha(), nalpha(), navirt_, navirt_};

    out.zero();

    auto t2_view = t2(All, All);
    auto& t2_tensor = t2_view.get();

    for (int i = 0; i < out.dim(0); i++) {
        for (int j = 0; j < out.dim(1); j++) {
            for (int a = 0; a < out.dim(2); a++) {
                for (int b = 0; b < out.dim(3); b++) {
                    size_t same_ij = (i < j) ? (j * (j - 1)) / 2 + i : (i * (i - 1)) / 2 + j;
                    size_t same_ab = (a < b) ? (b * (b - 1)) / 2 + a : (a * (a - 1)) / 2 + b;
                    size_t diff_ij = ((j + nalpha()) * (j + nalpha() - 1)) / 2 + i;
                    size_t diff_ji = ((i + nalpha()) * (i + nalpha() - 1)) / 2 + j;
                    size_t diff_ab = ((b + navirt_) * (b + navirt_ - 1)) / 2 + a;
                    double mult = 1.0;

                    if (i > j) {
                        mult = -mult;
                    }
                    if (a > b) {
                        mult = -mult;
                    }
                    out(i, j, a, b) = (3 * mult * t2_tensor(same_ab, same_ij) + 4 * t2_tensor(diff_ab, diff_ij) +
                                       2 * t2_tensor(diff_ab, diff_ji)) /
                                      6;
                }
            }
        }
    }

    fprintln(*outfile->stream(), out);
}

double GeneralCC::compute_energy() {
    double prev_energy = 0, energy = 0;
    int cycles = 0;

    std::vector<einsums::DiskTensor<double, 4>> residuals;

    {
        detail::binomial_storage_type dynamic_data;

        residuals.emplace_back(temp_file_, "/residuals/t1", nvirt_, nocc_, 1, 1);

        for (size_t i = 0; i < tn_files_.size(); i++) {
            size_t num_It = binomial_coefficient_driver(nocc_, i + 2, &dynamic_data);
            size_t num_At = binomial_coefficient_driver(nvirt_, i + 2, &dynamic_data);
            residuals.emplace_back(tn_files_[i], "/residuals/residual", num_At, num_It, 1, 1);
        }
    }

    std::shared_ptr<DIISMethod<einsums::Tensor<double, 2>>> diis_t1{nullptr}, diis_t2{nullptr};
    std::shared_ptr<DIISMethod<einsums::Tensor<double, 2>, einsums::Tensor<double, 2>>> diis_both{nullptr};

    std::shared_ptr<einsums::Tensor<double, 2>> prev_t1{nullptr}, prev_t2{nullptr};

    if (t1_amps_ != nullptr && tn_amps_.size() > 0 && diis_t1_ && diis_t2_ && diis_vectors_ > 0) {
        diis_both =
            std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>, einsums::Tensor<double, 2>>>(diis_vectors_, 1);
        prev_t1 = std::make_shared<einsums::Tensor<double, 2>>("previous t1", nvirt_, nocc_);
        prev_t2 = std::make_shared<einsums::Tensor<double, 2>>("previous t2", tn_amps_[0]->dim(0), tn_amps_[0]->dim(1));
        prev_t1->zero();
        prev_t2->zero();
    } else if (t1_amps_ != nullptr && diis_t1_ && diis_vectors_ > 0) {
        diis_t1 = std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>>>(diis_vectors_, 1);
        prev_t1 = std::make_shared<einsums::Tensor<double, 2>>("previous t1", nvirt_, nocc_);
        prev_t1->zero();
    } else if (tn_amps_.size() > 0 && diis_t2_ && diis_vectors_ > 0) {
        diis_t2 = std::make_shared<CombinedDIIS<einsums::Tensor<double, 2>>>(diis_vectors_, 1);
        prev_t2 = std::make_shared<einsums::Tensor<double, 2>>("previous t2", tn_amps_[0]->dim(0), tn_amps_[0]->dim(1));
        prev_t2->zero();
    }

    outfile->Printf("Calculating MP2 energy.\n");

    energy = compute_iteration_energy();

    outfile->Printf("MP2 Energy: %.16lf\nStarting CC iterations.\n\n", energy);

    outfile->Printf("Iter    Energy                  Difference              T1 diagnostic           \n");
    outfile->Printf("--------------------------------------------------------------------------------\n");

    do {
        prev_energy = energy;

        if (prev_t1) {
            *prev_t1 = *t1_amps_;
        }

        if (prev_t2) {
            tensor_algebra::permute(Indices{index::a, index::i}, prev_t2.get(), Indices{index::a, index::i},
                                    (*tn_amps_[0])(All, All).get());
        }

        for (int i = 0; i < residual_expressions_.size(); i++) {
            log(3, "Contracting level %d residuals.\n", i + 1);
            zero_tensor(&(residuals[i]));

            fprintln(*outfile->stream(), residuals[i](All, All).get());
            contract(residual_expressions_[i], &(residuals[i]), i + 1, i + 1, 0, 0);
        }

        // Handle the T1 separately.
        auto residual_t1_view = residuals[0](All, All, 0, 0);

        auto const& residual_t1_tensor = residual_t1_view.get();

        if (t1_amps_) {
            log(3, "Updating t1 amplitudes\n");
#pragma omp parallel for collapse(2)
            for (size_t i = 0; i < nocc_; i++) {
                for (size_t a = 0; a < nvirt_; a++) {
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

        print_spin_adapted(*tn_amps_[0]);

        log(3, "Calculating the energy for the current iteration.\n");
        // Update the energy. Does not depend on the T1-transformed integrals, so do this first.
        energy = compute_iteration_energy();

        outfile->Printf("%5d   %.16lf    %16le    %.16lf\n", cycles, energy, energy - prev_energy, t1_diagnostic());

        if (diis_both != nullptr) {
            log(3, "Extrapolating using DIIS with the t1 and t2 amplitudes.\n");
            *prev_t1 -= *t1_amps_;
            auto t2_view = (*tn_amps_[0])(All, All);
            auto& t2_amps = t2_view.get();
            *prev_t2 -= t2_amps;
            diis_both->add_vector(*t1_amps_, t2_amps, *prev_t1, *prev_t2);
            diis_both->compute_vector(*t1_amps_, t2_amps);
        } else if (diis_t1 != nullptr) {
            log(3, "Extrapolating using DIIS with the t1 amplitudes.\n");
            *prev_t1 -= *t1_amps_;
            diis_t1->add_vector(*t1_amps_, *prev_t1);
            diis_t1->compute_vector(*t1_amps_);
        } else if (diis_t2 != nullptr) {
            log(3, "Extrapolating using DIIS with the t2 amplitudes.\n");
            auto t2_view = (*tn_amps_[0])(All, All);
            auto& t2_amps = t2_view.get();
            *prev_t2 -= t2_amps;
            diis_t2->add_vector(t2_amps, *prev_t2);
            diis_t2->compute_vector(t2_amps);
        }

        if (t1_transformed_ && t1_amps_) {
            log(3, "T1-transforming with new amplitudes.\n");
            t1_transform();
        }
        log(3, "Finished iteration.\n");

        cycles++;
    } while (cycles < max_iter_ && std::abs(energy - prev_energy) > e_conv_);

    if (std::abs(energy - prev_energy) > e_conv_) {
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

    return std::sqrt(out / 2);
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

            tensor_algebra::einsum(1.0, Indices{index::j}, &occ_view, 2.0, Indices{index::j, index::B, index::k}, temp3,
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
            tensor_algebra::einsum(1.0, Indices{index::b}, &virt_view, 2.0, Indices{index::b, index::c, index::J},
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

    return std::sqrt(out / 2);
}

}  // namespace psi::general_cc
