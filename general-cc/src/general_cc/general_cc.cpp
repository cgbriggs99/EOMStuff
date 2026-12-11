/*
 * general_cc.cpp
 *
 *  Created on: Jul 9, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/tei_transform.hpp>
#include <general_cc/orbit-string.hpp>
#include <general_cc/max_n_values.hpp>
#include <general_cc/utils.hpp>
#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/vector.h"
#include "psi4/libqt/qt.h"

#include <format>

using namespace einsums;
using namespace std;

namespace psi::general_cc {

GeneralCC::GeneralCC(diagram::Theory theory, SharedWavefunction ref_wfn, Options& options)
    : Wavefunction(ref_wfn, options) {
    this->theory_ = theory;

    options.set_current_module("GENERAL_CC");
    max_iter_ = options.get_int("MAXITER");
    e_conv_ = options.get_double("E_CONVERGENCE");
    print_ = options.get_int("PRINT");
    diis_t1_ = options.get_bool("DIIS_T1");
    diis_t2_ = options.get_bool("DIIS_T2");
    diis_vectors_ = options.get_int("DIIS_VECTORS");
    amps_print_ = options.get_int("NUM_AMPS_PRINT");
    r_conv_ = options.get_double("R_CONVERGENCE");

    log(2, "Allocating tensors.\n");
    Ca_ = std::make_shared<Tensor<double, 2>>("Alpha orbitals", ref_wfn->nmo(), ref_wfn->nmo());
    Fa_ = std::make_shared<Tensor<double, 2>>("Alpha Fock matrix", ref_wfn->nmo(), ref_wfn->nmo());
    mo_energies_a_ = std::make_shared<Tensor<double, 1>>("Alpha MO energies", ref_wfn->nmo());

    log(2, "Copying tensors.\n");
    psi::timer_on("Copying tensors.");
    TensorView<double, 2> psi_Ca_view(reinterpret_cast<double*>(ref_wfn->Ca()->get_pointer()), Dim{nmo(), nmo()});

    *Ca_ = psi_Ca_view;

    TensorView<double, 2> psi_Fa_view(reinterpret_cast<double*>(ref_wfn->Fa()->get_pointer()), Dim{nmo(), nmo()});

    *Fa_ = psi_Fa_view;

    TensorView<double, 1> psi_moa_view(reinterpret_cast<double*>(ref_wfn->epsilon_a()->pointer()), Dim{nmo()});

    *mo_energies_a_ = psi_moa_view;

    std::string reference = to_upper(options.get_str("REFERENCE"));

    if (reference == "RHF") {
        Cb_ = Ca_;
        Fb_ = Fa_;
        mo_energies_b_ = mo_energies_a_;
    } else {
        Cb_ = std::make_shared<Tensor<double, 2>>("Beta orbitals", ref_wfn->nmo(), ref_wfn->nmo());
        Fb_ = std::make_shared<Tensor<double, 2>>("Beta Fock matrix", ref_wfn->nmo(), ref_wfn->nmo());
        mo_energies_b_ = std::make_shared<Tensor<double, 1>>("Beta MO energies", ref_wfn->nmo());

        TensorView<double, 2> psi_Cb_view(reinterpret_cast<double*>(ref_wfn->Cb()->get_pointer()), Dim{nmo(), nmo()});

        *Cb_ = psi_Cb_view;

        TensorView<double, 2> psi_Fb_view(reinterpret_cast<double*>(ref_wfn->Fb()->get_pointer()), Dim{nmo(), nmo()});

        *Fb_ = psi_Fb_view;

        TensorView<double, 1> psi_mob_view(reinterpret_cast<double*>(ref_wfn->epsilon_b()->pointer()), Dim{nmo()});

        *mo_energies_b_ = psi_mob_view;
    }

    if (reference == "RHF" || reference == "UHF") {
        canonical_ = true;
    } else {
        canonical_ = false;
    }
    std::string cc_type = to_upper(options.get_str("CC_TYPE"));
    if (cc_type == "DF") {
        integral_type_ = DENSITY_FITTED;
    } else {
        integral_type_ = FULL;
    }

    nocc_ = nalpha() + nbeta();
    nvirt_ = 2 * nmo() - nalpha() - nbeta();
    navirt_ = nmo() - nalpha();
    nbvirt_ = nmo() - nbeta();

    mo_energies_o_ = std::make_shared<Tensor<double, 1>>("Occupied MO energies", nocc_);

    for (int i = 0; i < nalpha(); i++) {
        mo_energies_o_->subscript(i) = mo_energies_a_->subscript(i);
    }

    for (int i = 0; i < nbeta(); i++) {
        mo_energies_o_->subscript(i + nalpha()) = mo_energies_b_->subscript(i);
    }

    mo_energies_v_ = std::make_shared<Tensor<double, 1>>("Virtual MO energies", nvirt_);

    for (int i = 0; i < navirt_; i++) {
        mo_energies_v_->subscript(i) = mo_energies_a_->subscript(i + nalpha());
    }

    for (int i = 0; i < nbvirt_; i++) {
        mo_energies_v_->subscript(i + navirt_) = mo_energies_b_->subscript(i + nbeta());
    }

    psi::timer_off("Copying tensors.");

    fock_ao_to_so();

    log(1, "Generating diagrams...\n");
    psi::timer_on("Generating diagrams.");

    std::shared_ptr<diagram::ResidualBuilder> builder;

    switch (theory.get_type()) {
        case diagram::Theory::FULL:
            builder = std::make_shared<diagram::CCBuilder>();
            break;
        case diagram::Theory::PERTURB:
            builder = std::make_shared<diagram::CCnBuilder>();
            break;
        case diagram::Theory::BRACKET:
        case diagram::Theory::PARENTHESIS:
            builder = std::make_shared<diagram::CCparenBuilder>();
            break;
        case diagram::Theory::LINEAR:
            builder = std::make_shared<diagram::LinCCBuilder>();
            break;
    }

    energy_expression_ = builder->compute_residual(0, theory.get_level(), theory.do_skip_singles(), canonical_);

    // Parse the energy expression.
    for (auto const& diagram : energy_expression_) {
        if (diagram.get(1) == diagram::triplet{1, 2, 1}) {
            if (diagram.get_interaction() == diagram::Interaction::Fia) {
                energy_fia_ = true;
            } else if (diagram.get_interaction() == diagram::Interaction::Wijab) {
                energy_t1_ = true;
            }
        }
    }

    t1_transformed_ = options.get_bool("T1_TRANSFORM");

    residual_expressions_ = std::vector<diagram::FactoredDiagram>(theory.get_level());

    constexpr char true_str[] = "TRUE", false_str[] = "FALSE";

    outfile->Printf("Options:\n");
    outfile->Printf("PRINT:         %d\n", print_);
    outfile->Printf("METHOD:        %s\n", options.get_str("METHOD").c_str());
    outfile->Printf("MAXITERS:      %d\n", max_iter_);
    outfile->Printf("E_CONVERGENCE: %le\n", e_conv_);
    outfile->Printf("R_CONVERGENCE: %le\n", r_conv_);
    outfile->Printf("T1_TRANSFORM:  %s\n", (options.get_bool("T1_TRANSFORM")) ? true_str : false_str);
    outfile->Printf("SCF Reference: %s\n", options.get_str("REFERENCE").c_str());
    outfile->Printf("DIIS_VECTORS:  %d\n", diis_vectors_);
    outfile->Printf("DIIS_T1:       %s\n", (diis_t1_) ? true_str : false_str);
    outfile->Printf("DIIS_T2:       %s\n", (diis_t2_) ? true_str : false_str);
    outfile->Printf("NUM_AMPS_PRINT %d\n\n", amps_print_);

    outfile->Printf("Variables:\n");
    outfile->Printf("Occupied orbitals:             %d\n", nocc_);
    outfile->Printf("Virtual orbitals:              %d\n", nvirt_);
    outfile->Printf("SCF energy:                    %.16lf\n", energy_);
    outfile->Printf("Actually T1 transformed:       %s\n", (t1_transformed_) ? true_str : false_str);
    outfile->Printf("Include Fia Tia term:          %s\n", (energy_fia_) ? true_str : false_str);
    outfile->Printf("Include <ij||ab> Tia Tjb term: %s\n", (energy_t1_) ? true_str : false_str);
    outfile->Printf("Method is canonical:           %s\n", (canonical_) ? true_str : false_str);
    outfile->Printf("Theory level:                  %d\n", theory.get_level());
    outfile->Printf("Theory type:                   ");

    switch (theory.get_type()) {
        case diagram::Theory::FULL:
            outfile->Printf("Full CC\n\n");
            break;
        case diagram::Theory::PERTURB:
            outfile->Printf("Perturbative CC\n\n");
            break;
        case diagram::Theory::PARENTHESIS:
            outfile->Printf("Parenthesis correction\n\n");
            break;
        case diagram::Theory::BRACKET:
            outfile->Printf("Bracket correction\n\n");
            break;
        case diagram::Theory::LINEAR:
            outfile->Printf("Linear CC\n\n");
            break;
    }

    log(2, "Reserving files...\n");

    switch (theory.get_type()) {
        case diagram::Theory::FULL:
        case diagram::Theory::LINEAR:
            tn_files_.reserve(theory.get_level() - 1);
            tn_amps_.reserve(theory.get_level() - 1);
            break;
        case diagram::Theory::BRACKET:
        case diagram::Theory::PARENTHESIS:
        case diagram::Theory::PERTURB:
            tn_files_.reserve(theory.get_level() - 2);
            tn_amps_.reserve(theory.get_level() - 2);
            break;
    }

    tei_ao_to_antisym_so(this->mintshelper());

    temp_file_ = h5::create("general_cc.intermediate.h5", H5F_ACC_TRUNC);

    log(2, "Reserving tensors in files...\n");
    log(2, "Unfactored equations:\n");
    if (!theory.do_skip_singles()) {
        auto unfactored =
            builder->compute_residual(1, theory.get_level(), t1_transformed_, !t1_transformed_ && canonical_);

        if (print_ >= 2) {
            bool first = true;
            outfile->Printf("R1 = ");
            int term_num = 0;
            for (auto const& term : unfactored) {
                int den = term.factor_denominator();
                if (!first && den > 0) {
                    outfile->Printf(" + ");
                } else {
                    first = false;
                }

                outfile->Printf(term.to_string_latex().c_str());
                term_num++;
                if (term_num % 4 == 0) {
                    outfile->Printf("\\\\\n");
                }
            }
            outfile->Printf("\n");
        }

        residual_expressions_[0] = diagram::FactoredDiagram(unfactored);

        if (residual_expressions_[0].get_branches().size() != 0 || residual_expressions_[0].get_leaves().size() != 0) {
            t1_amps_ = make_shared<einsums::Tensor<double, 2>>("T1 amplitudes", nvirt_, nocc_);
        }
    }

    tn_files_.reserve(theory.get_level() - 1);
    tn_amps_.reserve(theory.get_level() - 1);
    for (int i = 0; i < theory.get_level() - 1; i++) {
        auto tn_name = fmt::format("general_cc.t{}.h5", i + 2);

        auto unfactored = builder->compute_residual(
            i + 2, theory.get_level(), theory.do_skip_singles() || t1_transformed_, !t1_transformed_ && canonical_);

        if (print_ >= 2) {
            bool first = true;
            int term_num = 0;
            outfile->Printf("R%d = ", i + 2);
            for (auto const& term : unfactored) {
                int den = term.factor_denominator();
                if (!first && den > 0) {
                    outfile->Printf(" + ");
                } else {
                    first = false;
                }

                outfile->Printf(term.to_string_latex().c_str());
                term_num++;
                if (term_num % 3 == 0) {
                    outfile->Printf("\\\\\n");
                }
            }
            outfile->Printf("\n");
        }
        residual_expressions_[i + 1] = diagram::FactoredDiagram(unfactored);
        //        switch (theory.get_type()) {
        //            case diagram::Theory::FULL:
        //            case diagram::Theory::LINEAR:
        tn_files_.push_back(h5::create(tn_name, H5F_ACC_TRUNC));
        size_t ab = binomial_coefficient(nvirt_, i + 2), ij = binomial_coefficient(nocc_, i + 2);
        log(2, "Creating tensor with dimensions %zu by %zu\n", ab, ij);
        tn_amps_.push_back(std::make_shared<DiskTensor<double, 2>>(tn_files_[i], "/amplitudes", ab, ij));
        zero_tensor(tn_amps_[i].get());

        //                break;
        //            case diagram::Theory::PERTURB:
        //            case diagram::Theory::BRACKET:
        //            case diagram::Theory::PARENTHESIS:
        //                if (i != theory.get_level() - 1) {
        //                    tn_files_.push_back(h5::create(tn_name, H5F_ACC_TRUNC));
        //                    tn_amps_.push_back(std::make_shared<DiskTensor<double, 2>>(
        //                        tn_files_[i - 2], "/amplitudes",
        //                        binomial_coefficient(nvirt_, i + 2),
        //                        binomial_coefficient(nocc_, i + 2)));
        //                }
        //                break;
        //        }
    }

    outfile->Printf("Setting initial guess.\n");
    psi::timer_on("Initial guess");

    if (t1_amps_) {
        if (F_ai_) {
            for (size_t a = 0; a < nvirt_; a++) {
                for (size_t i = 0; i < nocc_; i++) {
                    t1_amps_->operator()(a, i) =
                        F_ia_->operator()(a, i) / (mo_energies_o_->operator()(i) - mo_energies_v_->operator()(a));
                }
            }
        } else {
            t1_amps_->zero();
        }
    }

    if (integral_type_ == FULL) {
#pragma omp parallel for collapse(2)
        for (size_t a = 0; a < nvirt_; a++) {
            for (size_t b = 0; b < nvirt_; b++) {
                if (b >= a) {
                    continue;
                }
                const size_t ab = (a * (a - 1)) / 2 + b;
                auto t2_view = (*tn_amps_[0])(ab, All);
                auto& t2_tensor = t2_view.get();

                auto W_view = (*integrals_.full->W_ab_ij_x_x)(ab, All);

                for (size_t i = 0; i < nocc_; i++) {
                    for (size_t j = 0; j < i; j++) {
                        size_t ij = (i * (i - 1)) / 2 + j;
                        t2_tensor(ij) = W_view(ij) / (mo_energies_o_->operator()(i) + mo_energies_o_->operator()(j) -
                                                      mo_energies_v_->operator()(a) - mo_energies_v_->operator()(b));
                    }
                }
            }
        }
    } else {
        std::vector<einsums::Tensor<double, 2>> Q_list;

        Q_list.reserve(omp_get_max_threads());

        for (int i = 0; i < omp_get_max_threads(); i++) {
            Q_list.emplace_back("Q", nvirt_, nvirt_);
        }

#pragma omp parallel for collapse(2)
        for (size_t i = 0; i < nocc_; i++) {
            for (size_t j = 0; j < nocc_; j++) {
                if (j >= i) {
                    continue;
                }
                auto& Q = Q_list[omp_get_thread_num()];

                size_t ij = (i * (i - 1)) / 2 + j;

                tensor_algebra::einsum(Indices{index::a, index::b}, &Q, Indices{index::a, index::Q},
                                       (*integrals_.df->B_aiQ)(All, i, All), Indices{index::b, index::Q},
                                       (*integrals_.df->B_aiQ)(All, j, All));

                auto t2_view = (*tn_amps_[0])(All, ij);
                auto& t2_tensor = t2_view.get();

                t2_tensor.zero();

                for (size_t a = 0, ab = 0; a < nvirt_; a++) {
                    for (size_t b = 0; b < a; b++, ab++) {
                        t2_tensor(ab) =
                            (Q(a, b) - Q(b, a)) / (mo_energies_o_->operator()(i) + mo_energies_o_->operator()(j) -
                                                   mo_energies_v_->operator()(a) - mo_energies_v_->operator()(b));
                    }
                }
            }
        }
    }

    if (print_ >= 2) {
        outfile->Printf("Factored Equations:\n");
        outfile->Printf("E = ");

        bool first = true;
        for (auto const& term : energy_expression_) {
            if (!first) {
                outfile->Printf(" + ");
            } else {
                first = false;
            }

            outfile->Printf(term.to_string_latex().c_str());
        }
        outfile->Printf("\n");

        for (int i = 0; i < residual_expressions_.size(); i++) {
            outfile->Printf("R%d = %s\n", i + 1, residual_expressions_[i].to_string_latex().c_str());
        }
    }

    psi::timer_off("Generating diagrams.");
}

GeneralCC::~GeneralCC() {
    if (integrals_.full != nullptr) {
        if (integral_type_ == FULL) {
            delete integrals_.full;
        } else {
            delete integrals_.df;
        }
    }

    if (t1_integrals_.full != nullptr) {
        if (integral_type_ == FULL) {
            delete t1_integrals_.full;
        } else {
            delete t1_integrals_.df;
        }
    }

    tn_amps_.clear();
    tn_files_.clear();
}

std::pair<einsums::Tensor<signed char, 2>, einsums::Tensor<ptrdiff_t, 2>> GeneralCC::get_product_table(int nleft,
                                                                                                       int nright,
                                                                                                       int norbs) {
    std::string base_name = fmt::format("table_{}_{}_{}", nleft, nright, norbs);

    if (std::filesystem::exists(base_name + ".indices.tensors") &&
        std::filesystem::exists(base_name + ".mults.tensor")) {
        return read_product_table(base_name);
    } else {
        auto [mults, inds] = generate_product_table(norbs, nleft, nright);

        write_product_table(mults, inds, base_name);

        return {mults, inds};
    }
}

void GeneralCC::find_loop_parameters(diagram::triplet const& amps_spec, int Ao_inds, int Io_inds, int C_inds,
                                     int K_inds, int* At_inds, int* It_inds, int* B_inds, int* J_inds, size_t* num_At,
                                     size_t* num_Ao, size_t* num_It, size_t* num_Io, size_t* num_B, size_t* num_J,
                                     size_t* num_C, size_t* num_K) const {
    unsigned char const num_parts = amps_spec.internal_particles();
    unsigned char const num_holes = amps_spec.internal_holes();
    unsigned int const order = amps_spec.amplitude;

    // Start with the easy things.
    if (At_inds != nullptr) {
        *At_inds = order - num_parts;
    }
    if (It_inds != nullptr) {
        *It_inds = order - num_holes;
    }

    if (B_inds != nullptr) {
        *B_inds = num_parts;
    }
    if (J_inds != nullptr) {
        *J_inds = num_holes;
    }

    unsigned short nvirt = nvirt_, nocc = nocc_;

    // Now for the sizes.
    if (num_At != nullptr) {
        *num_At = binomial_coefficient(nvirt, static_cast<unsigned short>(order - num_parts));
    }
    if (num_It != nullptr) {
        *num_It = binomial_coefficient(nocc, static_cast<unsigned short>(order - num_holes));
    }
    if (num_Ao != nullptr) {
        *num_Ao = binomial_coefficient(nvirt, static_cast<unsigned short>(Ao_inds));
    }
    if (num_Io != nullptr) {
        *num_Io = binomial_coefficient(nocc, static_cast<unsigned short>(Io_inds));
    }
    if (num_B != nullptr) {
        *num_B = binomial_coefficient(nvirt, static_cast<unsigned short>(num_parts));
    }
    if (num_J != nullptr) {
        *num_J = binomial_coefficient(nocc, static_cast<unsigned short>(num_holes));
    }
    if (num_C != nullptr) {
        *num_C = binomial_coefficient(nvirt, static_cast<unsigned short>(C_inds));
    }
    if (num_K != nullptr) {
        *num_K = binomial_coefficient(nocc, static_cast<unsigned short>(K_inds));
    }
}

void GeneralCC::print_t_amps() const {
    if (print_ >= 2 && amps_print_ > 0) {
        if (t1_amps_) {
            if (print_ >= 3) {
                fprintln(*outfile->stream(), *t1_amps_);
            } else {
                max_values max_amps(
                    amps_print_,
                    [](std::tuple<int, int, double> const& a, std::tuple<int, int, double> const& b) {
                        return std::abs(std::get<2>(a)) > std::abs(std::get<2>(b));
                    },
                    std::vector<std::tuple<int, int, double>>());

                for (int i = 0; i < nocc_; i++) {
                    for (int a = 0; a < nvirt_; a++) {
                        max_amps.emplace(a, i, (*t1_amps_)(a, i));
                    }
                }

                outfile->Printf("Maximum T1 Amplitudes:\n");

                for (auto const& [a, i, val] : max_amps) {
                    outfile->Printf("I: %4d, A: %4d, Value: %.16lf\n", i, a, val);
                }
                outfile->Printf("\n");
            }
        }

        for (int i = 2; i <= std::min(print_, tn_amps_.size() + 1); i++) {
            max_values max_amps(
                amps_print_,
                [](std::tuple<size_t, size_t, double> const& a, std::tuple<size_t, size_t, double> const& b) {
                    return std::abs(std::get<2>(a)) > std::abs(std::get<2>(b));
                },
                std::vector<std::tuple<size_t, size_t, double>>());

            const size_t num_A = (*tn_amps_[i - 2]).dim(0);
            const size_t num_I = (*tn_amps_[i - 2]).dim(1);

            size_t A_blocks = num_A / default_block_size;
            size_t I_blocks = num_I / default_block_size;
            size_t A_rem = num_A % default_block_size;
            size_t I_rem = num_I % default_block_size;

            for (size_t A_block = 0; A_block < A_blocks; A_block++) {
                for (size_t I_block = 0; I_block < I_blocks; I_block++) {
                    auto view =
                        (*tn_amps_[i - 2])(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                                           Range{I_block * default_block_size, (I_block + 1) * default_block_size});
                    auto const& tensor = view.get();

                    for (size_t A = 0; A < default_block_size; A++) {
                        for (size_t I = 0; I < default_block_size; I++) {
                            if (max_amps.size() < max_amps.max_size() ||
                                std::abs(tensor(A, I)) > std::abs(std::get<2>(max_amps.bottom()))) {
                                max_amps.emplace(A + A_block * default_block_size, I + I_block * default_block_size,
                                                 tensor(A, I));
                            }
                        }
                    }
                }

                auto view =
                    (*tn_amps_[i - 2])(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                                       Range{I_blocks * default_block_size, I_blocks * default_block_size + I_rem});
                auto const& tensor = view.get();

                for (size_t A = 0; A < default_block_size; A++) {
                    for (size_t I = 0; I < I_rem; I++) {
                        if (max_amps.size() < max_amps.max_size() ||
                            std::abs(tensor(A, I)) > std::abs(std::get<2>(max_amps.bottom()))) {
                            max_amps.emplace(A + A_block * default_block_size, I + I_blocks * default_block_size,
                                             tensor(A, I));
                        }
                    }
                }
            }

            for (size_t I_block = 0; I_block < I_blocks; I_block++) {
                auto view =
                    (*tn_amps_[i - 2])(Range{A_blocks * default_block_size, A_blocks * default_block_size + A_rem},
                                       Range{I_block * default_block_size, (I_block + 1) * default_block_size});
                auto const& tensor = view.get();

                for (size_t A = 0; A < A_rem; A++) {
                    for (size_t I = 0; I < default_block_size; I++) {
                        if (max_amps.size() < max_amps.max_size() ||
                            std::abs(tensor(A, I)) > std::abs(std::get<2>(max_amps.bottom()))) {
                            max_amps.emplace(A + A_blocks * default_block_size, I + I_block * default_block_size,
                                             tensor(A, I));
                        }
                    }
                }
            }

            auto view = (*tn_amps_[i - 2])(Range{A_blocks * default_block_size, A_blocks * default_block_size + A_rem},
                                           Range{I_blocks * default_block_size, I_blocks * default_block_size + I_rem});
            auto const& tensor = view.get();

            for (size_t A = 0; A < A_rem; A++) {
                for (size_t I = 0; I < I_rem; I++) {
                    if (max_amps.size() < max_amps.max_size() ||
                        std::abs(tensor(A, I)) > std::abs(std::get<2>(max_amps.bottom()))) {
                        max_amps.emplace(A + A_blocks * default_block_size, I + I_blocks * default_block_size,
                                         tensor(A, I));
                    }
                }
            }
            outfile->Printf("Maximum T%d Amplitudes\n", i);

            for (auto const& [A, I, val] : max_amps) {
                outfile->Printf("I: (");
                OrbitString I_string(I, i, nocc_, OrbitString::ALPHA);
                OrbitString A_string(A, i, nvirt_, OrbitString::ALPHA);

                for (int j = 0; j < i - 1; j++) {
                    outfile->Printf("%4d, ", I_string[j]);
                }
                outfile->Printf("%4d) A: (", I_string[i - 1]);
                for (int j = 0; j < i - 1; j++) {
                    outfile->Printf("%4d, ", A_string[j]);
                }
                outfile->Printf("%4d) Value: %.16lf\n", A_string[i - 1], val);
            }
        }
        outfile->Printf("\n");
    }
}

size_t GeneralCC::memory_estimate() const {
    size_t t1_memory = nocc_ * nvirt_;
    size_t Wabij_estimate = ((nocc_ * (nocc_ - 1)) / 2) * ((nvirt_ * (nvirt_ - 1)) / 2);
    size_t Wabcd_estimate = ((nvirt_ * (nvirt_ + -1)) / 2) * ((nvirt_ * (nvirt_ - 1)) / 2);
    size_t Wijkl_estimate = ((nocc_ * (nocc_ - 1)) / 2) * ((nocc_ * (nocc_ - 1)) / 2);
    size_t Wijab_estimate = Wabij_estimate;
    size_t Wabci_estimate = ((nvirt_ * (nvirt_ - 1)) / 2) * nvirt_ * nocc_;
    size_t Wiajk_estimate = ((nocc_ * (nocc_ - 1)) / 2) * nocc_ * nvirt_;
    size_t Waibc_estimate = Wabci_estimate;
    size_t Wijka_estimate = Wiajk_estimate;
    size_t Waijb_estimate = nocc_ * nocc_ * nvirt_ * nvirt_;

    return t1_memory + Wabij_estimate + Wabcd_estimate + Wijkl_estimate + Wijab_estimate + Wabci_estimate +
           Wiajk_estimate + Waibc_estimate + Wijka_estimate + Waijb_estimate;
}

}  // namespace psi::general_cc
