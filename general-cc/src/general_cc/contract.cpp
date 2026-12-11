/*
 * contract.cpp
 *
 *  Created on: Jul 13, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/tei_transform.hpp>
#include <general_cc/orbit-string.hpp>
#include <general_cc/utils.hpp>
#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libqt/qt.h"

#include <list>

using namespace einsums;
using namespace std;

namespace psi::general_cc {

void GeneralCC::resolvent_contract(int num_inds, DiskTensor<double, 2>* residual,
                                   const einsums::DiskTensor<double, 4>& intermediate) const {
    const size_t num_A = OrbitString::number_of_strings(num_inds, nvirt_),
                 num_I = OrbitString::number_of_strings(num_inds, nocc_);

    log(3, "Updating %zu by %zu amplitudes.\n", num_A, num_I);

    for (size_t A_block = 0; A_block < num_A / default_block_size; A_block++) {
        const OrbitString start_A_string{A_block * default_block_size, static_cast<unsigned short>(num_inds),
                                         static_cast<unsigned short>(nvirt_), OrbitString::ALPHA};
        if (print_ >= 3) {
            outfile->Printf("1: Updating block starting at virtual %s\n", start_A_string.to_string().c_str());
        }
        for (size_t I_block = 0; I_block < num_I / default_block_size; I_block++) {
            auto res_view = (*residual)(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                                        Range{I_block * default_block_size, (I_block + 1) * default_block_size});

            auto& res_tensor = res_view.get();

            auto inter_view =
                intermediate(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                             Range{I_block * default_block_size, (I_block + 1) * default_block_size}, 0, 0);

            auto& inter_tensor = inter_view.get();

            const OrbitString start_I_string{I_block * default_block_size, static_cast<unsigned short>(num_inds),
                                             static_cast<unsigned short>(nocc_), OrbitString::ALPHA};

            if (print_ >= 3) {
                outfile->Printf("2: Updating block starting at occupied %s\n", start_I_string.to_string().c_str());
            }
            OrbitString A_string = start_A_string;
            for (size_t A = 0; A < default_block_size; A++) {
                OrbitString I_string = start_I_string;

                double virt_denom = 0;
                for (int p = 0; p < num_inds; p++) {
                    virt_denom -= mo_energies_v_->subscript(A_string[p]);
                }

                for (size_t I = 0; I < default_block_size; I++) {
                    double denom = virt_denom;

                    for (int p = 0; p < num_inds; p++) {
                        denom += mo_energies_o_->subscript(I_string[p]);
                    }

                    res_tensor(A, I) = inter_tensor(A, I) / denom;
                    if (I_string.has_next()) {
                        ++I_string;
                    }
                }
                if (A_string.has_next()) {
                    ++A_string;
                }
            }

            res_view.put();
        }

        // Handle remainder of I
        auto res_view =
            (*residual)(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                        Range{(num_I / default_block_size) * default_block_size,
                              (num_I / default_block_size) * default_block_size + num_I % default_block_size});

        auto& res_tensor = res_view.get();

        auto inter_view =
            intermediate(Range{A_block * default_block_size, (A_block + 1) * default_block_size},
                         Range{(num_I / default_block_size) * default_block_size,
                               (num_I / default_block_size) * default_block_size + num_I % default_block_size},
                         0, 0);

        auto& inter_tensor = inter_view.get();

        const OrbitString start_I_string{(num_I / default_block_size) * default_block_size,
                                         static_cast<unsigned short>(num_inds), static_cast<unsigned short>(nocc_),
                                         OrbitString::ALPHA};

        if (print_ >= 3) {
            outfile->Printf("3: Updating block starting at occupied %s\n", start_I_string.to_string().c_str());
        }
        OrbitString A_string = start_A_string;
        for (size_t A = 0; A < default_block_size; A++) {
            OrbitString I_string = start_I_string;

            double virt_denom = 0;
            for (int p = 0; p < num_inds; p++) {
                virt_denom -= mo_energies_v_->subscript(A_string[p]);
            }

            for (size_t I = 0; I < num_I % default_block_size; I++) {
                double denom = virt_denom;

                for (int p = 0; p < num_inds; p++) {
                    denom += mo_energies_o_->subscript(I_string[p]);
                }

                res_tensor(A, I) = inter_tensor(A, I) / denom;

                if (I_string.has_next()) {
                    ++I_string;
                }
            }

            if (A_string.has_next()) {
                ++A_string;
            }
        }

        res_view.put();
    }

    // Handle remainder of A
    const OrbitString start_A_string{(num_A / default_block_size) * default_block_size,
                                     static_cast<unsigned short>(num_inds), static_cast<unsigned short>(nvirt_),
                                     OrbitString::ALPHA};

    if (print_ >= 3) {
        outfile->Printf("4: Updating block starting at virtual %s\n", start_A_string.to_string().c_str());
    }
    for (size_t I_block = 0; I_block < num_I / default_block_size; I_block++) {
        auto res_view =
            (*residual)(Range{(num_A / default_block_size) * default_block_size,
                              (num_A / default_block_size) * default_block_size + num_A % default_block_size},
                        Range{I_block * default_block_size, (I_block + 1) * default_block_size});

        auto& res_tensor = res_view.get();

        auto inter_view =
            intermediate(Range{(num_A / default_block_size) * default_block_size,
                               (num_A / default_block_size) * default_block_size + num_A % default_block_size},
                         Range{I_block * default_block_size, (I_block + 1) * default_block_size}, 0, 0);

        auto& inter_tensor = inter_view.get();

        const OrbitString start_I_string{I_block * default_block_size, static_cast<unsigned short>(num_inds),
                                         static_cast<unsigned short>(nocc_), OrbitString::ALPHA};

        if (print_ >= 3) {
            outfile->Printf("5: Updating block starting at occupied %s\n", start_I_string.to_string().c_str());
        }
        OrbitString A_string = start_A_string;
        for (size_t A = 0; A < num_A % default_block_size; A++) {
            OrbitString I_string = start_I_string;

            double virt_denom = 0;
            for (int p = 0; p < num_inds; p++) {
                virt_denom -= mo_energies_v_->subscript(A_string[p]);
            }

            for (size_t I = 0; I < default_block_size; I++) {
                double denom = virt_denom;

                for (int p = 0; p < num_inds; p++) {
                    denom += mo_energies_o_->subscript(I_string[p]);
                }

                res_tensor(A, I) = inter_tensor(A, I) / denom;

                if (I_string.has_next()) {
                    ++I_string;
                }
            }

            if (A_string.has_next()) {
                ++A_string;
            }
        }

        res_view.put();
    }

    auto res_view = (*residual)(Range{(num_A / default_block_size) * default_block_size,
                                      (num_A / default_block_size) * default_block_size + num_A % default_block_size},
                                Range{(num_I / default_block_size) * default_block_size,
                                      (num_I / default_block_size) * default_block_size + num_I % default_block_size});

    auto& res_tensor = res_view.get();
    auto inter_view =
        intermediate(Range{(num_A / default_block_size) * default_block_size,
                           (num_A / default_block_size) * default_block_size + num_A % default_block_size},
                     Range{(num_I / default_block_size) * default_block_size,
                           (num_I / default_block_size) * default_block_size + num_I % default_block_size},
                     0, 0);

    auto& inter_tensor = inter_view.get();

    const OrbitString start_I_string{(num_I / default_block_size) * default_block_size,
                                     static_cast<unsigned short>(num_inds), static_cast<unsigned short>(nocc_),
                                     OrbitString::ALPHA};
    if (print_ >= 3) {
        outfile->Printf("6: Updating block starting at occupied %s\n", start_I_string.to_string().c_str());
    }
    OrbitString A_string = start_A_string;
    for (size_t A = 0; A < num_A % default_block_size; A++) {
        OrbitString I_string = start_I_string;

        double virt_denom = 0;
        for (int p = 0; p < num_inds; p++) {
            virt_denom -= mo_energies_v_->subscript(A_string[p]);
        }

        for (size_t I = 0; I < num_I % default_block_size; I++) {
            double denom = virt_denom;

            for (int p = 0; p < num_inds; p++) {
                denom += mo_energies_o_->subscript(I_string[p]);
            }

            res_tensor(A, I) = inter_tensor(A, I) / denom;

            if (I_string.has_next()) {
                ++I_string;
            }
        }

        if (A_string.has_next()) {
            ++A_string;
        }
    }

    res_view.put();
}

void GeneralCC::contract_interaction(diagram::triplet const& amps_spec, diagram::Interaction interaction,
                                     einsums::DiskTensor<double, 4>* out, int denominator) const {
    switch (interaction) {
        case diagram::Fab:
            log(4, "Contracting with Fab.\n");
            contract_Fab(amps_spec, out, denominator);
            break;
        case diagram::Fji:
            log(4, "Contracting with Fij.\n");
            contract_Fij(amps_spec, out, denominator);
            break;
        case diagram::Fia:
            log(4, "Contracting with Fia.\n");
            contract_Fia(amps_spec, out, denominator);
            break;
        case diagram::Wadbc:
            log(4, "Contracting with <ab||cd>.\n");
            contract_Wabcd(amps_spec, out, denominator);
            break;
        case diagram::Wjkil:
            log(4, "Contracting with <ij||kl>.\n");
            contract_Wijkl(amps_spec, out, denominator);
            break;
        case diagram::Wjaib:
            log(4, "Contracting with <ia||jb>.\n");
            contract_Wiajb(amps_spec, out, denominator);
            break;
        case diagram::Wicab:
            log(4, "Contracting with <ia||bc>.\n");
            contract_Wiabc(amps_spec, out, denominator);
            break;
        case diagram::Wijka:
            log(4, "Contracting with <ij||ka>.\n");
            contract_Wijka(amps_spec, out, denominator);
            break;
        case diagram::Wacib:
            log(4, "Contracting with <ab||ic>.\n");
            contract_Wabic(amps_spec, out, denominator);
            break;
        case diagram::Wjaik:
            log(4, "Contracting with <ia||jk>.\n");
            contract_Wiajk(amps_spec, out, denominator);
            break;
        case diagram::Wijab:
            log(4, "Contracting with <ij||ab>.\n");
            contract_Wijab(amps_spec, out, denominator);
            break;
        case diagram::Fai:
            log(4, "Contracting with Fai.\n");
            contract_Fai(out);
            break;
        case diagram::Wabij:
            log(4, "Contracting with <ab||ij>.\n");
            contract_Wabij(out);
            break;
    }
}

void GeneralCC::contract_with_intermediate(diagram::triplet const& amps_spec,
                                           einsums::DiskTensor<double, 4> const& intermediate,
                                           einsums::DiskTensor<double, 4>* out, int Ao_inds, int Io_inds, int C_inds,
                                           int K_inds) const {
    int At_inds, It_inds, B_inds, J_inds;
    size_t num_At, num_Ao, num_It, num_Io, num_B, num_J, num_C, num_K;

    find_loop_parameters(amps_spec, Ao_inds, Io_inds, C_inds, K_inds, &At_inds, &It_inds, &B_inds, &J_inds, &num_At,
                         &num_Ao, &num_It, &num_Io, &num_B, &num_J, &num_C, &num_K);

    if (print_ >= 4) {
        outfile->Printf("Contraction parameters:\n");
        outfile->Printf("At_inds: %d\n", At_inds);
        outfile->Printf("It_inds: %d\n", It_inds);
        outfile->Printf("B_inds:  %d\n", B_inds);
        outfile->Printf("J_inds:  %d\n", J_inds);
        outfile->Printf("Ao_inds: %d\n", Ao_inds);
        outfile->Printf("Io_inds: %d\n", Io_inds);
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
        outfile->Printf("Intermediate dims: (%zu, %zu, %zu, %zu)\n", intermediate.dim(0), intermediate.dim(1),
                        intermediate.dim(2), intermediate.dim(3));
        outfile->Printf("Output dims: (%zu, %zu, %zu, %zu)\n", out->dim(0), out->dim(1), out->dim(2), out->dim(3));
        outfile->Printf("Triplet: ");
        outfile->Printf(diagram::triple_raw_string(amps_spec));
        outfile->Printf("\n");
    }

    auto [L_mult, L_index] = get_product_table(J_inds, It_inds, nocc_);
    auto [D_mult, D_index] = get_product_table(B_inds, At_inds, nvirt_);
    auto [In_mult, In_index] = get_product_table(Io_inds, It_inds, nocc_);
    auto [An_mult, An_index] = get_product_table(Ao_inds, At_inds, nvirt_);
    auto [KJ_mult, KJ_index] = get_product_table(K_inds, J_inds, nocc_);
    auto [CB_mult, CB_index] = get_product_table(C_inds, B_inds, nvirt_);

    const bool no_CK = (C_inds == 0 && K_inds == 0);

    std::unique_ptr<einsums::DiskView<double, 2, 2>> t_cache{nullptr};
    einsums::Dim<2> t_position;

    std::shared_ptr<einsums::DiskTensor<double, 2>> t_amps{nullptr};

    if (amps_spec.amplitude > 1) {
        t_amps = tn_amps_[amps_spec.amplitude - 2];
    }

    einsums::Tensor<double, 2> F("F intermediate", num_B, num_J);
    einsums::Tensor<double, 4> W("W intermediate", num_C, num_K, num_B, num_J);

    std::unique_ptr<einsums::DiskView<double, 4, 4>> intermediate_cache;
    einsums::Dim<4> intermediate_pos, intermediate_blocks{1, 1, default_block_size, default_block_size};

    // #pragma omp parallel for collapse(2)
    if (amps_spec.amplitude == 1) {
        for (size_t at = 0; at < num_At; at++) {
            for (size_t it = 0; it < num_It; it++) {
                F.zero();

                for (size_t b = 0; b < num_B; b++) {
                    for (size_t j = 0; j < num_J; j++) {
                        F.subscript(b, j) = (*t1_amps_).subscript(D_index.subscript(b, at), L_index.subscript(j, it));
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
                        auto W_view = intermediate(ao, io, All, All);
                        auto const& W_tensor = W_view.get();
                        for (size_t c = 0; c < num_C; c++) {
                            for (size_t k = 0; k < num_K; k++) {
                                for (size_t b = 0; b < num_B; b++) {
                                    const double CB_scale = CB_mult.subscript(c, b);
                                    if (CB_scale == 0) {
                                        continue;
                                    }

                                    const size_t CB_base = CB_index.subscript(c, b);
                                    const size_t CB_offset = CB_base % default_block_size;

                                    for (size_t j = 0; j < num_J; j++) {
                                        const double KJ_scale = KJ_mult.subscript(k, j);
                                        if (KJ_scale == 0) {
                                            continue;
                                        }

                                        const size_t KJ_base = KJ_index.subscript(k, j);
                                        const size_t KJ_offset = KJ_base % default_block_size;

                                        detail::cache_view_tuned(&intermediate_cache, &intermediate_pos, intermediate,
                                                                 Dim{ao, io, CB_base, KJ_base}, intermediate_blocks);

                                        W.subscript(c, k, b, j) =
                                            CB_scale * KJ_scale * intermediate_cache->get()(0, 0, CB_offset, KJ_offset);
                                    }
                                }
                            }
                        }

                        auto out_view = (*out)(An_index(ao, at), In_index(io, it), All, All);
                        auto& out_tensor = out_view.get();

                        tensor_algebra::einsum(1.0, Indices{index::C, index::K}, &out_tensor,
                                               static_cast<double>(An_mult(ao, at) * In_mult(io, it)),
                                               Indices{index::C, index::K, index::B, index::J}, W,
                                               Indices{index::B, index::J}, F);
                    }
                }
            }
        }
    } else {
        for (size_t at = 0; at < num_At; at++) {
            for (size_t it = 0; it < num_It; it++) {
                F.zero();

                for (size_t b = 0; b < num_B; b++) {
                    const auto D_scale = D_mult(b, at);
                    if (D_scale == 0) {
                        continue;
                    }

                    const size_t D_base = D_index(b, at);
                    const size_t D_offset = D_base % default_block_size;

                    for (size_t j = 0; j < num_J; j++) {
                        const auto L_scale = L_mult(j, it);
                        if (L_scale == 0) {
                            continue;
                        }

                        const size_t L_base = L_index(j, it);
                        const size_t L_offset = L_base % default_block_size;

                        detail::cache_view(&t_cache, &t_position, *t_amps, einsums::Dim{D_base, L_base});

                        F(b, j) = D_scale * L_scale * t_cache->get().operator()(D_offset, L_offset);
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
                        auto W_view = intermediate(ao, io, All, All);
                        auto const& W_tensor = W_view.get();
                        for (size_t c = 0; c < num_C; c++) {
                            for (size_t k = 0; k < num_K; k++) {
                                for (size_t b = 0; b < num_B; b++) {
                                    const double CB_scale = CB_mult.subscript(c, b);
                                    if (CB_scale == 0) {
                                        continue;
                                    }

                                    const size_t CB_base = CB_index.subscript(c, b);
                                    const size_t CB_offset = CB_base % default_block_size;

                                    for (size_t j = 0; j < num_J; j++) {
                                        const double KJ_scale = KJ_mult.subscript(k, j);
                                        if (KJ_scale == 0) {
                                            continue;
                                        }

                                        const size_t KJ_base = KJ_index.subscript(k, j);
                                        const size_t KJ_offset = KJ_base % default_block_size;

                                        detail::cache_view_tuned(&intermediate_cache, &intermediate_pos, intermediate,
                                                                 Dim{ao, io, CB_base, KJ_base}, intermediate_blocks);

                                        W.subscript(c, k, b, j) =
                                            CB_scale * KJ_scale * intermediate_cache->get()(0, 0, CB_offset, KJ_offset);
                                    }
                                }
                            }
                        }

                        auto out_view = (*out)(An_index(ao, at), In_index(io, it), All, All);
                        auto& out_tensor = out_view.get();

                        tensor_algebra::einsum(1.0, Indices{index::C, index::K}, &out_tensor,
                                               static_cast<double>(An_mult(ao, at) * In_mult(io, it)),
                                               Indices{index::C, index::K, index::B, index::J}, W,
                                               Indices{index::B, index::J}, F);
                    }
                }
            }
        }
    }
}

void GeneralCC::contract(diagram::FactoredDiagram const& diagrams, einsums::DiskTensor<double, 4>* out, int In_inds,
                         int An_inds, int C_inds, int K_inds) const {
    const int level = diagrams.get_level();
    if (print_ >= 4) {
        outfile->Printf("Handling term %s at level %d\n", diagrams.to_string().c_str(), level);
    }

    auto triple = diagrams.get_triplet();

    for (const auto& leaf : diagrams.get_leaves()) {
        std::string info_str = leaf.to_string();
        if (print_ >= 4) {
            outfile->Printf("Handling subterm %s\n", info_str.c_str());
        }
        psi::timer_on(info_str);
        contract_interaction(triple, leaf.get_interaction(), out, leaf.factor_denominator());
        psi::timer_off(info_str);
    }
    unsigned short nvirt = nvirt_, nocc = nocc_;

    if (diagrams.get_branches().size() != 0) {
        std::string info_str = fmt::format("Level {}", level);
        psi::timer_on(info_str);
        size_t num_C, num_K, num_Io, num_Ao;
        int Io_inds, Ao_inds, new_C_inds, new_K_inds;
        int It_inds = triple.external_holes();
        int At_inds = triple.external_particles();
        Io_inds = In_inds - It_inds;
        Ao_inds = An_inds - At_inds;

        new_C_inds = C_inds + triple.internal_particles();
        new_K_inds = K_inds + triple.internal_holes();

        num_Ao = binomial_coefficient(nvirt, static_cast<unsigned short>(Ao_inds));
        num_Io = binomial_coefficient(nocc, static_cast<unsigned short>(Io_inds));
        num_C = binomial_coefficient(nvirt, static_cast<unsigned short>(new_C_inds));
        num_K = binomial_coefficient(nocc, static_cast<unsigned short>(new_K_inds));

        if (print_ >= 4) {
            outfile->Printf("Intermediate has dimensions %zu by %zu by %zu by %zu.\n", num_Ao, num_Io, num_C, num_K);
        }

        if (diagrams.get_level() == 0) {
            for (const auto& branch : diagrams.get_branches()) {
                if (print_ >= 4) {
                    outfile->Printf("Handling subterm %s\n", branch.to_string().c_str());
                }
                contract(branch, out, Io_inds, Ao_inds, new_C_inds, new_K_inds);
            }

            log(4, "Finished generating intermediate.\n");
        } else {
            einsums::DiskTensor<double, 4> intermediate(
                temp_file_, fmt::format("/residuals/{}_{}_{}_{}", num_Ao, num_Io, num_C, num_K), num_Ao, num_Io, num_C,
                num_K);
            zero_tensor(&intermediate);
            for (const auto& branch : diagrams.get_branches()) {
                if (print_ >= 4) {
                    outfile->Printf("Handling subterm %s\n", branch.to_string().c_str());
                }
                contract(branch, &intermediate, Io_inds, Ao_inds, new_C_inds, new_K_inds);
            }

            log(4, "Finished generating intermediate. Adding its contribution for level %d.\n", level);

            psi::timer_on("Intermediate");
            contract_with_intermediate(triple, intermediate, out, Ao_inds, Io_inds, C_inds, K_inds);
            psi::timer_off("Intermediate");
        }

        psi::timer_off(info_str);
    }
}

double GeneralCC::energy_contract() const {
    double term1 = 0, term2 = 0, term3 = 0;

    if (F_ia_ && energy_fia_ && t1_amps_) {
        tensor_algebra::einsum(Indices{}, &term1, Indices{index::i, index::a}, *F_ia_, Indices{index::i, index::a},
                               *t1_amps_);
    }

    if (integral_type_ == FULL) {
        auto W_x_x_ab_ij = integrals_.full->W_x_x_ab_ij;

        auto t2_view = (*tn_amps_[0])(All, All);
        auto const& t2_tensor = t2_view.get();

        tensor_algebra::einsum(1.0, Indices{}, &term2, 1.0, Indices{index::a, index::i}, t2_tensor,
                               Indices{index::a, index::i}, *W_x_x_ab_ij);

        if (energy_t1_ && t1_amps_) {
            Tensor<double, 2> temp1{"Temp", nvirt_, nocc_}, temp2{"Temp2", nvirt_, nocc_};
            temp1.zero();
            for (size_t a = 0; a < nvirt_; a++) {
                for (size_t i = 0; i < nocc_; i++) {
                    temp2.zero();
                    for (size_t b = 0; b < nvirt_; b++) {
                        if (b == a) {
                            continue;
                        }
                        const double d_scale = (a > b) ? 1.0 : -1.0;
                        const size_t ab = (a > b) ? ((a * (a - 1)) / 2 + b) : ((b * (b - 1)) / 2 + a);
                        for (size_t j = 0; j < nocc_; j++) {
                            if (j == i) {
                                continue;
                            }
                            double l_scale = (i > j) ? 1.0 : -1.0;

                            const size_t ij = (i > j) ? ((i * (i - 1)) / 2 + j) : ((j * (j - 1)) / 2 + i);

                            temp2(b, j) = (*W_x_x_ab_ij)(ab, ij) * d_scale * l_scale;
                        }
                    }

                    tensor_algebra::einsum(1.0, Indices{}, &term3, 0.5 * (*t1_amps_)(a, i), Indices{index::b, index::j},
                                           temp2, Indices{index::b, index::j}, *t1_amps_);
                }
            }
        }
    } else {
        auto B_Qia = integrals_.df->B_Qia;
        auto B_iaQ = integrals_.df->B_iaQ;

        std::vector<einsums::Tensor<double, 2>> Q_list;

        Q_list.reserve(omp_get_max_threads());

        for (int i = 0; i < omp_get_max_threads(); i++) {
            Q_list.emplace_back("Q", nvirt_, nvirt_);
        }

        if (energy_t1_ && t1_amps_) {
#pragma omp parallel for collapse(2) reduction(+ : term2, term3)
            for (size_t i = 0; i < nocc_; i++) {
                for (size_t j = 0; j < nocc_; j++) {
                    if (j >= i) {
                        continue;
                    }

                    size_t ij = (i * (i - 1)) / 2 + j;

                    auto t2_view = (*tn_amps_[0])(All, ij);
                    auto const& t2_tensor = t2_view.get();

                    auto& Q = Q_list[omp_get_thread_num()];

                    auto B1_view = (*B_Qia)(All, i, All), B2_view = (*B_Qia)(All, j, All);

                    tensor_algebra::einsum(Indices{index::a, index::b}, &Q, Indices{index::Q, index::a}, B1_view,
                                           Indices{index::Q, index::b}, B2_view);

                    double sum1 = 0, sum2 = 0;
                    for (size_t a = 0; a < nvirt_; a++) {
                        for (size_t b = 0; b < a; b++) {
                            size_t ab = (a * (a - 1)) / 2 + b;

                            sum1 += t2_tensor(ab) * (Q(a, b) - Q(b, a));
                            sum2 += 0.5 * ((*t1_amps_)(a, i) * (*t1_amps_)(b, j)) * (Q(a, b) - Q(b, a));
                        }
                    }

                    term2 += sum1;
                    term3 += sum2;
                }
            }
        }
    }

    log(3, "Energy contributions by term: %.16lf + %.16lf + %.16lf = %.16lf\n", term1, term2, term3,
        term1 + term2 + term3);
    return term1 + term2 + term3;
}

}  // namespace psi::general_cc
