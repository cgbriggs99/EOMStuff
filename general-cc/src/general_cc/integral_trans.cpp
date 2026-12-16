/*
 * integral_trans.cpp
 *
 *  Created on: Jul 13, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/tei_transform.hpp>
#include <general_cc/orbit-string.hpp>
#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libmints/mintshelper.h"
#include "psi4/libmints/matrix.h"
#include "psi4/libmints/basisset.h"
#include "psi4/libqt/qt.h"

using namespace einsums;
using namespace std;

#define MAKE_INDEX(x)                                                                 \
    namespace einsums::index {                                                        \
    struct x : public LabelBase {                                                     \
        static constexpr const char* letter = #x;                                     \
        constexpr x() = default;                                                      \
        size_t operator()(std::va_list args) const { return va_arg(args, size_t); }   \
                                                                                      \
        size_t operator()(size_t index) const { return index; }                       \
                                                                                      \
        template <typename T, typename Alloc>                                         \
        size_t operator()(std::vector<T, Alloc>* args) const {                        \
            size_t out = args->at(0);                                                 \
            args->erase(args->begin());                                               \
                                                                                      \
            return out;                                                               \
        }                                                                             \
    };                                                                                \
    static constexpr struct x x;                                                      \
                                                                                      \
    inline auto operator<<(std::ostream& os, const struct x&) -> std::ostream& {      \
        os << x::letter;                                                              \
        return os;                                                                    \
    }                                                                                 \
    }                                                                                 \
    template <>                                                                       \
    struct fmt::formatter<struct ::einsums::index::x> : fmt::formatter<const char*> { \
        template <typename FormatContext>                                             \
        auto format(const struct ::einsums::index::x&, FormatContext& ctx) const {    \
            return formatter<const char*>::format(::einsums::index::x::letter, ctx);  \
        }                                                                             \
    };

MAKE_INDEX(ij)
MAKE_INDEX(kl)
MAKE_INDEX(ab)
MAKE_INDEX(cd)

namespace psi::general_cc {

ConvTEIMethod::ConvTEIMethod(std::shared_ptr<einsums::Tensor<double, 4>> tei) : TEI_{tei} {}
DFMethod::DFMethod(std::shared_ptr<einsums::Tensor<double, 3>> B) : B_{B} {}

void GeneralCC::fock_ao_to_so() {
    if (!canonical_) {
        Tensor<double, 2> F_alpha("alpha fock", nmo(), nmo()), F_beta("beta fock", nmo(), nmo());

        F_alpha = *Fa_;
        F_beta = *Fb_;

        F_ij_ = std::make_shared<Tensor<double, 2>>("F oo", nocc_, nocc_);
        F_ab_ = std::make_shared<Tensor<double, 2>>("F vv", nvirt_, nvirt_);
        F_ia_ = std::make_shared<Tensor<double, 2>>("F ov", nocc_, nvirt_);
        F_ai_ = std::make_shared<Tensor<double, 2>>("F vo", nvirt_, nocc_);

        outfile->Printf("Transforming Fij...\n");

        psi::timer_on("Transforming Fock atomic orbital to spin orbital.");
        psi::timer_on("Fij block.");
        for (int i = 0; i < nocc_; i++) {
            for (int j = 0; j < nocc_; j++) {
                if (i < nalpha()) {
                    if (j < nalpha()) {
                        F_ij_->operator()(i, j) = F_alpha.operator()(i, j);
                        if (i == j) {
                            F_ij_->operator()(i, i) -= mo_energies_a_->operator()(i);
                        }
                    } else {
                        F_ij_->operator()(i, j) = 0.0;
                    }
                } else {
                    if (j < nalpha()) {
                        (*F_ij_)(i, j) = 0.0;
                    } else {
                        F_ij_->operator()(i, j) = F_beta.operator()(i - nalpha(), j - nalpha());
                        if (i == j) {
                            F_ij_->operator()(i, i) -= mo_energies_b_->operator()(i - nalpha());
                        }
                    }
                }
            }
        }
        psi::timer_off("Fij block.");
        outfile->Printf("Transforming Fia...\n");

        psi::timer_on("Fia block.");
        for (int i = 0; i < nocc_; i++) {
            for (int a = 0; a < nvirt_; a++) {
                if (i < nalpha()) {
                    if (a < navirt_) {
                        F_ia_->operator()(i, a) = F_alpha.operator()(i, a + nalpha());
                    } else {
                        F_ia_->operator()(i, a) = 0.0;
                    }
                } else {
                    if (a < navirt_) {
                        F_ia_->operator()(i, a) = 0.0;
                    } else {
                        F_ia_->operator()(i, a) = F_beta.operator()(i - nalpha(), a - navirt_ + nbeta());
                    }
                }
            }
        }
        psi::timer_off("Fia block.");

        outfile->Printf("Transforming Fai...\n");
        psi::timer_on("Fai block.");
        for (int a = 0; a < nvirt_; a++) {
            for (int i = 0; i < nocc_; i++) {
                if (i < nalpha()) {
                    if (a < navirt_) {
                        F_ai_->operator()(a, i) = F_alpha.operator()(a + nalpha(), i);
                    } else {
                        F_ai_->operator()(a, i) = 0.0;
                    }
                } else {
                    if (a < navirt_) {
                        F_ai_->operator()(a, i) = 0.0;
                    } else {
                        F_ai_->operator()(a, i) = F_beta.operator()(a - navirt_ + nbeta(), i - nalpha());
                    }
                }
            }
        }
        psi::timer_off("Fai block.");

        outfile->Printf("Transforming Fab...\n");
        psi::timer_on("Fab block.");
        for (int a = 0; a < nvirt_; a++) {
            for (int b = 0; b < nvirt_; b++) {
                if (b < navirt_) {
                    if (a < navirt_) {
                        F_ab_->operator()(a, b) = F_alpha.operator()(a + nalpha(), b + nalpha());
                        if (a == b) {
                            F_ab_->operator()(a, a) -= mo_energies_a_->operator()(a);
                        }
                    } else {
                        F_ab_->operator()(a, b) = 0.0;
                    }
                } else {
                    if (a < nvirt_) {
                        F_ab_->operator()(a, b) = 0.0;
                    } else {
                        F_ab_->operator()(a, b) = F_beta.operator()(a - navirt_ + nbeta(), b - navirt_ + nbeta());
                        if (a == b) {
                            F_ab_->operator()(a, a) -= mo_energies_b_->operator()(a - navirt_);
                        }
                    }
                }
            }
        }
        psi::timer_off("Fab block.");

        psi::timer_off("Transforming Fock atomic orbital to spin orbital.");
    }

    if (t1_transformed_) {
        t1_F_ij_ = std::make_shared<Tensor<double, 2>>("F oo", nocc_, nocc_);
        t1_F_ab_ = std::make_shared<Tensor<double, 2>>("F vv", nvirt_, nvirt_);
        t1_F_ia_ = std::make_shared<Tensor<double, 2>>("F ov", nocc_, nvirt_);
        t1_F_ai_ = std::make_shared<Tensor<double, 2>>("F vo", nvirt_, nocc_);
    }
}

void GeneralCC::tei_ao_to_antisym_so(std::shared_ptr<MintsHelper> mintshelper) {
    psi::timer_on("Transforming two-electron integrals atomic orbital to spin orbital.");
    const bool rhf = Ca_ == Cb_;
    if (integral_type_ == FULL) {
        auto psi_matrix = mintshelper->ao_eri();

        const size_t nbf = mintshelper->nbf();

        auto out = std::make_shared<Tensor<double, 4>>("Two electron integrals", nbf, nbf, nbf, nbf);

        auto& unwrapped = *out;
        auto& unwrapped_psi = *psi_matrix;

        auto Ca_occ = (*Ca_)(All, Range{0, nalpha()});
        auto Ca_virt = (*Ca_)(All, Range{nalpha(), nmo()});
        auto Cb_occ = (*Cb_)(All, Range{0, nbeta()});
        auto Cb_virt = (*Cb_)(All, Range{nbeta(), nmo()});

        // EINSUMS_OMP_PRAGMA(parallel for collapse(4))
        for (int i = 0; i < nbf; i++) {
            for (int j = 0; j < nbf; j++) {
                for (int k = 0; k < nbf; k++) {
                    for (int l = 0; l < nbf; l++) {
                        unwrapped.operator()(i, j, k, l) = unwrapped_psi.get(i * nbf + j, k * nbf + l);
                    }
                }
            }
        }

        psi::timer_on("Symmetrizing repulsion integrals.");

        for (int p = 0; p < nbf; p++) {
            for (int q = 0; q < nbf; q++) {
                for (int s = 0; s < q; s++) {
                    double value = unwrapped(p, q, p, s) + unwrapped(p, q, s, p) + unwrapped(q, p, p, s) +
                                   unwrapped(q, p, s, p) + unwrapped(p, s, p, q) + unwrapped(p, s, q, p) +
                                   unwrapped(s, p, p, q) + unwrapped(s, p, q, p);
                    value /= 8;
                    unwrapped(p, q, p, s) = value;
                    unwrapped(p, q, s, p) = value;
                    unwrapped(q, p, p, s) = value;
                    unwrapped(q, p, s, p) = value;
                    unwrapped(p, s, p, q) = value;
                    unwrapped(p, s, q, p) = value;
                    unwrapped(s, p, p, q) = value;
                    unwrapped(s, p, q, p) = value;
                }

                for (int r = 0; r < p; r++) {
                    for (int s = 0; s < r; s++) {
                        double value = unwrapped(p, q, r, s) + unwrapped(p, q, s, r) + unwrapped(q, p, r, s) +
                                       unwrapped(q, p, s, r) + unwrapped(r, s, p, q) + unwrapped(r, s, q, p) +
                                       unwrapped(s, r, p, q) + unwrapped(s, r, q, p);
                        value /= 8;
                        unwrapped(p, q, r, s) = value;
                        unwrapped(p, q, s, r) = value;
                        unwrapped(q, p, r, s) = value;
                        unwrapped(q, p, s, r) = value;
                        unwrapped(r, s, p, q) = value;
                        unwrapped(r, s, q, p) = value;
                        unwrapped(s, r, p, q) = value;
                        unwrapped(s, r, q, p) = value;
                    }
                }
            }
        }

        psi::timer_off("Symmetrizing repulsion integrals.");

        integrals_.full = new detail::FullIntegrals();

        ConvTEIMethod tei_transform{out};
        psi::timer_on("Transforming <ab||ij>.");

        {
            outfile->Printf("Transforming and sorting <ab||ij>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_abij, TEI_ab_abij, TEI_bb_abij;

            TEI_aa_abij = tei_transform.contract_tei(Ca_virt, Ca_occ, Ca_virt, Ca_occ);

            for (int a = 0; a < navirt_; a++) {
                for (int b = 0; b <= a; b++) {
                    for (int i = 0; i < nalpha(); i++) {
                        for (int j = 0; j <= i; j++) {
                            double value = TEI_aa_abij->operator()(a, b, i, j) + TEI_aa_abij->operator()(b, a, j, i);
                            value /= 2;
                            TEI_aa_abij->operator()(a, b, i, j) = value;
                            TEI_aa_abij->operator()(b, a, j, i) = value;
                        }
                    }
                }
            }

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_abij = TEI_aa_abij;
                TEI_bb_abij = TEI_aa_abij;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_abij = tei_transform.contract_tei(Ca_virt, Ca_occ, Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB and BA\n");
                }
                TEI_bb_abij = tei_transform.contract_tei(Cb_virt, Cb_occ, Cb_virt, Cb_occ);

                for (int a = 0; a < nbvirt_; a++) {
                    for (int b = 0; b < a; b++) {
                        for (int i = 0; i < nbeta(); i++) {
                            for (int j = 0; j < nbeta(); j++) {
                                double value =
                                    TEI_bb_abij->operator()(a, b, i, j) + TEI_bb_abij->operator()(b, a, j, i);
                                value /= 2;
                                TEI_bb_abij->operator()(a, b, i, j) = value;
                                TEI_bb_abij->operator()(b, a, j, i) = value;
                            }
                        }
                    }
                }
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_ab_ij_x_x = std::make_shared<Tensor<double, 2>>(
                "Sorted <ab||ij>", OrbitString::number_of_strings(2, nvirt_), OrbitString::number_of_strings(2, nocc_));

            integrals_.full->W_ab_ij_x_x->zero();

            for (int a = 0; a < nvirt_; a++) {
                for (int b = 0; b < nvirt_; b++) {
                    if (b >= a) {
                        continue;
                    }
                    const bool spin_a = a < navirt_;
                    const bool spin_b = b < navirt_;
                    const size_t ab_ind = (a * (a - 1)) / 2 + b;

                    for (int i = 0, ij_ind = 0; i < nocc_; i++) {
                        const bool spin_i = i < nalpha();

                        for (int j = 0; j < i; j++, ij_ind++) {
                            const bool spin_j = j < nalpha();

                            if (spin_a == spin_i && spin_b == spin_j) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) +=
                                        TEI_aa_abij->operator()(a, b, i, j);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) +=
                                        TEI_ab_abij->operator()(a, b - navirt_, i, j - nalpha());
                                } else if (spin_b) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) +=
                                        TEI_ab_abij->operator()(b, a - navirt_, j, i - nalpha());
                                } else {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) +=
                                        TEI_bb_abij->operator()(a - navirt_, b - navirt_, i - nalpha(), j - nalpha());
                                }
                            }

                            if (spin_a == spin_j && spin_b == spin_i) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) -=
                                        TEI_aa_abij->operator()(a, b, j, i);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) -=
                                        TEI_ab_abij->operator()(a, b - navirt_, j, i - nalpha());
                                } else if (spin_b) {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) -=
                                        TEI_ab_abij->operator()(b, a - navirt_, i, j - nalpha());
                                } else {
                                    integrals_.full->W_ab_ij_x_x->operator()(ab_ind, ij_ind) -=
                                        TEI_bb_abij->operator()(a - navirt_, b - navirt_, j - nalpha(), i - nalpha());
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ab||ij>.");

        psi::timer_on("Transforming <ab||cd>.");
        {
            outfile->Printf("Transforming and sorting <ab||cd>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_abcd, TEI_ab_abcd, TEI_bb_abcd;
            TEI_aa_abcd = tei_transform.contract_tei(Ca_virt, Ca_virt, Ca_virt, Ca_virt);

            for (int a = 0; a < navirt_; a++) {
                for (int b = 0; b <= a; b++) {
                    for (int c = 0; c < navirt_; c++) {
                        for (int d = 0; d <= c; d++) {
                            double value = TEI_aa_abcd->operator()(a, b, c, d) + TEI_aa_abcd->operator()(b, a, d, c);
                            value /= 2;
                            TEI_aa_abcd->operator()(a, b, c, d) = value;
                            TEI_aa_abcd->operator()(b, a, d, c) = value;
                        }
                    }
                }
            }

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_abcd = TEI_aa_abcd;
                TEI_bb_abcd = TEI_aa_abcd;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_abcd = tei_transform.contract_tei(Ca_virt, Ca_virt, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB and BA\n");
                }
                TEI_bb_abcd = tei_transform.contract_tei(Cb_virt, Cb_virt, Cb_virt, Cb_virt);
                for (int a = 0; a < nbvirt_; a++) {
                    for (int b = 0; b <= a; b++) {
                        for (int c = 0; c < nbvirt_; c++) {
                            for (int d = 0; d <= c; d++) {
                                double value =
                                    TEI_bb_abcd->operator()(a, b, c, d) + TEI_bb_abcd->operator()(b, a, d, c);
                                value /= 2;
                                TEI_bb_abcd->operator()(a, b, c, d) = value;
                                TEI_bb_abcd->operator()(b, a, d, c) = value;
                            }
                        }
                    }
                }
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_ab_x_cd_x =
                std::make_shared<Tensor<double, 2>>("Sorted <ab||cd>", OrbitString::number_of_strings(2, nvirt_),
                                                    OrbitString::number_of_strings(2, nvirt_));

            integrals_.full->W_ab_x_cd_x->zero();

#pragma omp parallel for collapse(2)
            for (int a = 0; a < nvirt_; a++) {
                for (int b = 0; b < nvirt_; b++) {
                    if (b >= a) {
                        continue;
                    }
                    const bool spin_a = a < navirt_;
                    const bool spin_b = b < navirt_;
                    const size_t ab_ind = (a * (a - 1)) / 2 + b;

                    for (int c = 0, cd_ind = 0; c < nvirt_; c++) {
                        const bool spin_c = c < navirt_;

                        for (int d = 0; d < c; d++, cd_ind++) {
                            const bool spin_d = d < navirt_;

                            if (spin_a == spin_c && spin_b == spin_d) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) +=
                                        TEI_aa_abcd->operator()(a, b, c, d);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) +=
                                        TEI_ab_abcd->operator()(a, b - navirt_, c, d - navirt_);
                                } else if (spin_b) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) +=
                                        TEI_ab_abcd->operator()(b, a - navirt_, d, c - navirt_);
                                } else {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) +=
                                        TEI_bb_abcd->operator()(a - navirt_, b - navirt_, c - navirt_, d - navirt_);
                                }
                            }

                            if (spin_a == spin_d && spin_b == spin_c) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) -=
                                        TEI_aa_abcd->operator()(a, b, d, c);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) -=
                                        TEI_ab_abcd->operator()(a, b - navirt_, d, c - navirt_);
                                } else if (spin_b) {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) -=
                                        TEI_ab_abcd->operator()(b, a - navirt_, c, d - navirt_);
                                } else {
                                    integrals_.full->W_ab_x_cd_x->operator()(ab_ind, cd_ind) -=
                                        TEI_bb_abcd->operator()(a - navirt_, b - navirt_, d - navirt_, c - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }
        psi::timer_off("Transforming <ab||cd>.");

        psi::timer_on("Transforming <ij||kl>.");

        {
            outfile->Printf("Transforming and sorting <ij||kl>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_ijkl, TEI_ab_ijkl, TEI_bb_ijkl;
            TEI_aa_ijkl = tei_transform.contract_tei(Ca_occ, Ca_occ, Ca_occ, Ca_occ);

            for (int i = 0; i < nalpha(); i++) {
                for (int j = 0; j <= i; j++) {
                    for (int k = 0; k < nalpha(); k++) {
                        for (int l = 0; l <= k; l++) {
                            double value = TEI_aa_ijkl->operator()(i, j, k, l) + TEI_aa_ijkl->operator()(j, i, l, k);
                            value /= 2;
                            TEI_aa_ijkl->operator()(i, j, k, l) = value;
                            TEI_aa_ijkl->operator()(j, i, l, k) = value;
                        }
                    }
                }
            }

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_ijkl = TEI_aa_ijkl;
                TEI_bb_ijkl = TEI_aa_ijkl;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_ijkl = tei_transform.contract_tei(Ca_occ, Ca_occ, Cb_occ, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB and BA\n");
                }
                TEI_bb_ijkl = tei_transform.contract_tei(Cb_occ, Cb_occ, Cb_occ, Cb_occ);

                for (int i = 0; i < nbeta(); i++) {
                    for (int j = 0; j <= i; j++) {
                        for (int k = 0; k < nbeta(); k++) {
                            for (int l = 0; l <= k; l++) {
                                double value =
                                    TEI_bb_ijkl->operator()(i, j, k, l) + TEI_bb_ijkl->operator()(j, i, l, k);
                                value /= 2;
                                TEI_bb_ijkl->operator()(i, j, k, l) = value;
                                TEI_bb_ijkl->operator()(j, i, l, k) = value;
                            }
                        }
                    }
                }
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_x_kl_x_ij = std::make_shared<Tensor<double, 2>>(
                "Sorted <ij||kl>", OrbitString::number_of_strings(2, nocc_), OrbitString::number_of_strings(2, nocc_));

            integrals_.full->W_x_kl_x_ij->zero();

#pragma omp parallel for collapse(2)
            for (int i = 0; i < nocc_; i++) {
                for (int j = 0; j < nocc_; j++) {
                    if (j >= i) {
                        continue;
                    }
                    const bool spin_i = i < nalpha();
                    const bool spin_j = j < nalpha();
                    const size_t ij_ind = (i * (i - 1)) / 2 + j;
                    for (int k = 0, kl_ind = 0; k < nocc_; k++) {
                        const bool spin_k = k < nalpha();
                        for (int l = 0; l < k; l++, kl_ind++) {
                            const bool spin_l = l < nalpha();

                            if (spin_i == spin_k && spin_j == spin_l) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) +=
                                        TEI_aa_ijkl->operator()(i, j, k, l);
                                } else if (spin_i) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) +=
                                        TEI_ab_ijkl->operator()(i, j - nalpha(), k, l - nalpha());
                                } else if (spin_j) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) +=
                                        TEI_ab_ijkl->operator()(j, i - nalpha(), l, k - nalpha());
                                } else {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) +=
                                        TEI_bb_ijkl->operator()(i - nalpha(), j - nalpha(), k - nalpha(), l - nalpha());
                                }
                            }

                            if (spin_i == spin_l && spin_j == spin_k) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) -=
                                        TEI_aa_ijkl->operator()(i, j, l, k);
                                } else if (spin_i) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) -=
                                        TEI_ab_ijkl->operator()(i, j - nalpha(), l, k - nalpha());
                                } else if (spin_j) {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) -=
                                        TEI_ab_ijkl->operator()(j, i - nalpha(), k, l - nalpha());
                                } else {
                                    integrals_.full->W_x_kl_x_ij->operator()(kl_ind, ij_ind) -=
                                        TEI_bb_ijkl->operator()(i - nalpha(), j - nalpha(), l - nalpha(), k - nalpha());
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ij||kl>.");

        psi::timer_on("Transforming <ij||ab>.");

        {
            outfile->Printf("Transforming and sorting <ij||ab>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_ijab, TEI_ab_ijab, TEI_bb_ijab;

            TEI_aa_ijab = tei_transform.contract_tei(Ca_occ, Ca_virt, Ca_occ, Ca_virt);

            for (int i = 0; i < nalpha(); i++) {
                for (int j = 0; j <= i; j++) {
                    for (int a = 0; a < navirt_; a++) {
                        for (int b = 0; b <= a; b++) {
                            double value = TEI_aa_ijab->operator()(i, j, a, b) + TEI_aa_ijab->operator()(j, i, b, a);
                            value /= 2;
                            TEI_aa_ijab->operator()(i, j, a, b) = value;
                            TEI_aa_ijab->operator()(j, i, b, a) = value;
                        }
                    }
                }
            }
            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_ijab = TEI_aa_ijab;
                TEI_bb_ijab = TEI_aa_ijab;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_ijab = tei_transform.contract_tei(Ca_occ, Ca_virt, Cb_occ, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB and BA\n");
                }
                TEI_bb_ijab = tei_transform.contract_tei(Cb_occ, Cb_virt, Cb_occ, Cb_virt);
                for (int i = 0; i < nbeta(); i++) {
                    for (int j = 0; j <= i; j++) {
                        for (int a = 0; a < nbvirt_; a++) {
                            for (int b = 0; b <= a; b++) {
                                double value =
                                    TEI_bb_ijab->operator()(i, j, a, b) + TEI_bb_ijab->operator()(j, i, b, a);
                                value /= 2;
                                TEI_bb_ijab->operator()(i, j, a, b) = value;
                                TEI_bb_ijab->operator()(j, i, b, a) = value;
                            }
                        }
                    }
                }
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_x_x_ab_ij = std::make_shared<Tensor<double, 2>>(
                "Sorted <ij||ab>", OrbitString::number_of_strings(2, nvirt_), OrbitString::number_of_strings(2, nocc_));

            integrals_.full->W_x_x_ab_ij->zero();

#pragma omp parallel for collapse(2)
            for (int a = 0; a < nvirt_; a++) {
                for (int b = 0; b < nvirt_; b++) {
                    if (b >= a) {
                        continue;
                    }
                    const bool spin_a = a < navirt_;
                    const bool spin_b = b < navirt_;
                    const size_t ab_ind = (a * (a - 1)) / 2 + b;
                    for (int i = 0, ij_ind = 0; i < nocc_; i++) {
                        const bool spin_i = i < nalpha();
                        for (int j = 0; j < i; j++, ij_ind++) {
                            const bool spin_j = j < nalpha();

                            if (spin_i == spin_a && spin_j == spin_b) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) +=
                                        TEI_aa_ijab->operator()(i, j, a, b);
                                } else if (spin_i) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) +=
                                        TEI_ab_ijab->operator()(i, j - nalpha(), a, b - navirt_);
                                } else if (spin_j) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) +=
                                        TEI_ab_ijab->operator()(j, i - nalpha(), b, a - navirt_);
                                } else {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) +=
                                        TEI_bb_ijab->operator()(i - nalpha(), j - nalpha(), a - navirt_, b - navirt_);
                                }
                            }

                            if (spin_i == spin_b && spin_j == spin_a) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) -=
                                        TEI_aa_ijab->operator()(i, j, b, a);
                                } else if (spin_i) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) -=
                                        TEI_ab_ijab->operator()(i, j - nalpha(), b, a - navirt_);
                                } else if (spin_j) {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) -=
                                        TEI_ab_ijab->operator()(j, i - nalpha(), b, a - navirt_);
                                } else {
                                    integrals_.full->W_x_x_ab_ij->operator()(ab_ind, ij_ind) -=
                                        TEI_bb_ijab->operator()(i - nalpha(), j - nalpha(), b - navirt_, a - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ij||ab>.");
        psi::timer_on("Transforming <ab||ic>.");

        {
            outfile->Printf("Transforming and sorting <ab||ic>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_abic, TEI_ab_abic, TEI_ba_abic, TEI_bb_abic;

            TEI_aa_abic = tei_transform.contract_tei(Ca_virt, Ca_occ, Ca_virt, Ca_virt);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_abic = TEI_aa_abic;
                TEI_ba_abic = TEI_aa_abic;
                TEI_bb_abic = TEI_aa_abic;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_abic = tei_transform.contract_tei(Ca_virt, Ca_occ, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_abic = tei_transform.contract_tei(Cb_virt, Cb_occ, Ca_virt, Ca_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_abic = tei_transform.contract_tei(Cb_virt, Cb_occ, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_ab_i_c_x = std::make_shared<Tensor<double, 3>>(
                "Sorted <ab||ic>", OrbitString::number_of_strings(2, nvirt_), nocc_, nvirt_);

            integrals_.full->W_ab_i_c_x->zero();

#pragma omp parallel for collapse(2)
            for (int a = 0; a < nvirt_; a++) {
                for (int b = 0; b < nvirt_; b++) {
                    if (b >= a) {
                        continue;
                    }
                    const bool spin_a = a < navirt_;
                    const bool spin_b = b < navirt_;
                    const size_t ab_ind = (a * (a - 1)) / 2 + b;
                    for (int i = 0; i < nocc_; i++) {
                        const bool spin_i = i < nalpha();
                        for (int c = 0; c < nvirt_; c++) {
                            const bool spin_c = c < navirt_;

                            if (spin_a == spin_i && spin_b == spin_c) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) +=
                                        TEI_aa_abic->operator()(a, b, i, c);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) +=
                                        TEI_ab_abic->operator()(a, b - navirt_, i, c - navirt_);
                                } else if (spin_b) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) +=
                                        TEI_ba_abic->operator()(a - navirt_, b, i - nalpha(), c);
                                } else {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) +=
                                        TEI_bb_abic->operator()(a - navirt_, b - navirt_, i - nalpha(), c - navirt_);
                                }
                            }

                            if (spin_a == spin_c && spin_b == spin_i) {
                                if (spin_a && spin_b) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) -=
                                        TEI_aa_abic->operator()(b, a, i, c);
                                } else if (spin_a) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) -=
                                        TEI_ba_abic->operator()(b - navirt_, a, i - nalpha(), c);
                                } else if (spin_b) {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) -=
                                        TEI_ab_abic->operator()(b, a - navirt_, i, c - navirt_);
                                } else {
                                    integrals_.full->W_ab_i_c_x->operator()(ab_ind, i, c) -=
                                        TEI_bb_abic->operator()(b - navirt_, a - navirt_, i - nalpha(), c - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ab||ic>.");

        psi::timer_on("Transforming <ia||jk>.");

        {
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_iajk, TEI_ab_iajk, TEI_ba_iajk, TEI_bb_iajk;
            outfile->Printf("Transforming and sorting <ia||jk>...\n");
            TEI_aa_iajk = tei_transform.contract_tei(Ca_occ, Ca_occ, Ca_virt, Ca_occ);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_iajk = TEI_aa_iajk;
                TEI_ba_iajk = TEI_aa_iajk;
                TEI_bb_iajk = TEI_aa_iajk;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_iajk = tei_transform.contract_tei(Ca_occ, Ca_occ, Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_iajk = tei_transform.contract_tei(Cb_occ, Cb_occ, Ca_virt, Ca_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_iajk = tei_transform.contract_tei(Cb_occ, Cb_occ, Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_a_jk_x_i = std::make_shared<Tensor<double, 3>>(
                "Sorted <ia||jk>", nvirt_, OrbitString::number_of_strings(2, nocc_), nocc_);

            integrals_.full->W_a_jk_x_i->zero();

#pragma omp parallel for collapse(2)
            for (int i = 0; i < nocc_; i++) {
                for (int a = 0; a < nvirt_; a++) {
                    const bool spin_a = a < navirt_;
                    const bool spin_i = i < nalpha();
                    for (int j = 0, jk_ind = 0; j < nocc_; j++) {
                        const bool spin_j = j < nalpha();
                        for (int k = 0; k < j; k++, jk_ind++) {
                            const bool spin_k = k < nalpha();

                            if (spin_i == spin_j && spin_a == spin_k) {
                                if (spin_i && spin_a) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) +=
                                        TEI_aa_iajk->operator()(i, a, j, k);
                                } else if (spin_i) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) +=
                                        TEI_ab_iajk->operator()(i, a - navirt_, j, k - nalpha());
                                } else if (spin_a) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) +=
                                        TEI_ba_iajk->operator()(i - nalpha(), a, j - nalpha(), k);
                                } else {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) +=
                                        TEI_bb_iajk->operator()(i - nalpha(), a - navirt_, j - nalpha(), k - nalpha());
                                }
                            }

                            if (spin_i == spin_k && spin_a == spin_j) {
                                if (spin_i && spin_a) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) -=
                                        TEI_aa_iajk->operator()(i, a, k, j);
                                } else if (spin_i) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) -=
                                        TEI_ab_iajk->operator()(i, a - navirt_, k, j - nalpha());
                                } else if (spin_a) {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) -=
                                        TEI_ba_iajk->operator()(i - nalpha(), a, k - nalpha(), j);
                                } else {
                                    integrals_.full->W_a_jk_x_i->operator()(a, jk_ind, i) -=
                                        TEI_bb_iajk->operator()(i - nalpha(), a - navirt_, k - nalpha(), j - nalpha());
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ia||jk>.");
        psi::timer_on("Transforming <ia||bc>.");

        {
            outfile->Printf("Transforming and sorting <ia||bc>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_iabc, TEI_ab_iabc, TEI_ba_iabc, TEI_bb_iabc;

            TEI_aa_iabc = tei_transform.contract_tei(Ca_occ, Ca_virt, Ca_virt, Ca_virt);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_iabc = TEI_aa_iabc;
                TEI_ba_iabc = TEI_aa_iabc;
                TEI_bb_iabc = TEI_aa_iabc;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_iabc = tei_transform.contract_tei(Ca_occ, Ca_virt, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_iabc = tei_transform.contract_tei(Cb_occ, Cb_virt, Ca_virt, Ca_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_iabc = tei_transform.contract_tei(Cb_occ, Cb_virt, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_a_x_bc_i = std::make_shared<Tensor<double, 3>>(
                "Sorted <ia||bc>", nvirt_, OrbitString::number_of_strings(2, nvirt_), nocc_);

            integrals_.full->W_a_x_bc_i->zero();

#pragma omp parallel for collapse(2)
            for (int i = 0; i < nocc_; i++) {
                for (int a = 0; a < nvirt_; a++) {
                    const bool spin_a = a < navirt_;
                    const bool spin_i = i < nalpha();
                    for (int b = 0, bc_ind = 0; b < nvirt_; b++) {
                        const bool spin_b = b < navirt_;
                        for (int c = 0; c < b; c++, bc_ind++) {
                            const bool spin_c = c < navirt_;

                            if (spin_i == spin_b && spin_a == spin_c) {
                                if (spin_a && spin_i) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) +=
                                        TEI_aa_iabc->operator()(i, a, b, c);
                                } else if (spin_a) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) +=
                                        TEI_ba_iabc->operator()(i - nalpha(), a, b - navirt_, c);
                                } else if (spin_i) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) +=
                                        TEI_ab_iabc->operator()(i, a - navirt_, b, c - navirt_);
                                } else {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) +=
                                        TEI_bb_iabc->operator()(i - nalpha(), a - navirt_, b - navirt_, c - navirt_);
                                }
                            }

                            if (spin_i == spin_c && spin_a == spin_b) {
                                if (spin_a && spin_i) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) -=
                                        TEI_aa_iabc->operator()(i, a, c, b);
                                } else if (spin_a) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) -=
                                        TEI_ba_iabc->operator()(i - nalpha(), a, c - navirt_, b);
                                } else if (spin_i) {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) -=
                                        TEI_ab_iabc->operator()(i, a - navirt_, c, b - navirt_);
                                } else {
                                    integrals_.full->W_a_x_bc_i->operator()(a, bc_ind, i) -=
                                        TEI_bb_iabc->operator()(i - nalpha(), a - navirt_, c - navirt_, b - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ia||bc>.");
        psi::timer_on("Transforming <ij||ka>.");

        {
            outfile->Printf("Transforming and sorting <ij||ka>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_ijka, TEI_ab_ijka, TEI_ba_ijka, TEI_bb_ijka;

            TEI_aa_ijka = tei_transform.contract_tei(Ca_occ, Ca_occ, Ca_occ, Ca_virt);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_ijka = TEI_aa_ijka;
                TEI_ba_ijka = TEI_aa_ijka;
                TEI_bb_ijka = TEI_aa_ijka;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_ijka = tei_transform.contract_tei(Ca_occ, Ca_occ, Cb_occ, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_ijka = tei_transform.contract_tei(Cb_occ, Cb_occ, Ca_occ, Ca_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_ijka = tei_transform.contract_tei(Cb_occ, Cb_occ, Cb_occ, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_x_k_a_ij = std::make_shared<Tensor<double, 3>>("<ij||ka>", nocc_, nvirt_,
                                                                              OrbitString::number_of_strings(2, nocc_));

            integrals_.full->W_x_k_a_ij->zero();
#pragma omp parallel for collapse(2)
            for (int k = 0; k < nocc_; k++) {
                for (int a = 0; a < nvirt_; a++) {
                    const bool spin_k = k < nalpha();
                    const bool spin_a = a < navirt_;
                    for (int i = 0, ij_ind = 0; i < nocc_; i++) {
                        const bool spin_i = i < nalpha();
                        for (int j = 0; j < i; j++, ij_ind++) {
                            const bool spin_j = j < nalpha();

                            if (spin_i == spin_k && spin_j == spin_a) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) +=
                                        TEI_aa_ijka->operator()(i, j, k, a);
                                } else if (spin_i) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) +=
                                        TEI_ab_ijka->operator()(i, j - nalpha(), k, a - navirt_);
                                } else if (spin_j) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) +=
                                        TEI_ba_ijka->operator()(i - nalpha(), j, k - nalpha(), a);
                                } else {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) +=
                                        TEI_bb_ijka->operator()(i - nalpha(), j - nalpha(), k - nalpha(), a - navirt_);
                                }
                            }

                            if (spin_i == spin_a && spin_j == spin_k) {
                                if (spin_i && spin_j) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) -=
                                        TEI_aa_ijka->operator()(j, i, k, a);
                                } else if (spin_i) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) -=
                                        TEI_ba_ijka->operator()(j - nalpha(), i, k - nalpha(), a);
                                } else if (spin_j) {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) -=
                                        TEI_ab_ijka->operator()(j, i - nalpha(), k, a - navirt_);
                                } else {
                                    integrals_.full->W_x_k_a_ij->operator()(k, a, ij_ind) -=
                                        TEI_bb_ijka->operator()(j - nalpha(), i - nalpha(), k - nalpha(), a - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ij||ka>.");
        psi::timer_on("Transforming <ia|jb>.");

        {
            outfile->Printf("Transforming and sorting <ia|jb>...\n");
            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_iajb, TEI_ab_iajb, TEI_ba_iajb, TEI_bb_iajb;

            TEI_aa_iajb = tei_transform.contract_tei(Ca_occ, Ca_occ, Ca_virt, Ca_virt);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation.\n");
                }
                TEI_ab_iajb = TEI_aa_iajb;
                TEI_ba_iajb = TEI_aa_iajb;
                TEI_bb_iajb = TEI_aa_iajb;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_iajb = tei_transform.contract_tei(Ca_occ, Ca_occ, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_iajb = tei_transform.contract_tei(Cb_occ, Cb_occ, Ca_virt, Ca_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_iajb = tei_transform.contract_tei(Cb_occ, Cb_occ, Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

            integrals_.full->W_a_j_b_i =
                std::make_shared<Tensor<double, 4>>("Sorted <ia|jb>", nvirt_, nocc_, nvirt_, nocc_);

            integrals_.full->W_a_j_b_i->zero();
#pragma omp parallel for collapse(2)
            for (int a = 0; a < nvirt_; a++) {
                for (int j = 0; j < nocc_; j++) {
                    bool spin_a = a < navirt_;
                    bool spin_j = j < nalpha();
                    for (int b = 0; b < nvirt_; b++) {
                        bool spin_b = b < navirt_;
                        for (int i = 0; i < nocc_; i++) {
                            bool spin_i = i < nalpha();

                            if (spin_i == spin_j && spin_a == spin_b) {
                                if (spin_a && spin_i) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) +=
                                        TEI_aa_iajb->operator()(i, a, j, b);
                                } else if (spin_a) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) +=
                                        TEI_ba_iajb->operator()(i - nalpha(), a, j - nalpha(), b);
                                } else if (spin_i) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) +=
                                        TEI_ab_iajb->operator()(i, a - navirt_, j, b - navirt_);
                                } else {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) +=
                                        TEI_bb_iajb->operator()(i - nalpha(), a - navirt_, j - nalpha(), b - navirt_);
                                }
                            }
                        }
                    }
                }
            }
        }

        psi::timer_off("Transforming <ia|jb>.");
        psi::timer_on("Transforming <ia|bj>.");

        {
            outfile->Printf("Transforming and sorting <ia|bj>...\n");

            std::shared_ptr<einsums::Tensor<double, 4>> TEI_aa_iabj, TEI_ab_iabj, TEI_ba_iabj, TEI_bb_iabj;
            TEI_aa_iabj = tei_transform.contract_tei(Ca_occ, Ca_virt, Ca_virt, Ca_occ);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                TEI_ab_iabj = TEI_aa_iabj;
                TEI_ba_iabj = TEI_aa_iabj;
                TEI_bb_iabj = TEI_aa_iabj;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished AA\n");
                }
                TEI_ab_iabj = tei_transform.contract_tei(Ca_occ, Ca_virt, Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished AB\n");
                }
                TEI_ba_iabj = tei_transform.contract_tei(Cb_occ, Cb_virt, Ca_virt, Ca_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BA\n");
                }
                TEI_bb_iabj = tei_transform.contract_tei(Cb_occ, Cb_virt, Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished BB\n");
                }
            }

#pragma omp parallel for collapse(2)
            for (int a = 0; a < nvirt_; a++) {
                for (int j = 0; j < nocc_; j++) {
                    bool spin_a = a < navirt_;
                    bool spin_j = j < nalpha();
                    for (int b = 0; b < nvirt_; b++) {
                        bool spin_b = b < navirt_;
                        for (int i = 0; i < nocc_; i++) {
                            bool spin_i = i < nalpha();

                            if (spin_i == spin_b && spin_a == spin_j) {
                                if (spin_a && spin_i) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) -=
                                        TEI_aa_iabj->operator()(i, a, b, j);
                                } else if (spin_a) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) -=
                                        TEI_ba_iabj->operator()(i - nalpha(), a, b - navirt_, j);
                                } else if (spin_i) {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) -=
                                        TEI_ab_iabj->operator()(i, a - navirt_, b, j - nalpha());
                                } else {
                                    integrals_.full->W_a_j_b_i->operator()(a, j, b, i) -=
                                        TEI_bb_iabj->operator()(i - nalpha(), a - navirt_, b - navirt_, j - nalpha());
                                }
                            }
                        }
                    }
                }
            }
        }
        psi::timer_off("Transforming <ia|bj>.");

        if (t1_transformed_) {
            outfile->Printf("Setting up t1-transformed integrals...\n");
            psi::timer_on("Copying t1-transformed integrals.");
            t1_integrals_.full = new detail::FullIntegrals();

            outfile->Printf("Setting up t1-transformed <ij||ab>\n");
            psi::timer_on("<ab||ij>");
            t1_integrals_.full->W_ab_ij_x_x =
                std::make_shared<einsums::Tensor<double, 2>>(*integrals_.full->W_ab_ij_x_x);
            psi::timer_off("<ab||ij>");

            outfile->Printf("Setting up t1-transformed <ab||cd>\n");
            psi::timer_on("<ab||cd>");
            t1_integrals_.full->W_ab_x_cd_x =
                std::make_shared<einsums::Tensor<double, 2>>(*integrals_.full->W_ab_x_cd_x);
            psi::timer_off("<ab||cd>");

            outfile->Printf("Setting up t1-transformed <ij||kl>\n");
            psi::timer_on("<ij||kl>");
            t1_integrals_.full->W_x_kl_x_ij =
                std::make_shared<einsums::Tensor<double, 2>>(*integrals_.full->W_x_kl_x_ij);
            psi::timer_off("<ij||kl>");

            outfile->Printf("Setting up t1-transformed <ij||ab>\n");
            psi::timer_on("<ij||ab>");
            t1_integrals_.full->W_x_x_ab_ij =
                std::make_shared<einsums::Tensor<double, 2>>(*integrals_.full->W_x_x_ab_ij);
            psi::timer_off("<ij||ab>");

            outfile->Printf("Setting up t1-transformed <ab||ci>\n");
            psi::timer_on("<ab||ci>");
            t1_integrals_.full->W_ab_i_c_x = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.full->W_ab_i_c_x);
            psi::timer_off("<ab||ci>");

            outfile->Printf("Setting up t1-transformed <ia||jk>\n");
            psi::timer_on("<ia||jk>");
            t1_integrals_.full->W_a_jk_x_i = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.full->W_a_jk_x_i);
            psi::timer_off("<ia||jk>");

            outfile->Printf("Setting up t1-transformed <ai||bc>\n");
            psi::timer_on("<ai||bc>");
            t1_integrals_.full->W_a_x_bc_i = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.full->W_a_x_bc_i);
            psi::timer_off("<ai||bc>");

            outfile->Printf("Setting up t1-transformed <ij||ka>\n");
            psi::timer_on("<ij||ka>");
            t1_integrals_.full->W_x_k_a_ij = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.full->W_x_k_a_ij);
            psi::timer_off("<ij||ka>");

            outfile->Printf("Setting up t1-transformed <ai||jb>\n");
            psi::timer_on("<ai||jb>");
            t1_integrals_.full->W_a_j_b_i = std::make_shared<einsums::Tensor<double, 4>>(*integrals_.full->W_a_j_b_i);
            psi::timer_off("<ai||jb>");
            psi::timer_off("Copying t1-transformed integrals.");
        }
    } else {
        outfile->Printf("Computing the (mu nu|Q) integrals in the new auxiliary basis.\n");
        auto aux = mintshelper_->get_basisset("RIFIT");
        auto three_index = mintshelper_->ao_eri(aux, psi::BasisSet::zero_ao_basis_set(), mintshelper_->basisset(),
                                                mintshelper_->basisset());
        auto two_index =
            mintshelper_->ao_eri(aux, psi::BasisSet::zero_ao_basis_set(), aux, psi::BasisSet::zero_ao_basis_set());

        const size_t nbf = mintshelper_->nbf();

        auto out = std::make_shared<Tensor<double, 3>>("Density Fitting Tensor", aux->nbf(), mintshelper_->nbf(),
                                                       mintshelper_->nbf());

        // Wrap the psi4 matrix in a tensor view so that we can just directly copy.
        TensorView<double, 3> psi_wrap_3_index(three_index->get_pointer(), Dim{aux->nbf(), nbf, nbf},
                                               Stride{nbf * nbf, nbf, 1});
        TensorView<double, 2> psi_wrap_2_index(two_index->get_pointer(), Dim{aux->nbf(), aux->nbf()});

        auto Jhalf = linear_algebra::pow(psi_wrap_2_index, -0.5);

        tensor_algebra::einsum(Indices{index::Q, index::mu, index::nu}, out.get(),
                               Indices{index::P, index::mu, index::nu}, psi_wrap_3_index, Indices{index::Q, index::P},
                               Jhalf);

        auto Ca_occ = (*Ca_)(All, Range{0, nalpha()}), Cb_occ = (*Cb_)(All, Range{0, nbeta()});
        auto Ca_virt = (*Ca_)(All, Range{nalpha(), nmo()}), Cb_virt = (*Cb_)(All, Range{nbeta(), nmo()});

        DFMethod tei_method{out};

        integrals_.df = new detail::DFIntegrals();
        integrals_.df->naux = aux->nbf();
        int naux = integrals_.df->naux;

        {
            outfile->Printf("Computing BQab...\n");
            std::shared_ptr<einsums::Tensor<double, 3>> B_a_Qab, B_b_Qab;
            B_a_Qab = tei_method.contract_B(Ca_virt, Ca_virt);

            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                B_b_Qab = B_a_Qab;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished A\n");
                }
                B_b_Qab = tei_method.contract_B(Cb_virt, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished B\n");
                }
            }

            integrals_.df->B_Qab = std::make_shared<Tensor<double, 3>>("B_Qab", naux, nvirt_, nvirt_);
            integrals_.df->B_Qab->zero();

            for (int a = 0; a < nvirt_; a++) {
                bool spin_a = a < navirt_;
                for (int b = 0; b < nvirt_; b++) {
                    bool spin_b = b < navirt_;
                    if (spin_a == spin_b) {
                        if (spin_a) {
                            integrals_.df->B_Qab->operator()(All, a, b) = B_a_Qab->operator()(All, a, b);
                        } else {
                            integrals_.df->B_Qab->operator()(All, a, b) =
                                B_b_Qab->operator()(All, a - navirt_, b - navirt_);
                        }
                    }
                }
            }
        }

        {
            outfile->Printf("Computing BQai...\n");
            std::shared_ptr<einsums::Tensor<double, 3>> B_a_Qai, B_b_Qai;

            B_a_Qai = tei_method.contract_B(Ca_virt, Ca_occ);
            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                B_b_Qai = B_a_Qai;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished A\n");
                }
                B_b_Qai = tei_method.contract_B(Cb_virt, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished B\n");
                }
            }

            integrals_.df->B_Qai = std::make_shared<Tensor<double, 3>>("B_Qai", naux, nvirt_, nocc_);
            integrals_.df->B_Qai->zero();

            for (int a = 0; a < nvirt_; a++) {
                bool spin_a = a < navirt_;
                for (int i = 0; i < nocc_; i++) {
                    bool spin_i = i < nalpha();
                    if (spin_a == spin_i) {
                        if (spin_a) {
                            integrals_.df->B_Qai->operator()(All, a, i) = B_a_Qai->operator()(All, a, i);
                        } else {
                            integrals_.df->B_Qai->operator()(All, a, i) =
                                B_b_Qai->operator()(All, a - navirt_, i - nalpha());
                        }
                    }
                }
            }
        }

        {
            outfile->Printf("Computing BQia...\n");
            std::shared_ptr<einsums::Tensor<double, 3>> B_a_Qia, B_b_Qia;

            B_a_Qia = tei_method.contract_B(Ca_occ, Ca_virt);
            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                B_b_Qia = B_a_Qia;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished A\n");
                }
                B_b_Qia = tei_method.contract_B(Cb_occ, Cb_virt);
                if (print_ > 2) {
                    outfile->Printf("\tFinished B\n");
                }
            }

            integrals_.df->B_Qia = std::make_shared<Tensor<double, 3>>("B_Qia", naux, nocc_, nvirt_);
            integrals_.df->B_Qia->zero();

            for (int i = 0; i < nocc_; i++) {
                bool spin_i = i < nalpha();
                for (int a = 0; a < nvirt_; a++) {
                    bool spin_a = a < navirt_;
                    if (spin_i == spin_a) {
                        if (spin_i) {
                            integrals_.df->B_Qia->operator()(All, i, a) = B_a_Qia->operator()(All, i, a);
                        } else {
                            integrals_.df->B_Qia->operator()(All, i, a) =
                                B_b_Qia->operator()(All, i - nalpha(), a - navirt_);
                        }
                    }
                }
            }
        }

        {
            outfile->Printf("Computing BQij...\n");
            std::shared_ptr<einsums::Tensor<double, 3>> B_a_Qij, B_b_Qij;
            B_a_Qij = tei_method.contract_B(Ca_occ, Ca_occ);
            if (rhf) {
                if (print_ > 2) {
                    outfile->Printf("\tFinished transformation\n");
                }
                B_b_Qij = B_a_Qij;
            } else {
                if (print_ > 2) {
                    outfile->Printf("\tFinished A\n");
                }
                B_b_Qij = tei_method.contract_B(Cb_occ, Cb_occ);
                if (print_ > 2) {
                    outfile->Printf("\tFinished B\n");
                }
            }

            integrals_.df->B_Qij = std::make_shared<Tensor<double, 3>>("B_Qij", naux, nocc_, nocc_);
            integrals_.df->B_Qij->zero();

            for (int i = 0; i < nocc_; i++) {
                bool spin_i = i < nalpha();
                for (int j = 0; j < nocc_; j++) {
                    bool spin_j = j < nalpha();
                    if (spin_i == spin_j) {
                        if (spin_i) {
                            integrals_.df->B_Qij->operator()(All, i, j) = B_a_Qij->operator()(All, i, j);
                        } else {
                            integrals_.df->B_Qij->operator()(All, i, j) =
                                B_b_Qij->operator()(All, i - nalpha(), j - nalpha());
                        }
                    }
                }
            }
        }

        outfile->Printf("Sorting density fitting integrals...\n");
        integrals_.df->B_abQ = std::make_shared<Tensor<double, 3>>("B_abQ", nvirt_, nvirt_, naux);
        integrals_.df->B_aiQ = std::make_shared<Tensor<double, 3>>("B_aiQ", nvirt_, nocc_, naux);
        integrals_.df->B_iaQ = std::make_shared<Tensor<double, 3>>("B_iaQ", nocc_, nvirt_, naux);
        integrals_.df->B_ijQ = std::make_shared<Tensor<double, 3>>("B_ijQ", nocc_, nocc_, naux);

        tensor_algebra::permute(Indices{index::a, index::b, index::Q}, integrals_.df->B_abQ.get(),
                                Indices{index::Q, index::a, index::b}, *integrals_.df->B_Qab);
        tensor_algebra::permute(Indices{index::a, index::i, index::Q}, integrals_.df->B_aiQ.get(),
                                Indices{index::Q, index::a, index::i}, *integrals_.df->B_Qai);
        tensor_algebra::permute(Indices{index::i, index::a, index::Q}, integrals_.df->B_iaQ.get(),
                                Indices{index::Q, index::i, index::a}, *integrals_.df->B_Qia);
        tensor_algebra::permute(Indices{index::i, index::j, index::Q}, integrals_.df->B_ijQ.get(),
                                Indices{index::Q, index::i, index::j}, *integrals_.df->B_Qij);

        if (t1_transformed_) {
            outfile->Printf("Setting up t1-transformed integrals...\n");
            t1_integrals_.df = new detail::DFIntegrals();
            t1_integrals_.df->naux = aux->nbf();

            t1_integrals_.df->B_Qab = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_Qab);
            t1_integrals_.df->B_Qai = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_Qai);
            t1_integrals_.df->B_Qia = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_Qia);
            t1_integrals_.df->B_Qij = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_Qij);

            t1_integrals_.df->B_abQ = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_abQ);
            t1_integrals_.df->B_aiQ = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_aiQ);
            t1_integrals_.df->B_iaQ = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_iaQ);
            t1_integrals_.df->B_ijQ = std::make_shared<einsums::Tensor<double, 3>>(*integrals_.df->B_ijQ);
        }
    }
    psi::timer_off("Transforming two-electron integrals atomic orbital to spin orbital.");
    outfile->Printf("Done!\n");
}
}  // namespace psi::general_cc
