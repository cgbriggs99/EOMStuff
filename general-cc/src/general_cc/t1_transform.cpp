/*
 * t1_transform.cpp
 *
 *  Created on: Jul 28, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <general_cc/tei_transform.hpp>
#include <general_cc/orbit-string.hpp>
#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>
#include <Einsums/TensorAlgebra.hpp>
#include <Einsums/TensorAlgebra/TensorAlgebra.hpp>
#include <Einsums/TensorAlgebra/Permute.hpp>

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

#include <format>
#include <fmt/color.h>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include <fmt/std.h>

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
MAKE_INDEX(jk)
MAKE_INDEX(kl)
MAKE_INDEX(ab)
MAKE_INDEX(bc)
MAKE_INDEX(cd)

namespace psi::general_cc {

void GeneralCC::t1_W_ab_ij_x_x(const einsums::Tensor<signed char, 2>& oo_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                               const einsums::Tensor<signed char, 2>& vv_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ab||ij>.\n");

    psi::timer_on("T1-transforming <ab||ij>.");

    {
        einsums::Tensor<double, 3> Wabie{"Temp Wabie", (nvirt_ * (nvirt_ - 1)) / 2, nocc_, nvirt_};

        psi::timer_on("Step 1: Form Wabie = <ab||ie> + 1/2 ~<ab||fe> Tif");
        tensor_algebra::permute(Indices{index::ab, index::i, index::e}, &Wabie, Indices{index::ab, index::i, index::e},
                                *integrals_.full->W_ab_i_c_x);

        for (int f = 0; f < nvirt_; f++) {
            auto t1_view = (*t1_amps_)(f, All);
#pragma omp parallel for
            for (auto e = 0; e < nvirt_; e++) {
                if (f == e) {
                    continue;
                }

                auto out_view = Wabie(All, All, e);
                auto in_view = (*t1_integrals_.full->W_ab_x_cd_x)(All, vv_inds(f, e));

                tensor_algebra::einsum(1.0, Indices{index::ab, index::i}, &out_view, 0.5 * vv_mults(f, e),
                                       Indices{index::ab}, in_view, Indices{index::i}, t1_view);
            }
        }

        psi::timer_off("Step 1: Form Wabie = <ab||ie> + 1/2 ~<ab||fe> Tif");

        einsums::Tensor<double, 4> Wmbie{"Temp Wmbie", nocc_, nvirt_, nocc_, nvirt_};

        psi::timer_on("Step 2: Form Wmbie = -<mb||ie> + 1/2 <mn||ie> Tnb");

        tensor_algebra::permute(0.0, Indices{index::m, index::b, index::i, index::e}, &Wmbie, -1.0,
                                Indices{index::b, index::i, index::e, index::m}, *integrals_.full->W_a_j_b_i);

        for (int n = 0; n < nocc_; n++) {
            auto t1_view = (*t1_amps_)(All, n);

#pragma omp parallel for
            for (int m = 0; m < nocc_; m++) {
                if (m == n) {
                    continue;
                }

                auto out_view = Wmbie(m, All, All, All);
                auto in_view = (*integrals_.full->W_x_k_a_ij)(All, All, oo_inds(m, n));

                tensor_algebra::einsum(1.0, Indices{index::b, index::i, index::e}, &out_view, 0.5 * oo_mults(m, n),
                                       Indices{index::i, index::e}, in_view, Indices{index::b}, t1_view);
            }
        }

        psi::timer_off("Step 2: Form Wmbie = -<mb||ie> + 1/2 <mn||ie> Tnb");

        psi::timer_on("Step 3: Wabie += Wmbie Tma");

        for (int a = 0; a < nvirt_; a++) {
            auto t1_view = (*t1_amps_)(a, All);
            for (int b = 0; b < nvirt_; b++) {
                if (a == b) {
                    continue;
                }

                auto out_view = Wabie(vv_inds(a, b), All, All);
                auto in_view = Wmbie(All, b, All, All);

                tensor_algebra::einsum(1.0, Indices{index::i, index::e}, &out_view, static_cast<double>(vv_mults(a, b)),
                                       Indices{index::m, index::i, index::e}, in_view, Indices{index::m}, t1_view);
            }
        }

        psi::timer_off("Step 3: Wabie += Wmbie Tma");

        psi::timer_on("Step 4: Wabie Tje");

        for (int j = 0; j < nocc_; j++) {
            auto t1_view = (*t1_amps_)(All, j);
            for (int i = 0; i < nocc_; i++) {
                if (i == j) {
                    continue;
                }

                auto out_view = (*t1_integrals_.full->W_ab_ij_x_x)(All, oo_inds(i, j));
                auto in_view = Wabie(All, i, All);

                tensor_algebra::einsum(1.0, Indices{index::ab}, &out_view, static_cast<double>(oo_mults(i, j)),
                                       Indices{index::ab, index::e}, in_view, Indices{index::e}, t1_view);
            }
        }

        psi::timer_off("Step 4: Wabie Tje");
    }

    {
        einsums::Tensor<double, 3> Wmbij{"Temp Wmbij", nocc_, nvirt_, (nocc_ * (nocc_ - 1)) / 2};

        psi::timer_on("Step 5: Form Wmbij = -<mb||ij> + 1/2 <mn||ij> Tnb");

        tensor_algebra::permute(0.0, Indices{index::m, index::b, index::ij}, &Wmbij, -1.0,
                                Indices{index::b, index::ij, index::m}, *integrals_.full->W_a_jk_x_i);

        for (int n = 0; n < nocc_; n++) {
            auto t1_view = (*t1_amps_)(All, n);
#pragma omp parallel for
            for (int m = 0; m < nocc_; m++) {
                if (m == n) {
                    continue;
                }

                auto out_view = Wmbij(m, All, All);
                auto in_view = (*integrals_.full->W_x_kl_x_ij)(All, oo_inds(m, n));

                tensor_algebra::einsum(1.0, Indices{index::b, index::ij}, &out_view, 0.5 * oo_mults(m, n),
                                       Indices{index::ij}, in_view, Indices{index::b}, t1_view);
            }
        }

        psi::timer_off("Step 5: Form Wmbij = -<mb||ij> + 1/2 <mn||ij> Tnb");

        psi::timer_on("Step 6: Wmbij Tma");

        for (int a = 0; a < nvirt_; a++) {
            auto t1_view = (*t1_amps_)(a, All);
            for (int b = 0; b < nvirt_; b++) {
                if (a == b) {
                    continue;
                }
                auto out_view = (*t1_integrals_.full->W_ab_ij_x_x)(vv_inds(a, b), All);
                auto in_view = Wmbij(All, b, All);

                tensor_algebra::einsum(1.0, Indices{index::ij}, &out_view, static_cast<double>(vv_mults(a, b)),
                                       Indices{index::m, index::ij}, in_view, Indices{index::m}, t1_view);
            }
        }

        psi::timer_off("Step 6: Wmbij Tma");
    }
    psi::timer_off("T1-transforming <ab||ij>.");
}

void GeneralCC::t1_W_ab_x_cd_x(const einsums::Tensor<signed char, 2>& oo_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                               const einsums::Tensor<signed char, 2>& vv_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ab||cd>.\n");

    psi::timer_on("T1-transforming <ab||cd>.");
    psi::timer_on("Step 1: -1/2 (<mb||cd> + ~<mb||cd>) Tma");

    for (int a = 0; a < nvirt_; a++) {
        auto t1_view = (*t1_amps_)(a, All);
        for (int b = 0; b < nvirt_; b++) {
            if (a == b) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_ab_x_cd_x)(vv_inds(a, b), All);
            auto in_view = (*integrals_.full->W_a_x_bc_i)(b, All, All);
            auto t1_in_view = (*t1_integrals_.full->W_a_x_bc_i)(b, All, All);

            tensor_algebra::einsum(1.0, Indices{index::cd}, &out_view, -0.5 * vv_mults(a, b),
                                   Indices{index::cd, index::m}, in_view, Indices{index::m}, t1_view);
            tensor_algebra::einsum(1.0, Indices{index::cd}, &out_view, -0.5 * vv_mults(a, b),
                                   Indices{index::cd, index::m}, t1_in_view, Indices{index::m}, t1_view);
        }
    }
    psi::timer_off("Step 1: -1/2 (<mb||cd> + ~<mb||cd>) Tma");
    psi::timer_off("T1-transforming <ab||cd>.");
}

void GeneralCC::t1_W_x_kl_x_ij(const einsums::Tensor<signed char, 2>& oo_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                               const einsums::Tensor<signed char, 2>& vv_mults,
                               const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ij||kl>.\n");

    psi::timer_on("T1-transforming <ij||kl>.");
    psi::timer_on("Step 1: 1/2 (<ij||el> + ~<ij||el>) Tke");

    for (int k = 0; k < nocc_; k++) {
        auto t1_view = (*t1_amps_)(All, k);
        for (int l = 0; l < nocc_; l++) {
            if (k == l) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_x_kl_x_ij)(oo_inds(k, l), All);
            auto in_view = (*integrals_.full->W_x_k_a_ij)(l, All, All);
            auto t1_in_view = (*t1_integrals_.full->W_x_k_a_ij)(l, All, All);

            tensor_algebra::einsum(1.0, Indices{index::ij}, &out_view, 0.5 * oo_mults(k, l),
                                   Indices{index::e, index::ij}, in_view, Indices{index::e}, t1_view);
            tensor_algebra::einsum(1.0, Indices{index::ij}, &out_view, 0.5 * oo_mults(k, l),
                                   Indices{index::e, index::ij}, t1_in_view, Indices{index::e}, t1_view);
        }
    }
    psi::timer_off("Step 1: 1/2 (<ij||el> + ~<ij||el>) Tke");
    psi::timer_off("T1-transforming <ij||kl>.");
}

void GeneralCC::t1_W_ab_i_c_x(const einsums::Tensor<signed char, 2>& oo_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                              const einsums::Tensor<signed char, 2>& vv_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ab||ic>.\n");

    psi::timer_on("T1-transforming <ab||ic>.");

    psi::timer_on("Step 1: ~<ab||ec> Tie");

    for (int e = 0; e < nvirt_; e++) {
        auto t1_view = (*t1_amps_)(e, All);
#pragma omp parallel for
        for (int c = 0; c < nvirt_; c++) {
            if (c == e) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_ab_i_c_x)(All, All, c);
            auto in_view = (*t1_integrals_.full->W_ab_x_cd_x)(All, vv_inds(e, c));

            tensor_algebra::einsum(1.0, Indices{index::ab, index::i}, &out_view, static_cast<double>(vv_mults(e, c)),
                                   Indices{index::ab}, in_view, Indices{index::i}, t1_view);
        }
    }
    psi::timer_off("Step 1: ~<ab||ec> Tie");

    psi::timer_on("Step 2: Form -<mb||ic> + 1/2 <mn||ic> Tnb");

    einsums::Tensor<double, 4> Wmbic{"Temp Wmbic", nocc_, nvirt_, nocc_, nvirt_};

    tensor_algebra::permute(0.0, Indices{index::m, index::b, index::i, index::c}, &Wmbic, -1.0,
                            Indices{index::b, index::i, index::c, index::m}, *integrals_.full->W_a_j_b_i);

    for (int n = 0; n < nocc_; n++) {
        auto t1_view = (*t1_amps_)(All, n);
#pragma omp parallel for
        for (int m = 0; m < nocc_; m++) {
            auto out_view = Wmbic(m, All, All, All);
            auto in_view = (*integrals_.full->W_x_k_a_ij)(All, All, oo_inds(m, n));

            tensor_algebra::einsum(1.0, Indices{index::b, index::i, index::c}, &out_view, 0.5 * oo_mults(m, n),
                                   Indices{index::i, index::c}, in_view, Indices{index::b}, t1_view);
        }
    }

    psi::timer_off("Step 2: Form -<mb||ic> + 1/2 <mn||ic> Tnb");

    psi::timer_on("Step 3: Wmbic Tma");

    for (int a = 0; a < nvirt_; a++) {
        auto t1_view = (*t1_amps_)(a, All);
        for (int b = 0; b < nvirt_; b++) {
            if (a == b) {
                continue;
            }

            auto out_view = (*t1_integrals_.full->W_ab_i_c_x)(vv_inds(a, b), All, All);
            auto in_view = Wmbic(All, b, All, All);

            tensor_algebra::einsum(1.0, Indices{index::i, index::c}, &out_view, static_cast<double>(vv_inds(a, b)),
                                   Indices{index::m, index::i, index::c}, in_view, Indices{index::m}, t1_view);
        }
    }
    psi::timer_off("Step 3: Wmbic Tma");

    psi::timer_off("T1-transforming <ab||ic>.");
}

void GeneralCC::t1_W_a_jk_x_i(const einsums::Tensor<signed char, 2>& oo_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                              const einsums::Tensor<signed char, 2>& vv_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ia||jk>.\n");

    psi::timer_on("T1-transforming <ia||jk>.");

    psi::timer_on("Step 1: Form <ia||je> + 1/2 <ia||ef> Tjf");

    einsums::Tensor<double, 4> Wjaie{"Temp Wjaie", nocc_, nvirt_, nocc_, nvirt_};

    tensor_algebra::permute(Indices{index::j, index::a, index::i, index::e}, &Wjaie,  
                            Indices{index::a, index::j, index::e, index::i}, *integrals_.full->W_a_j_b_i);

    for (int f = 0; f < nvirt_; f++) {
        auto t1_view = (*t1_amps_)(f, All);
#pragma omp parallel for
        for (int e = 0; e < nvirt_; e++) {
            if (e == f) {
                continue;
            }

            auto out_view = Wjaie(All, All, All, e);
            auto in_view = (*integrals_.full->W_a_x_bc_i)(All, vv_inds(e, f), All);

            tensor_algebra::einsum(1.0, Indices{index::j, index::a, index::i}, &out_view, 0.5 * vv_mults(e, f),
                                   Indices{index::a, index::i}, in_view, Indices{index::j}, t1_view);
        }
    }

    psi::timer_off("Step 1: Form <ia||je> + 1/2 <ia||ef> Tjf");

    psi::timer_on("Step 2: Wjaie Tke");
    for (int k = 0; k < nocc_; k++) {
        auto t1_view = (*t1_amps_)(All, k);
        for (int j = 0; j < nocc_; j++) {
            if (j == k) {
                continue;
            }

            auto out_view = (*t1_integrals_.full->W_a_jk_x_i)(All, oo_inds(j, k), All);
            auto in_view = Wjaie(j, All, All, All);

            tensor_algebra::einsum(1.0, Indices{index::a, index::i}, &out_view, static_cast<double>(oo_mults(j, k)),
                                   Indices{index::a, index::i, index::e}, in_view, Indices{index::e}, t1_view);
        }
    }

    psi::timer_off("Step 2: Wjaie Tke");

    psi::timer_on("Step 3: -~<im||jk> Tma");

    for (int m = 0; m < nocc_; m++) {
        auto t1_view = (*t1_amps_)(All, m);
#pragma omp parallel for
        for (int i = 0; i < nocc_; i++) {
            if (i == m) {
                continue;
            }

            auto out_view = (*t1_integrals_.full->W_a_jk_x_i)(All, All, i);
            auto in_view = (*t1_integrals_.full->W_x_kl_x_ij)(All, oo_inds(i, m));

            tensor_algebra::einsum(1.0, Indices{index::a, index::jk}, &out_view, -static_cast<double>(oo_mults(i, m)),
                                   Indices{index::jk}, in_view, Indices{index::a}, t1_view);
        }
    }

    psi::timer_off("Step 3: -~<im||jk> Tma");

    psi::timer_off("T1-transforming <ia||jk>.");
}

void GeneralCC::t1_W_a_x_bc_i(const einsums::Tensor<signed char, 2>& oo_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                              const einsums::Tensor<signed char, 2>& vv_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ia||bc>.\n");

    psi::timer_on("T1-transforming <ia||bc>.");
    psi::timer_on("Step 1: -<im||bc> Tma");

    for (int m = 0; m < nocc_; m++) {
        auto t1_view = (*t1_amps_)(All, m);
#pragma omp parallel for
        for (int i = 0; i < nocc_; i++) {
            if (i == m) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_a_x_bc_i)(All, All, i);
            auto in_view = (*integrals_.full->W_x_x_ab_ij)(All, oo_inds(i, m));

            tensor_algebra::einsum(1.0, Indices{index::a, index::bc}, &out_view, -static_cast<double>(oo_mults(i, m)),
                                   Indices{index::bc}, in_view, Indices{index::a}, t1_view);
        }
    }
    psi::timer_off("Step 1: -<im||bc> Tma");
    psi::timer_off("T1-transforming <ia||bc>.");
}

void GeneralCC::t1_W_x_k_a_ij(const einsums::Tensor<signed char, 2>& oo_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                              const einsums::Tensor<signed char, 2>& vv_mults,
                              const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ij||ak>.\n");

    psi::timer_on("T1-transforming <ij||ak>.");
    psi::timer_on("Step 1: <ij||ae> Tke");

    for (int e = 0; e < nvirt_; e++) {
        auto t1_view = (*t1_amps_)(e, All);
#pragma omp parallel for
        for (int a = 0; a < nvirt_; a++) {
            if (a == e) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_x_k_a_ij)(All, a, All);
            auto in_view = (*integrals_.full->W_x_x_ab_ij)(vv_inds(a, e), All);
            tensor_algebra::einsum(1.0, Indices{index::k, index::ij}, &out_view, static_cast<double>(vv_mults(e, a)),
                                   Indices{index::ij}, in_view, Indices{index::k}, t1_view);
        }
    }
    psi::timer_off("Step 1: <ij||ae> Tke");
    psi::timer_off("T1-transforming <ij||ak>.");
}
void GeneralCC::t1_W_a_j_b_i(const einsums::Tensor<signed char, 2>& oo_mults,
                             const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                             const einsums::Tensor<signed char, 2>& vv_mults,
                             const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming <ia||jb>.\n");

    psi::timer_on("T1-transforming <ia||jb>.");

    psi::timer_on("Step 1: -~<im||jb> Tma");

    for (int m = 0; m < nocc_; m++) {
        auto t1_view = (*t1_amps_)(All, m);
#pragma omp parallel for
        for (int i = 0; i < nocc_; i++) {
            if (i == m) {
                continue;
            }
            auto out_view = (*t1_integrals_.full->W_a_j_b_i)(All, All, All, i);
            auto in_view = (*t1_integrals_.full->W_x_k_a_ij)(All, All, oo_inds(i, m));

            tensor_algebra::einsum(1.0, Indices{index::a, index::j, index::b}, &out_view,
                                   -static_cast<double>(oo_mults(i, m)), Indices{index::j, index::b}, in_view,
                                   Indices{index::a}, t1_view);
        }
    }
    psi::timer_off("Step 1: -~<im||jb> Tma");

    psi::timer_on("Step 2: <ia||eb> Tje");

    for (int e = 0; e < nvirt_; e++) {
        auto t1_view = (*t1_amps_)(e, All);
#pragma omp parallel for
        for (int b = 0; b < nvirt_; b++) {
            if (b == e) {
                continue;
            }

            auto out_view = (*t1_integrals_.full->W_a_j_b_i)(All, All, b, All);
            auto in_view = (*integrals_.full->W_a_x_bc_i)(All, vv_inds(e, b), All);

            tensor_algebra::einsum(1.0, Indices{index::a, index::j, index::i}, &out_view,
                                   static_cast<double>(vv_mults(e, b)), Indices{index::a, index::i}, in_view,
                                   Indices{index::j}, t1_view);
        }
    }
    psi::timer_off("Step 2: <ia||eb> Tje");

    psi::timer_off("T1-transforming <ia||jb>.");
}

void GeneralCC::t1_Fij(const einsums::Tensor<signed char, 2>& oo_mults, const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                       const einsums::Tensor<signed char, 2>& vv_mults, const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming Fij.\n");
    psi::timer_on("T1-transforming Fij.");
    psi::timer_on("Step 1: Fie Tje.");
    tensor_algebra::einsum(1.0, Indices{index::i, index::j}, t1_F_ij_.get(), 1.0, Indices{index::e, index::j},
                           *t1_amps_, Indices{index::i, index::e}, *t1_F_ia_);
    psi::timer_off("Step 1: Fie Tje.");
    psi::timer_on("Step 2: <ik||je>Tke.");

    for (int i = 0; i < nocc_; i++) {
        auto F_view = (*t1_F_ij_)(i, All);
        for (int k = 0; k < nocc_; k++) {
            if (oo_mults(i, k) == 0) {
                continue;
            }
            auto W_view = (*integrals_.full->W_x_k_a_ij)(All, All, oo_inds(i, k));
            auto t1_view = (*t1_amps_)(All, k);
            tensor_algebra::einsum(1.0, Indices{index::j}, &F_view, static_cast<double>(oo_mults(i, k)),
                                   Indices{index::j, index::e}, W_view, Indices{index::e}, t1_view);
        }
    }
    psi::timer_off("Step 2: <ik||je>Tke.");
    psi::timer_off("T1-transforming Fij.");
}
void GeneralCC::t1_Fab(const einsums::Tensor<signed char, 2>& oo_mults, const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                       const einsums::Tensor<signed char, 2>& vv_mults, const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming Fab.\n");
    psi::timer_on("T1-transforming Fab.");
    psi::timer_on("Step 1: Fmb Tma.");
    tensor_algebra::einsum(1.0, Indices{index::a, index::b}, t1_F_ab_.get(), -1.0, Indices{index::m, index::b},
                           *t1_F_ia_, Indices{index::a, index::m}, *t1_amps_);
    psi::timer_off("Step 1: Fmb Tma.");

    psi::timer_on("Step 2: <ak||be>Tke.");
    for (int b = 0; b < nvirt_; b++) {
        auto F_view = (*t1_F_ab_)(All, b);

        for (int e = 0; e < nvirt_; e++) {
            if (vv_mults(b, e) == 0) {
                continue;
            }

            auto W_view = (*integrals_.full->W_a_x_bc_i)(All, vv_inds(b, e), All);
            auto t1_view = (*t1_amps_)(e, All);
            tensor_algebra::einsum(1.0, Indices{index::a}, &F_view, static_cast<double>(vv_mults(b, e)),
                                   Indices{index::a, index::k}, W_view, Indices{index::k}, t1_view);
        }
    }
    psi::timer_off("Step 2: <ak||be>Tke.");
    psi::timer_off("T1-transforming Fab.");
}

void GeneralCC::t1_Fai(const einsums::Tensor<signed char, 2>& oo_mults, const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                       const einsums::Tensor<signed char, 2>& vv_mults, const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming Fai.\n");
    psi::timer_on("T1-transforming Fai.");
    psi::timer_on("Step 1: Fae Tie.");
    tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), 1.0, Indices{index::a, index::e},
                           *t1_F_ab_, Indices{index::e, index::i}, *t1_amps_);
    psi::timer_off("Step 1: Fae Tie.");

    psi::timer_on("Step 2: Fme Tie Tma.");
    {
        Tensor<double, 2> temp_mi{"temp oo", nocc_, nocc_};

        temp_mi = *t1_F_ij_;

        tensor_algebra::einsum(1.0, Indices{index::m, index::i}, &temp_mi, -1.0, Indices{index::m, index::e}, *t1_F_ia_,
                               Indices{index::e, index::i}, *t1_amps_);

        tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), -1.0, Indices{index::m, index::i},
                               temp_mi, Indices{index::a, index::m}, *t1_amps_);
    }
    psi::timer_off("Step 2: Fme Tie Tma.");

    psi::timer_on("Step 3: <ak||ie> Tke.");
    tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), 1.0,
                           Indices{index::a, index::i, index::e, index::k}, *integrals_.full->W_a_j_b_i,
                           Indices{index::e, index::k}, *t1_amps_);
    psi::timer_off("Step 3: <ak||ie> Tke.");
    psi::timer_off("T1-transforming Fai.");
}

void GeneralCC::t1_Fia(const einsums::Tensor<signed char, 2>& oo_mults, const einsums::Tensor<ptrdiff_t, 2>& oo_inds,
                       const einsums::Tensor<signed char, 2>& vv_mults, const einsums::Tensor<ptrdiff_t, 2>& vv_inds) {
    log(3, "T1-transforming Fia.\n");
    psi::timer_on("T1-transform Fia.");
    for (int k = 0; k < nocc_; k++) {
        for (int e = 0; e < nvirt_; e++) {
            for (int i = 0; i < nocc_; i++) {
                for (int a = 0; a < nvirt_; a++) {
                    t1_F_ia_->subscript(i, a) += oo_mults(k, i) * vv_mults(e, a) * t1_amps_->subscript(e, k) *
                                                 integrals_.full->W_x_x_ab_ij->subscript(vv_inds(e, a), oo_inds(i, k));
                }
            }
        }
    }
    psi::timer_off("T1-transform Fia.");
}

void GeneralCC::t1_transform() {
    psi::timer_on("T1 transformation.");
    if (!t1_F_ab_) {
        t1_F_ab_ = std::make_shared<einsums::Tensor<double, 2>>("t1 Fab", nvirt_, nvirt_);
    }
    if (!t1_F_ij_) {
        t1_F_ij_ = std::make_shared<einsums::Tensor<double, 2>>("t1 Fij", nocc_, nocc_);
    }
    if (!t1_F_ia_) {
        t1_F_ia_ = std::make_shared<einsums::Tensor<double, 2>>("t1 Fia", nocc_, nvirt_);
    }
    if (!t1_F_ai_) {
        t1_F_ai_ = std::make_shared<einsums::Tensor<double, 2>>("t1 Fai", nvirt_, nocc_);
    }

    if (F_ab_) {
        *t1_F_ab_ = *F_ab_;
    } else {
        t1_F_ab_->zero();
    }

    if (F_ij_) {
        *t1_F_ij_ = *F_ij_;
    } else {
        t1_F_ij_->zero();
    }

    if (F_ia_) {
        *t1_F_ia_ = *F_ia_;
    } else {
        t1_F_ia_->zero();
    }

    if (F_ai_) {
        *t1_F_ai_ = *F_ai_;
    } else {
        t1_F_ai_->zero();
    }

    if (integral_type_ == FULL) {
        if (t1_integrals_.full == nullptr) {
            log(3, "Reinitializing the transformed integrals.\n");
            t1_integrals_.full = new detail::FullIntegrals();

            // First one is trivial.
            t1_integrals_.full->W_x_x_ab_ij = integrals_.full->W_x_x_ab_ij;

            t1_integrals_.full->W_ab_ij_x_x =
                std::make_shared<Tensor<double, 2>>("Sorted t1 <ab||ij>", OrbitString::number_of_strings(2, nvirt_),
                                                    OrbitString::number_of_strings(2, nocc_));

            t1_integrals_.full->W_ab_x_cd_x =
                std::make_shared<Tensor<double, 2>>("Sorted t1 <ab||cd>", OrbitString::number_of_strings(2, nvirt_),
                                                    OrbitString::number_of_strings(2, nvirt_));

            t1_integrals_.full->W_x_kl_x_ij =
                std::make_shared<Tensor<double, 2>>("Sorted t1 <ij||kl>", OrbitString::number_of_strings(2, nocc_),
                                                    OrbitString::number_of_strings(2, nocc_));

            t1_integrals_.full->W_ab_i_c_x = std::make_shared<Tensor<double, 3>>(
                "Sorted t1 <ab||ci>", OrbitString::number_of_strings(2, nvirt_), nocc_, nvirt_);

            t1_integrals_.full->W_a_jk_x_i = std::make_shared<Tensor<double, 3>>(
                "Sorted t1 <ia||jk>", nvirt_, OrbitString::number_of_strings(2, nocc_), nocc_);

            t1_integrals_.full->W_a_x_bc_i = std::make_shared<Tensor<double, 3>>(
                "Sorted t1 <ai||bc>", nvirt_, OrbitString::number_of_strings(2, nvirt_), nocc_);

            t1_integrals_.full->W_x_k_a_ij = std::make_shared<Tensor<double, 3>>(
                "Sorted t1 <ij||ka>", nocc_, nvirt_, OrbitString::number_of_strings(2, nocc_));
            t1_integrals_.full->W_a_j_b_i =
                std::make_shared<Tensor<double, 4>>("Sorted t1 <ai||jb>", nvirt_, nocc_, nvirt_, nocc_);
        }

        log(3, "Setting the initial values for the transformed integrals.\n");
        *t1_integrals_.full->W_ab_ij_x_x = *integrals_.full->W_ab_ij_x_x;
        *t1_integrals_.full->W_ab_x_cd_x = *integrals_.full->W_ab_x_cd_x;
        *t1_integrals_.full->W_x_kl_x_ij = *integrals_.full->W_x_kl_x_ij;
        *t1_integrals_.full->W_ab_i_c_x = *integrals_.full->W_ab_i_c_x;
        *t1_integrals_.full->W_a_jk_x_i = *integrals_.full->W_a_jk_x_i;
        *t1_integrals_.full->W_a_x_bc_i = *integrals_.full->W_a_x_bc_i;
        *t1_integrals_.full->W_x_k_a_ij = *integrals_.full->W_x_k_a_ij;
        *t1_integrals_.full->W_a_j_b_i = *integrals_.full->W_a_j_b_i;

        auto [oo_mults, oo_inds] = get_product_table(1, 1, nocc_);
        auto [vv_mults, vv_inds] = get_product_table(1, 1, nvirt_);

        // Contract.

        // Fia
        t1_Fia(oo_mults, oo_inds, vv_mults, vv_inds);

        // Fij
        t1_Fij(oo_mults, oo_inds, vv_mults, vv_inds);

        // Fab
        t1_Fab(oo_mults, oo_inds, vv_mults, vv_inds);

        // Fai
        t1_Fai(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ij||ka>
        t1_W_x_k_a_ij(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ia||bc>
        t1_W_a_x_bc_i(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ij||kl>
        t1_W_x_kl_x_ij(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ab||cd>
        t1_W_ab_x_cd_x(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ia||jb>
        t1_W_a_j_b_i(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ia||jk>
        t1_W_a_jk_x_i(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ab||ic>
        t1_W_ab_i_c_x(oo_mults, oo_inds, vv_mults, vv_inds);

        // ~<ab||ij>
        t1_W_ab_ij_x_x(oo_mults, oo_inds, vv_mults, vv_inds);
    } else {
        if (t1_integrals_.df == nullptr) {
            t1_integrals_.df = new detail::DFIntegrals();

            t1_integrals_.df->naux = integrals_.df->naux;

            t1_integrals_.df->B_Qia =
                integrals_.df->B_Qia;  // These two are always equal, so they can alias each other.

            t1_integrals_.df->B_Qab =
                std::make_shared<Tensor<double, 3>>("t1 B_Qab", t1_integrals_.df->naux, nvirt_, nvirt_);
            t1_integrals_.df->B_Qai =
                std::make_shared<Tensor<double, 3>>("t1 B_Qai", t1_integrals_.df->naux, nvirt_, nocc_);
            t1_integrals_.df->B_Qij =
                std::make_shared<Tensor<double, 3>>("t1 B_Qij", t1_integrals_.df->naux, nocc_, nocc_);

            t1_integrals_.df->B_abQ =
                std::make_shared<Tensor<double, 3>>("t1 B_abQ", nvirt_, nvirt_, t1_integrals_.df->naux);
            t1_integrals_.df->B_aiQ =
                std::make_shared<Tensor<double, 3>>("t1 B_aiQ", nvirt_, nocc_, t1_integrals_.df->naux);
            t1_integrals_.df->B_iaQ =
                std::make_shared<Tensor<double, 3>>("t1 B_iaQ", nocc_, nvirt_, t1_integrals_.df->naux);
            t1_integrals_.df->B_ijQ =
                std::make_shared<Tensor<double, 3>>("t1 B_ijQ", nocc_, nocc_, t1_integrals_.df->naux);
        }

        Tensor<double, 1> tbQke{"tke bQke", integrals_.df->naux};
        Tensor<double, 2> tbQie{"tke bQie", nocc_, nocc_}, tbQae{"tke bQae", nvirt_, nocc_};

        Tensor<double, 2> t1_sort{"t1 sort", nocc_, nvirt_};

        // Sort the t1 integrals.
        tensor_algebra::permute(Indices{index::i, index::a}, &t1_sort, Indices{index::a, index::i}, *t1_amps_);

        // Compute the first intermediate.
        tensor_algebra::einsum(Indices{index::Q}, &tbQke, Indices{index::Q, index::k, index::e}, *integrals_.df->B_Qia,
                               Indices{index::k, index::e}, t1_sort);

        // Fia term 2
        tensor_algebra::einsum(1.0, Indices{index::i, index::a}, t1_F_ia_.get(), 1.0,
                               Indices{index::Q, index::i, index::a}, *integrals_.df->B_Qia, Indices{index::Q}, tbQke);

        // Fij term 3
        tensor_algebra::einsum(1.0, Indices{index::i, index::j}, t1_F_ij_.get(), 1.0,
                               Indices{index::Q, index::i, index::j}, *integrals_.df->B_Qij, Indices{index::Q}, tbQke);

        // Fab term 3
        tensor_algebra::einsum(1.0, Indices{index::a, index::b}, t1_F_ab_.get(), 1.0,
                               Indices{index::Q, index::a, index::b}, *integrals_.df->B_Qab, Indices{index::Q}, tbQke);

        // Fai term 4
        tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), 1.0,
                               Indices{index::Q, index::a, index::i}, *integrals_.df->B_Qai, Indices{index::Q}, tbQke);

        for (int Q = 0; Q < integrals_.df->naux; Q++) {
            auto B_ia_view = (*integrals_.df->B_Qia)(Q, All, All);
            auto B_ij_view = (*integrals_.df->B_Qij)(Q, All, All);
            auto B_ab_view = (*integrals_.df->B_Qab)(Q, All, All);
            auto B_ai_view = (*integrals_.df->B_Qai)(Q, All, All);
            // Compute the second intermediate.
            tensor_algebra::einsum(Indices{index::i, index::j}, &tbQie, Indices{index::i, index::e}, B_ia_view,
                                   Indices{index::e, index::j}, *t1_amps_);
            // Compute the third intermediate.
            tensor_algebra::einsum(Indices{index::a, index::i}, &tbQae, Indices{index::a, index::e}, B_ab_view,
                                   Indices{index::e, index::i}, *t1_amps_);

            // Fia term 3
            tensor_algebra::einsum(1.0, Indices{index::i, index::a}, t1_F_ia_.get(), -1.0, Indices{index::k, index::a},
                                   B_ia_view, Indices{index::i, index::k}, tbQie);

            // Fij term 4
            tensor_algebra::einsum(1.0, Indices{index::i, index::j}, t1_F_ij_.get(), -1.0, Indices{index::k, index::j},
                                   B_ij_view, Indices{index::i, index::k}, tbQie);

            // Fab term 4
            tensor_algebra::einsum(1.0, Indices{index::a, index::b}, t1_F_ab_.get(), -1.0, Indices{index::k, index::b},
                                   B_ia_view, Indices{index::a, index::k}, tbQae);

            // Fai term 5
            tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), -1.0, Indices{index::k, index::i},
                                   B_ij_view, Indices{index::a, index::k}, tbQae);
        }

        // Fia is done.

        // Fij term 2
        tensor_algebra::einsum(1.0, Indices{index::i, index::j}, t1_F_ij_.get(), 1.0, Indices{index::i, index::e},
                               *t1_F_ia_, Indices{index::e, index::j}, *t1_amps_);
        // Fij is done

        // Fab term 2
        tensor_algebra::einsum(1.0, Indices{index::a, index::b}, t1_F_ab_.get(), -1.0, Indices{index::m, index::b},
                               *t1_F_ia_, Indices{index::a, index::m}, *t1_amps_);
        // Fab is done.

        // Fai term 2
        tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), 1.0, Indices{index::a, index::e},
                               *t1_F_ab_, Indices{index::e, index::i}, *t1_amps_);

        // Fai term 3
        auto& temp_oo = tbQie;  // Reuse temporary storage.

        temp_oo = *t1_F_ij_;

        tensor_algebra::einsum(1.0, Indices{index::m, index::i}, &temp_oo, -1.0, Indices{index::m, index::e}, *t1_F_ia_,
                               Indices{index::e, index::i}, *t1_amps_);

        tensor_algebra::einsum(1.0, Indices{index::a, index::i}, t1_F_ai_.get(), -1.0, Indices{index::m, index::i},
                               temp_oo, Indices{index::a, index::m}, *t1_amps_);
        // Fai is done.

        // Two-electron terms.
        // Skip bQia since it never changes.

        // bQij
        *t1_integrals_.df->B_Qij = *integrals_.df->B_Qij;  // term 1

        // term 2
        tensor_algebra::einsum(1.0, Indices{index::Q, index::i, index::j}, t1_integrals_.df->B_Qij.get(), 1.0,
                               Indices{index::Q, index::i, index::e}, *t1_integrals_.df->B_Qia,
                               Indices{index::e, index::j}, *t1_amps_);

        // bQab
        *t1_integrals_.df->B_Qab = *integrals_.df->B_Qab;  // term 1

        // term 2
        tensor_algebra::einsum(1.0, Indices{index::Q, index::a, index::b}, t1_integrals_.df->B_Qab.get(), -1.0,
                               Indices{index::Q, index::m, index::b}, *t1_integrals_.df->B_Qia,
                               Indices{index::a, index::m}, *t1_amps_);

        // bQai
        *t1_integrals_.df->B_Qai = *integrals_.df->B_Qai;  // term 1

        // term 2
        tensor_algebra::einsum(1.0, Indices{index::Q, index::a, index::i}, t1_integrals_.df->B_Qai.get(), -1.0,
                               Indices{index::Q, index::m, index::i}, *t1_integrals_.df->B_Qij,
                               Indices{index::a, index::m}, *t1_amps_);

        // term 3
        tensor_algebra::einsum(1.0, Indices{index::Q, index::a, index::i}, t1_integrals_.df->B_Qai.get(), 1.0,
                               Indices{index::Q, index::a, index::e}, *integrals_.df->B_Qab,
                               Indices{index::e, index::i}, *t1_amps_);

        tensor_algebra::permute(Indices{index::a, index::b, index::Q}, t1_integrals_.df->B_abQ.get(),
                                Indices{index::Q, index::a, index::b}, *t1_integrals_.df->B_Qab);
        tensor_algebra::permute(Indices{index::a, index::i, index::Q}, t1_integrals_.df->B_aiQ.get(),
                                Indices{index::Q, index::a, index::i}, *t1_integrals_.df->B_Qai);
        tensor_algebra::permute(Indices{index::i, index::a, index::Q}, t1_integrals_.df->B_iaQ.get(),
                                Indices{index::Q, index::i, index::a}, *t1_integrals_.df->B_Qia);
        tensor_algebra::permute(Indices{index::i, index::j, index::Q}, t1_integrals_.df->B_ijQ.get(),
                                Indices{index::Q, index::i, index::j}, *t1_integrals_.df->B_Qij);
    }
    psi::timer_off("T1 transformation.");
}
}  // namespace psi::general_cc
