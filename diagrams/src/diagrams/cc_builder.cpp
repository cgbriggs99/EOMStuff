/*
 * cc_builder.cpp
 *
 *  Created on: Jun 23, 2026
 *      Author: connor
 */

#include <diagrams/diagram.hpp>

#include <list>
#include <stdexcept>

namespace diagram {
std::vector<std::list<Diagram>> ResidualBuilder::compute_method(int max_excitation, bool skip_t1, bool canonical) {
    std::vector<std::list<Diagram>> out;

    out.reserve(max_excitation + 1);

    for (int i = 0; i < max_excitation + 1; i++) {
        out.emplace_back(std::move(this->compute_residual(i, max_excitation, skip_t1, canonical)));
    }

    return out;
}

std::list<Diagram> CCBuilder::compute_residual(int residual, int max_excitation, bool skip_t1, bool canonical) {
    std::list<Diagram> out;

    if (residual == 0 && max_excitation == 0) {
        return out;
    }

    if (residual < 0 || max_excitation < 1 || residual > max_excitation) {
        throw std::runtime_error(
            "Invalid choice for the residual and "
            "the excitation level!");
    }

    detail::assign_Fab_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Fij_terms(residual, max_excitation, &out, skip_t1);

    if (!canonical) {
        detail::assign_Fia_terms(residual, max_excitation, &out, skip_t1);
    }

    detail::assign_Wabcd_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wijkl_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Waijb_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wiabc_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wijka_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wabic_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wiajk_terms(residual, max_excitation, &out, skip_t1);

    detail::assign_Wijab_terms(residual, max_excitation, &out, skip_t1);

    if (!canonical) {
        detail::assign_Fai_terms(residual, &out);
    }

    detail::assign_Wabij_terms(residual, &out);

    return out;
}

std::list<Diagram> CCnBuilder::compute_residual(int residual, int max_excitation, bool skip_t1, bool canonical) {
    if (residual < max_excitation) {
        return CCBuilder::compute_residual(residual, max_excitation, skip_t1, canonical);
    } else {
        std::list<Diagram> out;

        // When the residual and max excitation match, we need to use the
        // perturbative expansion.
        if (residual == 1) {
            detail::assign_Fab_terms(residual, max_excitation, &out, false, max_excitation - 1, 0);
            detail::assign_Fij_terms(residual, max_excitation, &out, false, max_excitation - 1, 0);
        } else {
            detail::assign_Fab_terms(residual, max_excitation, &out, true, max_excitation - 1, 0);
            detail::assign_Fij_terms(residual, max_excitation, &out, true, max_excitation - 1, 0);
        }

        if (!canonical) {
            detail::assign_Fia_terms(residual, max_excitation, &out, true, max_excitation - 1, 0);
        }

        detail::assign_Wabcd_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wijkl_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Waijb_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wiabc_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wijka_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wabic_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wiajk_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        detail::assign_Wijab_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 0);

        if (!canonical) {
            detail::assign_Fai_terms(residual, &out);
        }

        detail::assign_Wabij_terms(residual, &out);

        return out;
    }
}

std::list<Diagram> CCparenBuilder::compute_residual(int residual, int max_excitation, bool skip_t1, bool canonical) {
    if (residual < max_excitation) {
        return CCBuilder::compute_residual(residual, max_excitation - 1, skip_t1, canonical);
    } else {
        std::list<Diagram> out;

        detail::assign_Fab_terms(residual, max_excitation, &out, false, max_excitation - 1, 2);
        detail::assign_Fij_terms(residual, max_excitation, &out, false, max_excitation - 1, 2);

        detail::assign_Wabcd_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wijkl_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Waijb_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wiabc_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wijka_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wabic_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wiajk_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        detail::assign_Wijab_terms(residual, max_excitation - 1, &out, skip_t1, max_excitation - 1, 2);

        if (!canonical) {
            detail::assign_Fai_terms(residual, &out);
        }

        detail::assign_Wabij_terms(residual, &out);

        return out;
    }
}

std::list<Diagram> LinCCBuilder::compute_residual(int residual, int max_excitation, bool skip_t1, bool canonical) {
    std::list<Diagram> out;
    if (residual == 0 && max_excitation == 0) {
        return out;
    }
    if (residual < 0 || max_excitation < 1 || residual > max_excitation) {
        throw std::runtime_error(
            "Invalid choice for the residual and "
            "the excitation level!");
    }

    detail::assign_Fab_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Fij_terms(residual, max_excitation, &out, skip_t1);

    if (!canonical) {
        detail::assign_Fia_t_terms(residual, max_excitation, &out, skip_t1);
    }

    detail::assign_Wabcd_t_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wijkl_t_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Waijb_t_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wiabc_t_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wijka_t_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wabic_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wiajk_terms(residual, max_excitation, &out, skip_t1);
    detail::assign_Wijab_t_terms(residual, max_excitation, &out, skip_t1);

    if (!canonical) {
        detail::assign_Fai_terms(residual, &out);
    }

    detail::assign_Wabij_terms(residual, &out);

    return out;
}
}  // namespace diagram
