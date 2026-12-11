/*
 * @BEGIN LICENSE
 *
 * general_cc by Psi4 Developer, a plugin to:
 *
 * Psi4: an open-source quantum chemistry software package
 *
 * Copyright (c) 2007-2025 The Psi4 Developers.
 *
 * The copyrights for code used from other parties are included in
 * the corresponding files.
 *
 * This file is part of Psi4.
 *
 * Psi4 is free software; you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, version 3.
 *
 * Psi4 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License along
 * with Psi4; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 *
 * @END LICENSE
 */

#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"
#include <diagrams/diagram.hpp>
#include <diagrams/theory-input.hpp>
#include <general_cc/general-cc.hpp>
#include <Einsums/Runtime.hpp>
#include <cfenv>

namespace psi {
namespace general_cc {

extern "C" PSI_API int read_options(std::string name, Options& options) {
    if (name == "GENERAL_CC" || options.read_globals()) {
        /*- The amount of information printed to the output file -*/
        options.add_int("PRINT", 1);

        options.add_str_i("METHOD", "CCSD");

        options.add_int("MAXITERS", 100);

        options.add_double("E_CONVERGENCE", 1e-6);

        options.add_double("R_CONVERGENCE", 1e-7);

        options.add_bool("T1_TRANSFORM", true);

        options.add_int("DIIS_VECTORS", 8);

        options.add_bool("DIIS_T1", true);

        options.add_bool("DIIS_T2", true);

        options.add_int("NUM_AMPS_PRINT", 10);
    }

    return true;
}

extern "C" PSI_API SharedWavefunction general_cc(SharedWavefunction ref_wfn, Options& options) {
    char const* argv[] = {"general-cc"};
    einsums::initialize(1, argv);

    options.set_current_module("GENERAL_CC");
    int print = options.get_int("PRINT");

    diagram::Theory theory(options.get_str("METHOD"));

    H5Eset_auto(H5E_DEFAULT, (H5E_auto2_t)H5Eprint2, static_cast<void*>(stdout));

    auto rounding_mode = std::fegetround();
    auto retval = std::fesetround(FE_TOWARDZERO);

    if (retval != 0) {
        std::perror("Could not set rounding mode! Results may be inaccurate. Setting back to previous mode.\n");
        std::fesetround(rounding_mode);
    }

    auto out_wfn = std::make_shared<GeneralCC>(theory, ref_wfn, options);

    double energy = out_wfn->compute_energy();

    std::fesetround(rounding_mode);

    // Typically you would build a new wavefunction and populate it with data
    return out_wfn;
}

}  // namespace general_cc
}  // namespace psi
