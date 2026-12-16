/*
 * Fab.cpp
 *
 *  Created on: Jul 27, 2026
 *      Author: connor
 */

#include <general_cc/general-cc.hpp>
#include <Einsums/TensorAlgebra.hpp>
#include <general_cc/orbit-string.hpp>

using namespace einsums;

namespace psi::general_cc {
void GeneralCC::contract_Fab(diagram::triplet const& amps_spec, einsums::DiskTensor<double, 4>* out,
                             int denominator) const {
    std::shared_ptr<Tensor<double, 2> const> F;

    // Select which F to use.
    if (t1_transformed_) {
        F = t1_F_ab_;
    } else {
        F = F_ab_;
    }

    if (!F) {
        log(4, "Skipping due to a canonical basis.\n");
        return;
    }

    // The only pattern we can use is X11.
    int const order = amps_spec.amplitude;
    if (amps_spec.connections != 1 || amps_spec.particles != 1) {
        EINSUMS_THROW_EXCEPTION(std::runtime_error, "The Fab term needs to only have one internal particle line.");
    }

    // Handle T1 separately.
    if (order == 1) {
        auto out_view = (*out)(All, All, 0, 0);

        auto& out_tensor = out_view.get();

        tensor_algebra::einsum(1.0, Indices{index::a, index::i}, &out_tensor, 1.0 / static_cast<double>(denominator),
                               Indices{index::a, index::e}, *F, Indices{index::e, index::i}, *t1_amps_);
    } else {
        Tensor<double, 1> temp_v{"Temp v", nvirt_};

        auto const [virt_mult, virt_inds] = get_product_table(1, order - 1, nvirt_);

        size_t const num_I = OrbitString::number_of_strings(order, nocc_);
        size_t const num_At = OrbitString::number_of_strings(order - 1, nvirt_);

        std::unique_ptr<DiskView<double, 2, 2>> t_cache{nullptr};
        std::unique_ptr<DiskView<double, 4, 4>> out_cache{nullptr};
        Dim<2> cache_pos;
        Dim<4> out_cache_pos;
        
        std::shared_ptr<einsums::DiskTensor<double, 2>> t_amps = tn_amps_[order - 2];

        for (size_t I = 0; I < num_I; I++) {
            const size_t view_I = I % default_block_size;
            for (size_t At = 0; At < num_At; At++) {
                temp_v.zero();

                for (size_t B = 0; B < nvirt_; B++) {
                    if (virt_mult.subscript(B, At) == 0) {
                        continue;
                    }

                    size_t D = virt_inds(B, At);
                    size_t view_D = D % default_block_size;

                    // Cache the T tensor.
                    detail::cache_view(&t_cache, &cache_pos, *t_amps, Dim<2>{D, I});

                    auto const& t_tensor = t_cache->get();

                    // Compute the element.
                    temp_v(B) = virt_mult.subscript(B, At) * t_tensor.subscript(view_D, view_I);
                }

                for (size_t Ao = 0; Ao < nvirt_; Ao++) {
                    if (virt_mult(Ao, At) == 0) {
                        continue;
                    }
                    size_t const An = virt_inds(Ao, At);

                    size_t const An_view = An % default_block_size;

                    detail::cache_view(&out_cache, &out_cache_pos, *out, Dim<4>{An, I, 0, 0});

                    auto& out_tens = out_cache->get();

                    tensor_algebra::einsum(1.0, Indices{}, out_tens.data(An_view, view_I, 0, 0),
                                           static_cast<double>(virt_mult(Ao, At)) / static_cast<double>(denominator),
                                           Indices{index::B}, temp_v, Indices{index::B}, (*F)(Ao, All));
                }
            }
        }
    }
}
}  // namespace psi::general_cc
