
#ifndef GENERAL_CC_INCLUDE_DIIS_HPP
#define GENERAL_CC_INCLUDE_DIIS_HPP
#include "psi4/psi4-dec.h"
#include "psi4/libpsi4util/PsiOutStream.h"
#include "psi4/liboptions/liboptions.h"
#include "psi4/libmints/wavefunction.h"
#include "psi4/libpsio/psio.hpp"
#include "psi4/libpsio/psio.hpp"

#include <diagrams/diagram.hpp>
#include <diagrams/theory-input.hpp>

#include <Einsums/Tensor/Tensor.hpp>
#include <Einsums/Tensor/DiskTensor.hpp>

#include <vector>
#include <list>
#include <memory>

#ifndef PSI_API
#define PSI_API
#endif

namespace psi {
namespace general_cc {
template <typename... Tensors>
class PSI_API DIISMethod {
   public:
    virtual ~DIISMethod() = default;

    virtual void add_vector(Tensors const&... tensors, Tensors const&... errors) {}

    virtual void compute_vector(Tensors&... output) {}
};

template <typename... Tensors>
class PSI_API NoDIIS : public DIISMethod<Tensors...> {
   public:
    void add_vector(Tensors const&... tensors, Tensors const&... errors) override { return; }

    void compute_vector(Tensors&... output) override { return; }
};

enum AddMethod { OLDEST_FIRST, HIGHEST_ERROR };

template <typename... Tensors>
class CombinedDIIS : public DIISMethod<Tensors...> {
   public:
    CombinedDIIS(int num_vectors, int first_iteration, AddMethod method = HIGHEST_ERROR)
        : coef_matrix_{"Coef matrix", num_vectors, num_vectors},
          work_matrix_{"Work matrix", num_vectors + 1, num_vectors + 1},
          result_matrix_{"Result matrix", 1, num_vectors + 1},
          num_vectors_{num_vectors},
          method_{method},
          loop_var_{0},
          first_iter_{first_iteration} {
        F_mats_.reserve(num_vectors_);
        errors_.reserve(num_vectors_);

        coef_matrix_.zero();

        // We can't do diis on only one vector.
        if (first_iter_ < 1) {
            first_iter_ = 1;
        }
    }

    void add_vector(Tensors const&... tensors, Tensors const&... errors) override {
        if (F_mats_.size() < num_vectors_) {
            F_mats_.emplace_back(tensors...);
            errors_.emplace_back(errors...);

            std::tuple<Tensors const*...> error{&errors...};

            // Build the coefficient matrix.
            for (int i = 0; i < F_mats_.size(); i++) {
                coef_matrix_(i, F_mats_.size() - 1) = 0.0;
                einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                    coef_matrix_(i, F_mats_.size() - 1) +=
                        einsums::linear_algebra::dot(*std::get<(size_t)n>(error), std::get<(size_t)n>(errors_[i]));
                });

                coef_matrix_(F_mats_.size() - 1, i) = coef_matrix_(i, F_mats_.size() - 1);
            }

            loop_var_++;
        } else if (method_ == OLDEST_FIRST) {
            std::tuple<Tensors const*...> error{&errors...}, tensor{&tensors...};
            einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                std::get<(size_t)n>(F_mats_[loop_var_ % num_vectors_]) = *std::get<(size_t)n>(tensor);
                std::get<(size_t)n>(errors_[loop_var_ % num_vectors_]) = *std::get<(size_t)n>(error);
            });

            for (int i = 0; i < num_vectors_; i++) {
                coef_matrix_(i, loop_var_ % num_vectors_) = 0.0;
                einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                    coef_matrix_(i, loop_var_ % num_vectors_) +=
                        einsums::linear_algebra::dot(*std::get<(size_t)n>(error), std::get<(size_t)n>(errors_[i]));
                });

                coef_matrix_(loop_var_ % num_vectors_, i) = coef_matrix_(i, loop_var_ % num_vectors_);
            }
            loop_var_++;
        } else if (method_ == HIGHEST_ERROR) {
            // Compute the dot product between each error tensor and the input error
            // tensor. Use the result_matrix_ as a temporary buffer.

            // Find the one with the largest absolute value.
            std::tuple<Tensors const*...> error{&errors...}, tensor{&tensors...};
            int max_index = loop_var_ % num_vectors_;
            double max_abs = 0;
            for (int i = 0; i < num_vectors_; i++) {
                result_matrix_(0, i) = 0;
                einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                    result_matrix_(0, i) +=
                        einsums::linear_algebra::dot(*std::get<(size_t)n>(error), std::get<(size_t)n>(errors_[i]));
                });

                if (std::fabs(result_matrix_(0, i)) > max_abs) {
                    max_index = i;
                    max_abs = std::fabs(result_matrix_(0, i));
                }
            }

            einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                std::get<(size_t)n>(F_mats_[max_index]) = *std::get<(size_t)n>(tensor);
                std::get<(size_t)n>(errors_[max_index]) = *std::get<(size_t)n>(error);
            });

            result_matrix_(0, max_index) = 0;
            einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                result_matrix_(0, max_index) =
                    einsums::linear_algebra::dot(*std::get<(size_t)n>(error), *std::get<(size_t)n>(error));
            });

            for (int i = 0; i < num_vectors_; i++) {
                coef_matrix_(i, max_index) = result_matrix_(0, i);
                coef_matrix_(max_index, i) = result_matrix_(0, i);
            }

            loop_var_++;
        } else {
            throw std::runtime_error("Bad enum value!");
        }
    }

    void compute_vector(Tensors&... output) override {
        if (loop_var_ >= first_iter_) {
            // Copy the error coefficients to the work array.
            for (int i = 0; i < F_mats_.size(); i++) {
                for (int j = 0; j < F_mats_.size(); j++) {
                    work_matrix_(i, j) = coef_matrix_(i, j);
                }
            }

            // Set the Lagrange multiplier coefficients.
            for (int i = 0; i < F_mats_.size(); i++) {
                work_matrix_(i, F_mats_.size()) = -1.0;
                work_matrix_(F_mats_.size(), i) = -1.0;
                result_matrix_(0, i) = 0.0;
            }

            // Set the condition coefficient.
            work_matrix_(F_mats_.size(), F_mats_.size()) = 0.0;
            result_matrix_(0, F_mats_.size()) = -1.0;

            // Fill the rest of the work matrix with identity elements so that it
            // doesn't contribute.
            for (int i = F_mats_.size() + 1; i < num_vectors_ + 1; i++) {
                for (int j = F_mats_.size() + 1; j < num_vectors_ + 1; j++) {
                    work_matrix_(i, j) = 0;
                }
                work_matrix_(i, i) = 1.0;
            }

            // Solve the system.
            int result;

            result = einsums::linear_algebra::gesv(&work_matrix_, &result_matrix_);

            if (result != 0) {
                EINSUMS_LOG_WARN("Could not solve the DIIS system. Not modifiying result tensor.");
            } else {
                // Solve the new output.
                std::tuple<Tensors*...> output_tuple{&output...};
                einsums::for_sequence<sizeof...(Tensors)>([&](auto n) {
                    auto* tensor = std::get<(size_t)n>(output_tuple);
                    tensor->zero();

                    for (int i = 0; i < F_mats_.size(); i++) {
                        einsums::linear_algebra::axpy(result_matrix_(0, i), std::get<(size_t)n>(F_mats_[i]), tensor);
                    }
                });
            }
        }
    }

   protected:
    int num_vectors_, first_iter_, loop_var_;

    std::vector<std::tuple<Tensors...>> F_mats_, errors_;
    einsums::Tensor<double, 2> result_matrix_, work_matrix_, coef_matrix_;

    AddMethod method_;
};
}  // namespace general_cc
}  // namespace psi
#endif
