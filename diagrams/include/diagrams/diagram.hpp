/*
 * diagram.hpp
 *
 *  Created on: Jun 3, 2026
 *      Author: connor
 */

#ifndef DIAGRAM_HPP_
#define DIAGRAM_HPP_

#include <cstdint>
#include <limits>
#include <list>
#include <string>
#include <tuple>
#include <vector>

namespace diagram {

// using triplet = std::tuple<signed short, unsigned char, unsigned char>;

enum Amplitude : uint8_t {
    T = 0,       // T amplitude. There can be up to 4 of these, and they all must be connected to the operator.
    LAMBDA = 1,  // Lambda amplitudes. There can only be one of these, and there is no restriction on connectivity.
    R = 2,       // Right EOM amplitude. There can only be one of these. It can take the place of a T amplitude.
    L = 3,       // Left EOM amplitude. Same restrictions as the lambda amplitudes.
    L_MASK =
        1,  // Use this as a mask to check if an amplitude is a relaxation. That is, if it is a Lambda or L amplitude.
    EOM_MASK =
        2  // Use this as a mask to check if an amplitude is for an EOM theory. That is, if it is an L or R amplitude.
};

struct triplet final {
   public:
    constexpr triplet(short value) noexcept {
        amp_type = static_cast<Amplitude>(value >> 14);
        amplitude = (value >> 8) & 0x3f;
        connections = (value >> 4) & 0xf;
        particles = value & 0xf;
    }

    constexpr triplet(Amplitude amp_type, unsigned char amplitude, unsigned char connections,
                      unsigned char particles) noexcept
        : amp_type{amp_type}, amplitude{amplitude}, connections{connections}, particles{particles} {}

    constexpr triplet(unsigned char amplitude, unsigned char connections, unsigned char particles) noexcept
        : triplet(Amplitude::T, amplitude, connections, particles) {}

    Amplitude amp_type : 2;  // The type of amplitude.
    unsigned char amplitude : 6;
    unsigned char connections
        : 4;                      // For two-body operators, we can have up to 4. The larger width is for data packing.
    unsigned char particles : 4;  // Number of particle lines. Can be up to 2, unless there is only one connection.

    constexpr int external_particles() const noexcept { return amplitude - particles; }

    constexpr int external_holes() const noexcept { return amplitude - connections + particles; }

    constexpr int internal_particles() const noexcept { return particles; }

    constexpr int internal_holes() const noexcept { return connections - particles; }

    constexpr bool validate() const noexcept {
        return (connections >= particles) && (amplitude >= particles) && (amplitude >= connections - particles);
    }
};

static_assert(sizeof(triplet) == 2, "The triplet struct is being realigned!");

void triple_string(triplet const& triple, int start_i, int start_a, int start_m, int start_e,
                   std::ostringstream& stream);

[[nodiscard]] std::string triple_string(triplet const& triple, int start_i, int start_a, int start_m, int start_e);

void triple_string_latex(triplet const& triple, int start_i, int start_a, int start_m, int start_e,
                         std::ostringstream& stream);

[[nodiscard]] std::string triple_string_latex(triplet const& triple, int start_i, int start_a, int start_m,
                                              int start_e);

void triple_raw_string(const triplet& triple, std::ostringstream& stream);

[[nodiscard]] std::string triple_raw_string(const triplet& triple);

enum Interaction : unsigned char {
    Fab = 0,     // f_ab
    Fji = 1,     // f_ji
    Fia = 2,     // f_ia
    Wadbc = 3,   // <ad||bc>
    Wjkil = 4,   // <jk||il>
    Wjaib = 5,   // <ja||ib>
    Wicab = 6,   // <ic||ab>
    Wijka = 7,   // <ij||ka> This one is flipped because we need to have the order be internal hole, external particle,
                 // external hole, internal particle.
    Wacib = 8,   // <ac||ib>
    Wjaik = 9,   // <ja||ik> This one is flipped because we need to have the order be internal hole, external particle,
                 // external hole, internal particle.
    Wijab = 10,  // <ij||ab>
    Fai = 11,    // f_ai
    Wabij = 12   // <ab||ij>
};

void interaction_to_string(Interaction interaction, int i_start, int a_start, int m_start, int e_start,
                           std::ostringstream& out);
[[nodiscard]] std::string interaction_to_string(Interaction interaction, int i_start, int a_start, int m_start,
                                                int e_start);

void interaction_to_string_latex(Interaction interaction, int i_start, int a_start, int m_start, int e_start,
                                 std::ostringstream& out);
[[nodiscard]] std::string interaction_to_string_latex(Interaction interaction, int i_start, int a_start, int m_start,
                                                      int e_start);

void increment_interaction_params(Interaction interaction, int* i_start, int* a_start, int* m_start, int* e_start);

// Based on the work of Kallay and Surjan.
class Diagram {
   public:
    constexpr Diagram(Interaction interaction, triplet const& t1, triplet const& t2 = {Amplitude::T, 0, 0, 0},
                      triplet const& t3 = {Amplitude::T, 0, 0, 0}, triplet const& t4 = {Amplitude::T, 0, 0, 0}) noexcept
        : interaction{interaction}, triple_1{t1}, triple_2{t2}, triple_3{t3}, triple_4{t4} {}

    constexpr Interaction get_interaction() const noexcept { return interaction; }

    constexpr triplet get_t1() const noexcept { return triple_1; }
    constexpr triplet get_t2() const noexcept { return triple_2; }
    constexpr triplet get_t3() const noexcept { return triple_3; }
    constexpr triplet get_t4() const noexcept { return triple_4; }

    constexpr triplet get(int index) const noexcept {
        switch (index) {
            case 0:
                return triple_1;
            case 1:
                return triple_2;
            case 2:
                return triple_3;
            case 3:
                return triple_4;
            default:
                return triple_1;
        }
    }

    constexpr int excitation() const {
        int out = 0;
        switch (interaction) {
            case Fab:
            case Fji:
            case Wadbc:
            case Wjkil:
            case Wjaib:
                out = 0;
                break;
            case Fia:
            case Wicab:
            case Wijka:
                out = -1;
                break;
            case Wacib:
            case Wjaik:
            case Fai:
                out = 1;
                break;
            case Wijab:
                out = -2;
                break;
            case Wabij:
                out = 2;
                break;
        }

        return out + triple_1.amplitude + triple_2.amplitude + triple_3.amplitude + triple_4.amplitude;
    }

    int factor_denominator() const noexcept;

    std::string to_string() const;

    std::string to_string_latex() const;

   private:
    triplet triple_1, triple_2, triple_3, triple_4;
    Interaction interaction;
};

constexpr bool operator==(triplet const& left, triplet const& right) {
    return left.amp_type == right.amp_type && left.amplitude == right.amplitude &&
           left.connections == right.connections && left.particles == right.particles;
}

constexpr bool operator==(Diagram const& left, Diagram const& right) {
    return left.get_t1() == right.get_t1() && left.get_t2() == right.get_t2() && left.get_t3() == right.get_t3() &&
           left.get_t4() == right.get_t4() && left.get_interaction() == right.get_interaction();
}

class FactoredDiagram {
   public:
    FactoredDiagram() = default;

    FactoredDiagram(int level);

    /**
     * Factor a list of diagrams.
     */
    FactoredDiagram(std::list<Diagram> const& diagrams);

    [[nodiscard]] inline std::list<FactoredDiagram> const& get_branches() const { return branches_; }

    [[nodiscard]] inline std::list<FactoredDiagram>& get_branches() { return branches_; }

    [[nodiscard]] inline std::list<Diagram> const& get_leaves() const { return leaves_; }

    [[nodiscard]] inline std::list<Diagram>& get_leaves() { return leaves_; }

    [[nodiscard]] inline triplet get_triplet() const { return curr_triple_; }

    [[nodiscard]] inline triplet& get_triplet() { return curr_triple_; }

    [[nodiscard]] inline int get_level() const { return level_; }

    void add_diagram(Diagram const& diagram);

    std::string to_string(int i_start = 1, int a_start = 1, int m_start = 1, int e_start = 1,
                          std::ostringstream* stream = nullptr) const;

    std::string to_string_latex(int i_start = 1, int a_start = 1, int m_start = 1, int e_start = 1,
                                std::ostringstream* stream = nullptr) const;

    std::string to_raw_string(int indent = 0, std::ostringstream* stream = nullptr) const;

   private:
    std::list<FactoredDiagram> branches_;

    std::list<Diagram> leaves_;

    triplet curr_triple_{Amplitude::T, 0, 0, 0};
    int level_{0};
};
// class LambdaDiagram {
// public:
//
//     constexpr LambdaDiagram(Interaction interaction, unsigned short
//     lambda_level, triplet const &t1, triplet const &t2 = { 0, 0, 0 },
//             triplet const &t3 = { 0, 0, 0 }) : interaction { interaction },
//             lambda { lambda_level }, triple_1 { t1 }, triple_2 { t2 },
//             triple_3 { t3 } {
//     }
//
//     constexpr Interaction get_interaction() const {
//         return interaction;
//     }
//
//     constexpr unsigned short get_lambda() const {
//         return lambda;
//     }
//
//     constexpr triplet get_t1() const {
//         return triple_1;
//     }
//
//     constexpr triplet get_t2() const {
//         return triple_2;
//     }
//
//     constexpr triplet get_t3() const {
//         return triple_3;
//     }
//
//     std::string to_string() const;
//
// private:
//     triplet triple_1, triple_2, triple_3;
//     unsigned short lambda;
//     Interaction interaction;
// };
//
// class DensityDiagram {
// public:
//     DensityDiagram(uint32_t lambda, std::list<triplet> const &triples);
//     ~DensityDiagram();
//
//     uint32_t get_lambda() const;
//
//     triplet const* begin() const;
//     triplet* begin();
//     triplet const* cbegin() const;
//
//     triplet const* end() const;
//     triplet* end();
//     triplet const* cend() const;
//
//     std::string to_string() const;
//
// private:
//     uint32_t lambda_order { 0 }, num_t_amps { 0 };
//     triplet *triples { nullptr };
// };

namespace detail {
void assign_Fab_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                      int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Fij_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                      int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Fia_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Fia_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                         int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Fia_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                      int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wabcd_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wabcd_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wabcd_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijkl_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijkl_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijkl_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Waijb_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Waijb_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Waijb_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wiabc_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wiabc_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wiabc_t3_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wiabc_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijka_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijka_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijka_t3_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijka_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wabic_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wiajk_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijab_t_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                          int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijab_t2_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijab_t3_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijab_t4_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                           int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Wijab_terms(int residual, int max_excitation, std::list<Diagram>* out, bool skip_t1,
                        int total_order = std::numeric_limits<int>::max(), int t1_order = 2);

void assign_Fai_terms(int residual, std::list<Diagram>* out);

void assign_Wabij_terms(int residual, std::list<Diagram>* out);

// Lambda assignments
/*
 void assign_lFab_terms(int residual, int level, std::list<LambdaDiagram> *out,
 bool skip_t1, int total_order = std::numeric_limits<int>::max(), int t1_order =
 2);

 void assign_lFij_terms(int residual, int level, std::list<LambdaDiagram> *out,
 bool skip_t1, int total_order = std::numeric_limits<int>::max(), int t1_order =
 2);

 void assign_lFia_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lFia_t2_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lFia_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWabcd_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWabcd_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijkl_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijkl_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWaijb_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWaijb_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWiabc_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWiabc_t2_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWiabc_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijak_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijak_t2_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijak_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWabic_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWiajk_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijab_t_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijab_t2_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijab_t3_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);

 void assign_lWijab_terms(int residual, int max_excitation,
 std::list<LambdaDiagram> *out, bool skip_t1, int total_order =
 std::numeric_limits<int>::max(), int t1_order = 2);
 */
}  // namespace detail

// skip_t1 = true and canonical = true gives the T1 transformed form.

class ResidualBuilder {
   public:
    virtual ~ResidualBuilder() = default;
    [[nodiscard]] virtual std::list<Diagram> compute_residual(int residual_exc, int max_exc, bool skip_t1,
                                                              bool canonical) = 0;

    [[nodiscard]] virtual std::vector<std::list<Diagram>> compute_method(int max_exc, bool skip_t1, bool canonical);
};

class CCBuilder : public ResidualBuilder {
   public:
    virtual ~CCBuilder() = default;
    [[nodiscard]] std::list<Diagram> compute_residual(int residual_exc, int max_exc, bool skip_t1,
                                                      bool canonical) override;
};

class CCnBuilder : public CCBuilder {
   public:
    [[nodiscard]] std::list<Diagram> compute_residual(int residual_exc, int max_exc, bool skip_t1,
                                                      bool canonical) override;
};

class CCparenBuilder : public CCBuilder {
   public:
    [[nodiscard]] std::list<Diagram> compute_residual(int residual_exc, int max_exc, bool skip_t1,
                                                      bool canonical) override;
};

class LinCCBuilder : public ResidualBuilder {
   public:
    [[nodiscard]] std::list<Diagram> compute_residual(int residual_exc, int max_exc, bool skip_t1,
                                                      bool canonical) override;
};

/*
 std::list<LambdaDiagram> compute_lambda_cc_residual(int residual, int level,
 bool skip_t1, bool canonical);

 std::list<LambdaDiagram> compute_lambda_ccn_residual(int residual, int level,
 bool skip_t1, bool canonical);

 std::list<LambdaDiagram> compute_lambda_ccp_residual(int residual, int level,
 bool skip_t1, bool canonical);

 std::list<DensityDiagram> compute_denstity_block(unsigned int level, unsigned
 int hole_creators, unsigned int particle_annihilators, unsigned int
 particle_creators, unsigned int hole_annihilators);
 */

}  // namespace diagram

#endif /* DIAGRAM_HPP_ */
