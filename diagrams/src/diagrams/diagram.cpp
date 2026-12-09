/*
 * diagram.cpp
 *
 *  Created on: Jun 3, 2026
 *      Author: connor
 */

#include <diagrams/diagram.hpp>
#include <sstream>
#include <limits>

namespace diagram {

void triple_string(triplet const& triple, int start_i, int start_a, int start_m, int start_e, std::ostringstream& out) {
    if (triple.amplitude != 0) {
        switch (triple.amp_type) {
            case Amplitude::T:
                out << "t(";
                break;
            case Amplitude::LAMBDA:
                out << "lambda(";
                break;
            case Amplitude::R:
                out << "r(";
                break;
            case Amplitude::L:
                out << "l(";
                break;
        }

        int internal_lines = triple.connections;

        int internal_particles = triple.particles;

        int internal_holes = internal_lines - internal_particles;

        int external_particles = triple.amplitude - internal_particles;

        int external_holes = triple.amplitude - internal_holes;

        bool begin = true;

        if (triple.amp_type & Amplitude::L_MASK) {
            for (int e = 0; e < internal_particles; e++) {
                if (begin) {
                    out << "e" << e + start_e;
                    begin = false;
                } else {
                    out << ", e" << e + start_e;
                }
            }

            for (int a = 0; a < external_particles; a++) {
                if (begin) {
                    out << "a" << a + start_a;
                    begin = false;
                } else {
                    out << ", a" << a + start_a;
                }
            }

            for (int m = 0; m < internal_holes; m++) {
                out << ", m" << m + start_m;
            }

            for (int i = 0; i < external_particles; i++) {
                out << ", i" << i + start_i;
            }
        } else {
            for (int i = 0; i < internal_holes; i++) {
                if (begin) {
                    out << "m" << i + start_m;
                    begin = false;
                } else {
                    out << ", m" << i + start_m;
                }
            }

            for (int i = 0; i < external_holes; i++) {
                if (begin) {
                    out << "i" << i + start_i;
                    begin = false;
                } else {
                    out << ", i" << i + start_i;
                }
            }

            for (int a = 0; a < internal_particles; a++) {
                out << ", e" << a + start_e;
            }

            for (int a = 0; a < external_particles; a++) {
                out << ", a" << a + start_a;
            }
        }

        out << ")";
    }
}

void triple_string_latex(triplet const& triple, int start_i, int start_a, int start_m, int start_e,
                         std::ostringstream& out) {
    if (triple.amplitude != 0) {
        switch (triple.amp_type) {
            case Amplitude::T:
                out << "t";
                break;
            case Amplitude::LAMBDA:
                out << "\\lambda";
                break;
            case Amplitude::R:
                out << "r";
                break;
            case Amplitude::L:
                out << "l";
                break;
        }

        int internal_lines = triple.connections;

        int internal_particles = triple.particles;

        int internal_holes = internal_lines - internal_particles;

        int external_particles = triple.amplitude - internal_particles;

        int external_holes = triple.amplitude - internal_holes;

        if (triple.amp_type & Amplitude::L_MASK) {
            if (internal_particles + external_particles != 0) {
                out << "_{";
            }
            for (int e = 0; e < internal_particles; e++) {
                out << "e_{" << e + start_e << "}";
            }

            for (int a = 0; a < external_particles; a++) {
                out << "a_{" << a + start_a << "}";
            }

            if (internal_particles + external_particles != 0) {
                out << "}";
            }

            if (internal_holes + external_holes != 0) {
                out << "^{";
            }

            for (int m = 0; m < internal_holes; m++) {
                out << "m_{" << m + start_m << "}";
            }

            for (int i = 0; i < external_holes; i++) {
                out << "i_{" << i + start_i << "}";
            }

            if (internal_holes + external_holes != 0) {
                out << "}";
            }
        } else {
            if (internal_holes + external_holes != 0) {
                out << "_{";
            }
            for (int i = 0; i < internal_holes; i++) {
                out << "m_{" << i + start_m << "}";
            }

            for (int i = 0; i < external_holes; i++) {
                out << "i_{" << i + start_i << "}";
            }

            if (internal_holes + external_holes != 0) {
                out << "}";
            }

            if (internal_particles + external_particles != 0) {
                out << "^{";
            }

            for (int a = 0; a < internal_particles; a++) {
                out << "e_{" << a + start_e << "}";
            }

            for (int a = 0; a < external_particles; a++) {
                out << "a_{" << a + start_a << "}";
            }

            if (internal_particles + external_particles != 0) {
                out << "}";
            }
        }
    }
}

void triple_raw_string(triplet const& triple, std::ostringstream& out) {
    switch (triple.amp_type) {
        case Amplitude::T:
            out << "(T, ";
            break;
        case Amplitude::LAMBDA:
            out << "(Lambda, ";
            break;
        case Amplitude::R:
            out << "(R, ";
            break;
        case Amplitude::L:
            out << "(L, ";
            break;
    }

    out << static_cast<int>(triple.amplitude) << ", " << static_cast<int>(triple.connections) << ", "
        << static_cast<int>(triple.particles) << ")";
}

[[nodiscard]] std::string triple_string(triplet const& triple, int start_i, int start_a, int start_m, int start_e) {
    std::ostringstream out;

    triple_string(triple, start_i, start_a, start_m, start_e, out);

    return out.str();
}

[[nodiscard]] std::string triple_string_latex(triplet const& triple, int start_i, int start_a, int start_m,
                                              int start_e) {
    std::ostringstream out;

    triple_string_latex(triple, start_i, start_a, start_m, start_e, out);

    return out.str();
}

[[nodiscard]] std::string triple_raw_string(triplet const& triple) {
    std::ostringstream out;

    triple_raw_string(triple, out);

    return out.str();
}

void interaction_to_string(Interaction interaction, int i_start, int a_start, int m_start, int e_start,
                           std::ostringstream& out) {
    switch (interaction) {
        case Fab:
            out << "f(a" << a_start << ", e" << e_start << ")";
            break;
        case Fji:
            out << "f(m" << m_start << ", i" << i_start << ")";
            break;
        case Fia:
            out << "f(m" << m_start << ", e" << e_start << ")";
            break;
        case Wadbc:
            out << "<a" << a_start << " a" << a_start + 1 << "||e" << e_start << " e" << e_start + 1 << ">";
            break;
        case Wjkil:
            out << "<m" << m_start << " m" << m_start + 1 << "||i" << i_start << " i" << i_start + 1 << ">";
            break;
        case Wjaib:
            out << "<m" << m_start << " a" << a_start << "||i" << i_start << " e" << e_start << ">";
            break;
        case Wicab:
            out << "<m" << m_start << " a" << a_start << "||e" << e_start << " e" << e_start + 1 << ">";
            break;
        case Wijka:
            out << "<m" << m_start << " m" << m_start + 1 << "||i" << i_start << " e" << e_start << ">";
            break;
        case Wacib:
            out << "<a" << a_start << " a" << a_start + 1 << "||i" << i_start << " e" << e_start << ">";
            break;
        case Wjaik:
            out << "<m" << m_start << " a" << a_start << "||i" << i_start << " i" << i_start + 1 << ">";
            break;
        case Wijab:
            out << "<m" << m_start << " m" << m_start + 1 << "||e" << e_start << " e" << e_start + 1 << ">";
            break;
        case Fai:
            out << "f(a" << a_start << ", i" << i_start << ")";
            break;
        case Wabij:
            out << "<a" << a_start << " a" << a_start + 1 << "||i" << i_start << " i" << i_start + 1 << ">";
            break;
        default:
            throw std::runtime_error("Interaction id is outside of the expected range!");
    }
}

void interaction_to_string_latex(Interaction interaction, int i_start, int a_start, int m_start, int e_start,
                                 std::ostringstream& out) {
    switch (interaction) {
        case Fab:
            out << "f_{a_{" << a_start << "}e_{" << e_start << "}}";
            break;
        case Fji:
            out << "f_{m_{" << m_start << "}i_{" << i_start << "}}";
            break;
        case Fia:
            out << "f_{m_{" << m_start << "}e_{" << e_start << "}}";
            break;
        case Wadbc:
            out << "\\left<a_{" << a_start << "}a_{" << a_start + 1 << "}\\middle|\\middle|e_{" << e_start << "}e_{"
                << e_start + 1 << "}\\right>";
            break;
        case Wjkil:
            out << "\\left<m_{" << m_start << "}m_{" << m_start + 1 << "}\\middle|\\middle|i_{" << i_start << "}i_{"
                << i_start + 1 << "}\\right>";
            break;
        case Wjaib:
            out << "\\left<m_{" << m_start << "}a_{" << a_start << "}\\middle|\\middle|i_{" << i_start << "}e_{"
                << e_start << "}\\right>";
            break;
        case Wicab:
            out << "\\left<m_{" << m_start << "}a_{" << a_start << "}\\middle|\\middle|e_{" << e_start << "}e_{"
                << e_start + 1 << "}\\right>";
            break;
        case Wijka:
            out << "\\left<m_{" << m_start << "}m_{" << m_start + 1 << "}\\middle|\\middle|i_{" << i_start << "}e_{"
                << e_start << "}\\right>";
            break;
        case Wacib:
            out << "\\left<a_{" << a_start << "}a_{" << a_start + 1 << "}\\middle|\\middle|i_{" << i_start << "}e_{"
                << e_start << "}\\right>";
            break;
        case Wjaik:
            out << "\\left<m_{" << m_start << "}a_{" << a_start << "}\\middle|\\middle|i_{" << i_start << "}i_{"
                << i_start + 1 << "}\\right>";
            break;
        case Wijab:
            out << "\\left<m_{" << m_start << "}m_{" << m_start + 1 << "}\\middle|\\middle|e_{" << e_start << "}e_{"
                << e_start + 1 << "}\\right>";
            break;
        case Fai:
            out << "f_{a_{" << a_start << "}i_{" << i_start << "}}";
            break;
        case Wabij:
            out << "\\left<a_{" << a_start << "}a_{" << a_start + 1 << "}\\middle|\\middle|i_{" << i_start << "}i_{"
                << i_start + 1 << "}\\right>";
            break;
        default:
            throw std::runtime_error("Interaction id is outside of the expected range!");
    }
}

[[nodiscard]] std::string interaction_to_string(Interaction interaction, int i_start, int a_start, int m_start,
                                                int e_start) {
    std::ostringstream out;
    interaction_to_string(interaction, i_start, a_start, m_start, e_start, out);
    return out.str();
}

[[nodiscard]] std::string interaction_to_string_latex(Interaction interaction, int i_start, int a_start, int m_start,
                                                      int e_start) {
    std::ostringstream out;
    interaction_to_string_latex(interaction, i_start, a_start, m_start, e_start, out);
    return out.str();
}

void increment_interaction_params(Interaction interaction, int* i_start, int* a_start, int* m_start, int* e_start) {
    int inc_i = 0, inc_a = 0, inc_m = 0, inc_e = 0;
    switch (interaction) {
        case Fab:
            inc_a = 1;
            break;
        case Fji:
            inc_i = 1;
            break;
        case Fia:
            break;
        case Wadbc:
            inc_a = 2;
            break;
        case Wjkil:
            inc_i = 2;
            break;
        case Wjaib:
            inc_a = 1;
            inc_i = 1;
            break;
        case Wicab:
            inc_a = 1;
            break;
        case Wijka:
            inc_i = 1;
            break;
        case Wacib:
            inc_a = 2;
            inc_i = 1;
            break;
        case Wjaik:
            inc_a = 1;
            inc_i = 2;
            break;
        case Wijab:
            break;
        case Fai:
            inc_i = 1;
            inc_a = 1;
            break;
        case Wabij:
            inc_i = 2;
            inc_a = 2;
            break;
    }

    if (i_start != nullptr) {
        *i_start += inc_i;
    }

    if (a_start != nullptr) {
        *a_start += inc_a;
    }

    if (m_start != nullptr) {
        *m_start -= inc_m;
    }

    if (e_start != nullptr) {
        *e_start -= inc_e;
    }
}

std::string Diagram::to_string() const {
    std::ostringstream out;

    int curr_i_ind = 1;
    int curr_a_ind = 1;
    int curr_m_ind = 1;
    int curr_e_ind = 1;

    int den = factor_denominator();

    if (den < 0) {
        out << '-';
        den = -den;
    }

    if (den != 1) {
        out << "1/" << den;
    }

    interaction_to_string(interaction, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind, out);
    increment_interaction_params(interaction, &curr_i_ind, &curr_a_ind, &curr_m_ind, &curr_e_ind);

    out << triple_string(triple_1, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    int internal_lines = triple_1.connections;

    int internal_particles = triple_1.particles;

    int internal_holes = internal_lines - internal_particles;

    int external_particles = triple_1.amplitude - internal_particles;

    int external_holes = triple_1.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string(triple_2, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    internal_lines = triple_2.connections;

    internal_particles = triple_2.particles;

    internal_holes = internal_lines - internal_particles;

    external_particles = triple_2.amplitude - internal_particles;

    external_holes = triple_2.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string(triple_3, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    internal_lines = triple_3.connections;

    internal_particles = triple_3.particles;

    internal_holes = internal_lines - internal_particles;

    external_particles = triple_3.amplitude - internal_particles;

    external_holes = triple_3.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string(triple_4, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    return out.str();
}

std::string Diagram::to_string_latex() const {
    std::ostringstream out;

    int curr_i_ind = 1;
    int curr_a_ind = 1;
    int curr_m_ind = 1;
    int curr_e_ind = 1;

    int den = factor_denominator();

    if (den < 0) {
        out << '-';
        den = -den;
    }

    if (den != 1) {
        out << "\\frac{1}{" << den << '}';
    }

    interaction_to_string_latex(interaction, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind, out);
    increment_interaction_params(interaction, &curr_i_ind, &curr_a_ind, &curr_m_ind, &curr_e_ind);

    out << triple_string_latex(triple_1, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    int internal_lines = triple_1.connections;

    int internal_particles = triple_1.particles;

    int internal_holes = internal_lines - internal_particles;

    int external_particles = triple_1.amplitude - internal_particles;

    int external_holes = triple_1.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string_latex(triple_2, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    internal_lines = triple_2.connections;

    internal_particles = triple_2.particles;

    internal_holes = internal_lines - internal_particles;

    external_particles = triple_2.amplitude - internal_particles;

    external_holes = triple_2.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string_latex(triple_3, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    internal_lines = triple_3.connections;

    internal_particles = triple_3.particles;

    internal_holes = internal_lines - internal_particles;

    external_particles = triple_3.amplitude - internal_particles;

    external_holes = triple_3.amplitude - internal_holes;

    curr_i_ind += external_holes;
    curr_a_ind += external_particles;
    curr_m_ind += internal_holes;
    curr_e_ind += internal_particles;

    out << triple_string_latex(triple_4, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);

    return out.str();
}

int Diagram::factor_denominator() const noexcept {
    int out = 1;

    int num_t_operators = 0;

    if (triple_1.amplitude != 0) {
        num_t_operators++;
    }
    if (triple_2.amplitude != 0) {
        num_t_operators++;
    }
    if (triple_3.amplitude != 0) {
        num_t_operators++;
    }
    if (triple_4.amplitude != 0) {
        num_t_operators++;
    }

    if (num_t_operators == 0) {
        return out;
    }

    if (num_t_operators >= 2) {
        if (triple_1 == triple_2) {
            out *= 2;
        }
    }

    if (num_t_operators >= 3) {
        if (triple_1 == triple_3) {
            out *= 2;
        }

        if (triple_2 == triple_3) {
            out *= 2;
        }
    }

    if (num_t_operators == 4) {
        if (triple_1 == triple_4) {
            out *= 2;
        }

        if (triple_2 == triple_4) {
            out *= 2;
        }

        if (triple_3 == triple_4) {
            out *= 2;
        }
    }

    unsigned char I[4], J[4], A[4], B[4], Io, Ao;

    switch (interaction) {
        case Fab:
        case Wicab:
        case Wjaik:
            Ao = 1;
            Io = 0;
            break;
        case Fji:
        case Wijka:
        case Wacib:  // Two particles, one hole gives 0 and 1 modulo 2.
            Ao = 0;
            Io = 1;
            break;
        case Fia:
        case Wadbc:  // We are doing things modulo 2, so even though these have 2 external lines,
        case Wjkil:  // they end up with zero modulo 2.
        case Wijab:
        case Wabij:
            Ao = 0;
            Io = 0;
            break;
        case Wjaib:
        case Fai:
            Ao = 1;
            Io = 1;
    }

    // Now for each diagram, we figure out the parameters.

    /*
     * Here's the equation that I worked out. Since we only care about the parity, this equation is
     * modulo 2. Here, $I_o$ and $A_o$ are the external lines on the operator, and the amplitudes
     * are ordered as they appear in the operator string.
     *
\begin{multline}
  \pi = \sum_{n = 1}^{4} \sum_{m = 1}^{n - 1} \left[I_n\left(I_m + A_m + B_m + J_m\right)
  + A_n\left(J_m + B_m\right) + \left(J_n + B_n\right) B_m\right] \\
  + \sum_{n = 1}^4\left(I_n + A_n\right) J_n + I_o\sum_{n = 1}^{4} \left(I_n + A_n + J_n + B_n\right)
  + A_o\sum_{n=1}^4 J_n
\end{equation}
     */

    I[0] = triple_1.external_holes() % 2;
    I[1] = triple_2.external_holes() % 2;
    I[2] = triple_3.external_holes() % 2;
    I[3] = triple_4.external_holes() % 2;

    A[0] = triple_1.external_particles() % 2;
    A[1] = triple_2.external_particles() % 2;
    A[2] = triple_3.external_particles() % 2;
    A[3] = triple_4.external_particles() % 2;

    J[0] = triple_1.internal_holes() % 2;
    J[1] = triple_2.internal_holes() % 2;
    J[2] = triple_3.internal_holes() % 2;
    J[3] = triple_4.internal_holes() % 2;

    B[0] = triple_1.internal_particles() % 2;
    B[1] = triple_2.internal_particles() % 2;
    B[2] = triple_3.internal_particles() % 2;
    B[3] = triple_4.internal_particles() % 2;

    char parity = 0;

    // In the following, addition becomes ^ and multiplication becomes &.

    // Start with the Io and Ao terms, as well as the diagonal term.
    for (int m = 0; m < 4; m++) {
        parity ^= Io & (I[m] ^ A[m] ^ J[m] ^ B[m]);
        parity ^= Ao & J[m];
        parity ^= (I[m] ^ A[m]) & J[m];
    }

    // Then the big double sum.
    for (int n = 0; n < 4; n++) {
        for (int m = 0; m < n; m++) {
            parity ^= I[n] & (I[m] ^ A[m] ^ B[m] ^ J[m]);
            parity ^= A[n] & (J[m] ^ B[m]);
            parity ^= (J[n] ^ B[n]) & B[m];
        }
    }

    // Now, if we have odd parity, multiply by -1.
    if (parity % 2 != 0) {
        out *= -1;
    }

    return out;
}

// std::string LambdaDiagram::to_string() const {
//
//     std::ostringstream out;
//
//     if (interaction < 0 || interaction > 12) {
//         throw std::runtime_error("Interaction id is outside of the expected range!");
//     }
//
//     int curr_i_ind = 1;
//     int curr_a_ind = 1;
//     int curr_m_ind = 1;
//     int curr_e_ind = 1;
//
//     out << triple_string(triple_1, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);
//
//     int internal_lines = std::get < 1 > (triple_1);
//
//     int internal_particles = std::get < 2 > (triple_1);
//
//     int internal_holes = internal_lines - internal_particles;
//
//     int external_particles = std::get < 0 > (triple_1) - internal_particles;
//
//     int external_holes = std::get < 0 > (triple_1) - internal_holes;
//
//     curr_i_ind += external_holes;
//     curr_a_ind += external_particles;
//     curr_m_ind += internal_holes;
//     curr_e_ind += internal_particles;
//
//     out << triple_string(triple_2, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);
//
//     internal_lines = std::get < 1 > (triple_2);
//
//     internal_particles = std::get < 2 > (triple_2);
//
//     internal_holes = internal_lines - internal_particles;
//
//     external_particles = std::get < 0 > (triple_2) - internal_particles;
//
//     external_holes = std::get < 0 > (triple_2) - internal_holes;
//
//     curr_i_ind += external_holes;
//     curr_a_ind += external_particles;
//     curr_m_ind += internal_holes;
//     curr_e_ind += internal_particles;
//
//     out << triple_string(triple_3, curr_i_ind, curr_a_ind, curr_m_ind, curr_e_ind);
//
//     internal_lines = std::get < 1 > (triple_3);
//
//     internal_particles = std::get < 2 > (triple_3);
//
//     internal_holes = internal_lines - internal_particles;
//
//     external_particles = std::get < 0 > (triple_3) - internal_particles;
//
//     external_holes = std::get < 0 > (triple_3) - internal_holes;
//
//     curr_i_ind += external_holes;
//     curr_a_ind += external_particles;
//     curr_m_ind = 1;
//     curr_e_ind = 1;
//
//     switch (interaction) {
//     case Fab:
//         out << "f(a" << curr_a_ind << ", e1)";
//         break;
//     case Fji:
//         out << "f(m1, i" << curr_i_ind << ")";
//         break;
//     case Fia:
//         out << "f(m1, e1)";
//         break;
//     case Wadbc:
//         out << "<a" << curr_a_ind << " a" << curr_a_ind + 1 << "||e1 e2>";
//         break;
//     case Wjkil:
//         out << "<m1 m2||i" << curr_i_ind << " i" << curr_i_ind + 1 << ">";
//         break;
//     case Wjaib:
//         out << "<m1 a" << curr_a_ind << "||i" << curr_i_ind << " e1>";
//         break;
//     case Wicab:
//         out << "<m1 a" << curr_a_ind << "||e1 e2>";
//         break;
//     case Wijak:
//         out << "<m1 m2||e1 i" << curr_i_ind << ">";
//         break;
//     case Wacib:
//         out << "<a" << curr_a_ind << " a" << curr_a_ind + 1 << "||i" << curr_i_ind << " m1>";
//         break;
//     case Wajik:
//         out << "<a" << curr_a_ind << " m1||i" << curr_i_ind << " i" << curr_i_ind + 1 << ">";
//         break;
//     case Wijab:
//         out << "<m1 m2||e1 e2>";
//         break;
//     case Fai:
//         out << "f(a" << curr_a_ind << ", i" << curr_i_ind << ")";
//         break;
//     case Wabij:
//         out << "<a" << curr_a_ind << " a" << curr_a_ind + 1 << "||i" << curr_i_ind << " i" << curr_i_ind + 1 <<
//         ">"; break;
//     default:
//         throw std::runtime_error("Interaction id is outside of the expected range!");
//     }
//
//     return out.str();
// }

FactoredDiagram::FactoredDiagram(std::list<Diagram> const& diagrams) : curr_triple_{Amplitude::T, 0, 0, 0} {
    for (auto diagram : diagrams) {
        add_diagram(diagram);
    }
}

FactoredDiagram::FactoredDiagram(int level) : level_{level} {}

void FactoredDiagram::add_diagram(Diagram const& diagram) {
    bool found = false;

    if (level_ >= 4) {
        leaves_.push_back(diagram);
        return;
    }

    if (diagram.get(level_) == triplet{Amplitude::T, 0, 0, 0}) {
        leaves_.push_back(diagram);
        return;
    }

    for (auto& branch : branches_) {
        if (branch.get_triplet() == diagram.get(level_)) {
            branch.add_diagram(diagram);
            found = true;
            break;
        }
    }

    if (!found) {
        auto& new_factor = branches_.emplace_back(level_ + 1);
        new_factor.curr_triple_ = diagram.get(level_);

        new_factor.add_diagram(diagram);
    }
}

std::string FactoredDiagram::to_string(int i_start, int a_start, int m_start, int e_start,
                                       std::ostringstream* __stream) const {
    std::ostringstream* stream = __stream;
    bool owns_stream = false;

    if (stream == nullptr) {
        owns_stream = true;
        stream = new std::ostringstream();
    }

    if (leaves_.size() + branches_.size() == 0) {
        *stream << "0";
    } else {
        int internal_particles = 0, internal_holes = 0, external_particles = 0, external_holes = 0;

        internal_particles = curr_triple_.internal_particles();

        internal_holes = curr_triple_.internal_holes();

        external_particles = curr_triple_.external_particles();

        external_holes = curr_triple_.external_holes();

        if (level_ != 0) {
            *stream << "(";
        }
        int new_i = i_start, new_a = a_start;

        size_t curr_pos = 0;
        for (auto const& leaf : leaves_) {
            int den = leaf.factor_denominator();
            if (den < 0) {
                *stream << '-';
                den = -den;
            }

            if (den != 1) {
                *stream << "1/" << den;
            }
            interaction_to_string(leaf.get_interaction(), i_start, a_start, 1, 1, *stream);
            increment_interaction_params(leaf.get_interaction(), &new_i, &new_a, nullptr, nullptr);

            curr_pos++;
            if (curr_pos <= leaves_.size() - 1) {
                *stream << " + ";
            }
        }

        curr_pos = 0;

        if (leaves_.size() > 0 && branches_.size() > 0) {
            *stream << " + ";
        }

        for (auto const& branch : branches_) {
            branch.to_string(i_start, a_start, m_start + internal_holes, e_start + internal_particles, stream);

            curr_pos++;

            if (curr_pos <= branches_.size() - 1) {
                *stream << " + ";
            }
        }

        if (level_ != 0) {
            *stream << ")";
        }

        triple_string(curr_triple_, new_i, new_a, m_start, e_start, *stream);
    }

    if (owns_stream) {
        std::string out = std::move(stream->str());
        delete stream;
        return out;
    } else {
        return "";
    }
}

std::string FactoredDiagram::to_string_latex(int i_start, int a_start, int m_start, int e_start,
                                             std::ostringstream* __stream) const {
    std::ostringstream* stream = __stream;
    bool owns_stream = false;

    if (stream == nullptr) {
        owns_stream = true;
        stream = new std::ostringstream();
    }

    if (leaves_.size() + branches_.size() == 0) {
        *stream << "0";
    } else {
        int internal_particles = 0, internal_holes = 0, external_particles = 0, external_holes = 0;

        internal_particles = curr_triple_.internal_particles();

        internal_holes = curr_triple_.internal_holes();

        external_particles = curr_triple_.external_particles();

        external_holes = curr_triple_.external_holes();

        if (level_ != 0) {
            *stream << "\\left(";
        }
        int new_i = i_start, new_a = a_start;

        size_t curr_pos = 0;
        for (auto const& leaf : leaves_) {
            int den = leaf.factor_denominator();
            if (den < 0) {
                *stream << '-';
                den = -den;
            } else if (curr_pos != 0) {
                *stream << " + ";
            }

            if (den != 1) {
                *stream << "\\frac{1}{" << den << '}';
            }
            interaction_to_string_latex(leaf.get_interaction(), i_start, a_start, 1, 1, *stream);
            increment_interaction_params(leaf.get_interaction(), &new_i, &new_a, nullptr, nullptr);

            curr_pos++;
        }

        curr_pos = 0;

        if (leaves_.size() > 0 && branches_.size() > 0) {
            *stream << " + ";
        }

        for (auto const& branch : branches_) {
            branch.to_string_latex(i_start, a_start, m_start + internal_holes, e_start + internal_particles, stream);

            curr_pos++;

            if (curr_pos <= branches_.size() - 1) {
                *stream << " + ";
            }
        }

        if (level_ != 0) {
            *stream << "\\right)";
        }

        triple_string_latex(curr_triple_, new_i, new_a, m_start, e_start, *stream);
    }

    if (owns_stream) {
        std::string out = std::move(stream->str());
        delete stream;
        return out;
    } else {
        return "";
    }
}

std::string FactoredDiagram::to_raw_string(int indent, std::ostringstream* __stream) const {
    bool owns_stream = false;
    std::ostringstream* stream = __stream;

    if (stream == nullptr) {
        stream = new std::ostringstream();
        owns_stream = true;
    }

    const char indent_string[] = "\t\t\t\t";

    int indent_offset = 4 - indent;
    if (indent_offset < 0) {
        indent_offset = 0;
    }
    if (indent_offset > 4) {
        indent_offset = 4;
    }

    *stream << (indent_string + indent_offset) << '{';
    triple_raw_string(curr_triple_, *stream);
    *stream << "}: [\n";

    for (auto const& leaf : leaves_) {
        *stream << '\t' << (indent_string + indent_offset) << "{";
        triple_raw_string(leaf.get_t1(), *stream);
        *stream << ", ";
        triple_raw_string(leaf.get_t2(), *stream);
        *stream << ", ";
        triple_raw_string(leaf.get_t3(), *stream);
        *stream << ", ";
        triple_raw_string(leaf.get_t4(), *stream);

        *stream << ", " << static_cast<int>(leaf.get_interaction()) << "},\n";
    }
    for (auto const& branch : branches_) {
        branch.to_raw_string(indent + 1, stream);
        *stream << ",\n";
    }
    *stream << (indent_string + indent_offset) << "]";

    if (owns_stream) {
        std::string out = stream->str();
        delete stream;
        return out;
    }

    return "";
}

}  // namespace diagram
