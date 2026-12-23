// VQE for the hydrogen molecule: finds the lowest energy of H2 at several bond
// lengths and compares it with the exact answer. Then does it again the way real
// hardware has to, estimating every energy from a limited number of measurements
// (shots), and with gates that sometimes go wrong, then corrects for those. Exits with 1 if the results are off.
//
// Two qubits, one per electron (one spin up, one spin down): 0 = the electron is
// in the low (bonding) orbital, 1 = in the high (antibonding) one.
// Energies are in hartree, distances in bohr unless named otherwise.
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "qubug/circuit.hpp"

using namespace qubug;

const double PI = std::acos(-1.0);
const double BOHR = 0.529177210903;  // in angstrom

// ---- Chemistry: the Hamiltonian from the STO-3G basis -----------------------
// Each atom has one orbital, a sum of 3 Gaussians. Integrals between Gaussians
// have closed forms (Szabo & Ostlund, "Modern Quantum Chemistry", appendix A).

const double EXPONENT[3] = {3.42525091, 0.62391373, 0.16885540};
const double WEIGHT[3] = {0.15432897, 0.53532814, 0.44463454};

double weight(int i) { return WEIGHT[i] * std::pow(2 * EXPONENT[i] / PI, 0.75); }  // with normalization

double boys(double t) { return t < 1e-10 ? 1 - t / 3 : 0.5 * std::sqrt(PI / t) * std::erf(std::sqrt(t)); }

struct Molecule {
    double at[2];  // atom positions on a line

    double sq(double x, double y) const { return (x - y) * (x - y); }

    // overlap and one-electron energy (kinetic + attraction to both nuclei)
    // between the orbitals on atoms a and b
    void one_electron(int a, int b, double& overlap, double& energy) const {
        overlap = energy = 0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double p = EXPONENT[i], q = EXPONENT[j], sum = p + q, r2 = sq(at[a], at[b]);
                const double k = weight(i) * weight(j) * std::exp(-p * q / sum * r2);
                const double s = k * std::pow(PI / sum, 1.5), mid = (p * at[a] + q * at[b]) / sum;
                overlap += s;
                energy += s * p * q / sum * (3 - 2 * p * q / sum * r2);
                for (double nucleus : at) energy -= k * 2 * PI / sum * boys(sum * sq(mid, nucleus));
            }
    }

    // repulsion (ab|cd) between one electron in orbitals a, b and another in c, d
    double repulsion(int a, int b, int c, int d) const {
        double total = 0;
        for (int n = 0; n < 81; ++n) {
            const int i = n % 3, j = n / 3 % 3, k = n / 9 % 3, l = n / 27;
            const double p = EXPONENT[i], q = EXPONENT[j], r = EXPONENT[k], s = EXPONENT[l];
            const double pq = p + q, rs = r + s;
            const double mid1 = (p * at[a] + q * at[b]) / pq, mid2 = (r * at[c] + s * at[d]) / rs;
            total += weight(i) * weight(j) * weight(k) * weight(l) * 2 * std::pow(PI, 2.5) /
                     (pq * rs * std::sqrt(pq + rs)) *
                     std::exp(-p * q / pq * sq(at[a], at[b]) - r * s / rs * sq(at[c], at[d])) *
                     boys(pq * rs / (pq + rs) * sq(mid1, mid2));
        }
        return total;
    }
};

struct Term {
    std::string pauli;
    double weight;
};

struct Hamiltonian {
    std::vector<Term> terms;
    double exact;  // ground-state energy from solving the 2x2 matrix by hand
};

Hamiltonian hydrogen(double distance) {
    const Molecule m{{0, distance}};
    double same, overlap, e_same, e_cross;
    m.one_electron(0, 0, same, e_same);
    m.one_electron(0, 1, overlap, e_cross);

    // molecular orbitals: low = (atom0 + atom1), high = (atom0 - atom1), normalized
    const double low = (e_same + e_cross) / (1 + overlap), high = (e_same - e_cross) / (1 - overlap);
    const double c[2] = {1 / std::sqrt(2 * (1 + overlap)), 1 / std::sqrt(2 * (1 - overlap))};
    auto repulsion = [&](int p, int q, int r, int s) {  // between molecular orbitals
        double total = 0;
        for (int n = 0; n < 16; ++n) {
            const int a = n & 1, b = n >> 1 & 1, d = n >> 2 & 1, e = n >> 3 & 1;
            const int sign = (p & a) ^ (q & b) ^ (r & d) ^ (s & e) ? -1 : 1;
            total += sign * m.repulsion(a, b, d, e);
        }
        return total * c[p] * c[q] * c[r] * c[s];
    };

    // energy of |00>, |01> (same as |10>) and |11>; `swing` moves both electrons
    // between orbitals at once, which is what the XX term does
    const double nuclei = 1 / distance;
    const double e00 = nuclei + 2 * low + repulsion(0, 0, 0, 0);
    const double e01 = nuclei + low + high + repulsion(0, 0, 1, 1);
    const double e11 = nuclei + 2 * high + repulsion(1, 1, 1, 1);
    const double swing = repulsion(0, 1, 0, 1);
    return {{{"II", (e00 + 2 * e01 + e11) / 4},
             {"IZ", (e00 - e11) / 4},
             {"ZI", (e00 - e11) / 4},
             {"ZZ", (e00 - 2 * e01 + e11) / 4},
             {"XX", swing}},
            (e00 + e11) / 2 - std::hypot((e00 - e11) / 2, swing)};
}

// ---- VQE --------------------------------------------------------------------

// Trial state cos(theta/2)|00> + sin(theta/2)|11>
Circuit ansatz(double theta) {
    Circuit c(2);
    c << RY(0, theta) << CX(0, 1);
    return c;
}

double energy(const Hamiltonian& h, double theta) {
    const State s = ansatz(theta).run();
    double e = 0;
    for (const Term& t : h.terms) e += t.weight * s.expectation(t.pauli);
    return e;
}

struct Result {
    double energy, theta;
    int steps;
};

// Gradient descent. Whatever the molecule is, the energy has this shape, where
// A, B and C are fixed numbers:
//   E(theta) = A + B cos(theta) + C sin(theta)
// so (E(theta + 90 deg) - E(theta - 90 deg)) / 2 is exactly its slope,
// -B sin(theta) + C cos(theta). This is the parameter-shift rule.
Result vqe(const Hamiltonian& h, bool print = false) {
    double theta = 0;  // |00>: both electrons in the low orbital (Hartree-Fock)
    int step = 0;
    for (; step < 1000; ++step) {
        const double slope = (energy(h, theta + PI / 2) - energy(h, theta - PI / 2)) / 2;
        if (print) std::printf("  step %2d  theta %+.5f  energy %.6f\n", step, theta, energy(h, theta));
        if (std::fabs(slope) < 1e-5) break;
        theta -= slope;
    }
    return {energy(h, theta), theta, step};
}

// ---- The same with shots ----------------------------------------------------

// Average of a Pauli string over the shots: a shot counts as -1 if an odd number
// of the string's qubits came out 1, else +1.
double average(const std::map<std::string, int>& counts, const std::string& pauli) {
    double sum = 0, shots = 0;
    for (const auto& [bits, count] : counts) {
        int sign = 1;
        for (std::size_t i = 0; i < bits.size(); ++i)
            if (pauli[i] != 'I' && bits[i] == '1') sign = -sign;
        sum += sign * count;
        shots += count;
    }
    return sum / shots;
}

// The same circuit with `scale` (1, 3, 5...) times the gate errors: every gate G
// becomes G, undo G, G... The extra pairs cancel out, but their errors don't.
Circuit fold(const Circuit& c, int scale) {
    Circuit out(c.num_qubits());
    for (const Gate& g : c.gates()) {
        Gate undo = g;
        undo.theta = -g.theta;  // H and CX undo themselves (S and T don't, but we have none)
        out << g;
        for (int i = 1; i < scale; i += 2) out << undo << g;
    }
    return out;
}

// Energy estimated from 2 * shots runs. One set of shots gives II, IZ, ZI and ZZ.
// XX needs its own: H turns an X measurement into a Z one, which is all we can do.
// `noise` is the chance of an error after each gate, `scale` multiplies it (see fold).
double measured_energy(const Hamiltonian& h, double theta, int shots, std::mt19937_64& rng, double noise = 0,
                       int scale = 1) {
    Circuit c = ansatz(theta);
    const auto z = fold(c, scale).sample(shots, noise, rng);
    c << H(0) << H(1);
    const auto x = fold(c, scale).sample(shots, noise, rng);
    double e = 0;
    for (const Term& t : h.terms) e += t.weight * average(t.pauli == "XX" ? x : z, t.pauli);
    return e;
}

// Exact for any shift if the energies are exact. With shots, a small shift divides
// their noise by a small number and blows it up; 90 deg has the largest divisor, 2.
double measured_slope(const Hamiltonian& h, double theta, double shift, int shots, std::mt19937_64& rng,
                      double noise = 0) {
    return (measured_energy(h, theta + shift, shots, rng, noise) - measured_energy(h, theta - shift, shots, rng, noise)) /
           (2 * std::sin(shift));
}

// Typical (root mean square) distance from `truth` over 200 tries
template <class F>
double typical_error(double truth, F estimate) {
    double sum = 0;
    for (int i = 0; i < 200; ++i) sum += std::pow(estimate() - truth, 2);
    return std::sqrt(sum / 200);
}

bool with_shots(const Hamiltonian& h, const Result& best) {
    const double degree = PI / 180;
    std::mt19937_64 rng(2026);
    bool ok = true;

    std::puts("\n\nWith shots, H2 at 1.4 bohr (each energy takes two sets: one for the Z terms, one for XX)\n");
    std::puts("Energy at each theta: one estimate from 1000 shots, then the typical error by shots");
    std::puts("   theta      exact   estimate      100     1000    10000");
    auto row = [&](double theta, const char* note) {
        const double exact = energy(h, theta);
        std::printf("  %+6.1f  %9.4f  %9.4f", theta / degree, exact, measured_energy(h, theta, 1000, rng));
        double error[3];
        int shots = 100;
        for (double& e : error) {
            e = typical_error(exact, [&] { return measured_energy(h, theta, shots, rng); });
            std::printf("  %7.4f", e);
            shots *= 10;
        }
        std::printf("%s\n", note);
        ok &= error[0] > 7 * error[2] && error[0] < 13 * error[2];  // 100x the shots, 10x closer
    };
    for (int d = -180; d <= 180; d += 30) row(d * degree, d == 0 ? "  Hartree-Fock" : "");
    row(best.theta, "  lowest energy");

    const double slope = (energy(h, PI / 2) - energy(h, -PI / 2)) / 2;
    std::printf("\nSlope at theta = 0 (exact %.4f) and VQE, 1000 shots, by shift\n", slope);
    std::puts("     shift  typical slope error  VQE energy above exact (average of 200)");
    double miss = 0;
    for (double shift : {0.001, 0.01, 0.1, 1.0, PI / 2}) {
        const double error = typical_error(slope, [&] { return measured_slope(h, 0, shift, 1000, rng); });
        miss = 0;
        for (int i = 0; i < 200; ++i) {
            double theta = 0;
            for (int step = 0; step < 30; ++step) theta -= measured_slope(h, theta, shift, 1000, rng);
            miss += (energy(h, theta) - h.exact) / 200;
        }
        std::printf("  %6.2f deg  %19.4f  %22.5f\n", shift / degree, error, miss);
    }
    std::puts("Chemists aim for 0.0016 hartree (\"chemical accuracy\").");
    return ok && miss < 0.0016;  // the 90 deg shift gets there
}

// More shots average out shot noise, but not gate errors: those push every
// reading the same way, up.
bool with_gate_noise(const Hamiltonian& h, const Result& best) {
    std::mt19937_64 rng(2026);
    double error[3], miss = 0;
    std::puts("\n\nWith gate errors too, H2 at 1.4 bohr\n");
    std::puts("            reading at the best theta     typical error by shots    VQE, 1000 shots (average of 100)");
    std::puts("gate error            (exact -1.1373)      100     1000    10000    theta  exact energy there");
    for (double noise : {0.0, 0.001, 0.01, 0.05}) {
        double reading = 0;
        int shots = 100;
        for (double& e : error) {
            reading = 0;
            e = typical_error(best.energy, [&] {
                const double m = measured_energy(h, best.theta, shots, rng, noise);
                reading += m / 200;
                return m;
            });
            shots *= 10;
        }
        double angle = 0;
        miss = 0;
        for (int i = 0; i < 100; ++i) {
            double theta = 0;
            for (int step = 0; step < 30; ++step) theta -= measured_slope(h, theta, PI / 2, 1000, rng, noise);
            angle += theta / 100;
            miss += (energy(h, theta) - h.exact) / 100;
        }
        std::printf("%9.1f%%  %25.4f  %7.4f  %7.4f  %7.4f  %+6.1f  %18.4f\n", noise * 100, reading, error[0], error[1],
                    error[2], angle * 180 / PI, h.exact + miss);
    }
    // at 5% the readings stay far off, yet VQE still finds a good theta
    return error[2] > 0.05 && miss < 0.0016;
}

// Zero-noise extrapolation: we can't turn the gate errors down, but we can turn
// them up. Read the energy at 1x, 3x and 5x the errors, then follow the trend
// back to 0x. The weights below are the value at 0 of the line through the
// readings at 1 and 3, and of the parabola through those at 1, 3 and 5.
bool with_extrapolation(const Hamiltonian& h, const Result& best) {
    std::mt19937_64 rng(2026);
    const int tries = 200;
    bool ok = true;
    std::puts("\n\nZero-noise extrapolation at the best theta, 10000 shots per reading (exact -1.1373)\n");
    std::puts("                     average result                     typical error");
    std::puts("gate error   as read      line  parabola     as read     line  parabola");
    for (double noise : {0.001, 0.01, 0.05}) {
        double average[3] = {}, error[3] = {};
        for (int i = 0; i < tries; ++i) {
            const double e1 = measured_energy(h, best.theta, 10000, rng, noise, 1);
            const double e3 = measured_energy(h, best.theta, 10000, rng, noise, 3);
            const double e5 = measured_energy(h, best.theta, 10000, rng, noise, 5);
            const double result[3] = {e1, (3 * e1 - e3) / 2, (15 * e1 - 10 * e3 + 3 * e5) / 8};
            for (int k = 0; k < 3; ++k) {
                average[k] += result[k] / tries;
                error[k] += std::pow(result[k] - best.energy, 2) / tries;
            }
        }
        for (double& e : error) e = std::sqrt(e);
        std::printf("%9.1f%%  %8.4f  %8.4f  %8.4f     %7.4f  %7.4f   %7.4f\n", noise * 100, average[0], average[1],
                    average[2], error[0], error[1], error[2]);
        if (noise >= 0.01) ok &= error[1] < error[0] / 2 && error[2] < error[0] / 2;
    }
    return ok;
}

int main() {
    bool ok = true;

    // Szabo & Ostlund's worked example, H2 at 1.4 bohr
    const Hamiltonian h = hydrogen(1.4);
    std::puts("H2 at 1.4 bohr (0.741 angstrom)\n\nHamiltonian:");
    for (const Term& t : h.terms) std::printf("  %+.5f %s\n", t.weight, t.pauli.c_str());
    std::puts("\nVQE:");
    const Result r = vqe(h, true);
    std::printf("\nStart (Hartree-Fock)  %.4f   textbook -1.1167\n", energy(h, 0));
    std::printf("VQE                   %.4f   textbook -1.1373\n\n", r.energy);
    ok &= std::fabs(energy(h, 0) + 1.1167) < 1e-4 && std::fabs(r.energy + 1.1373) < 1e-4;

    std::puts("Bond length sweep (energies in hartree):");
    std::puts("  angstrom  Hartree-Fock        VQE      exact    error  steps");
    double best = 0, best_length = 0;
    for (double length : {0.3, 0.4, 0.5, 0.6, 0.7, 0.735, 0.8, 0.9, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0}) {
        const Hamiltonian hl = hydrogen(length / BOHR);
        const Result v = vqe(hl);
        const double error = std::fabs(v.energy - hl.exact);
        std::printf("  %8.3f  %12.6f  %9.6f  %9.6f  %.0e  %5d\n", length, energy(hl, 0), v.energy, hl.exact, error, v.steps);
        ok &= error < 1e-6;
        if (v.energy < best) best = v.energy, best_length = length;
    }
    std::printf("\nLowest energy: %.4f at %.3f angstrom\n", best, best_length);
    ok &= with_shots(h, r);
    ok &= with_gate_noise(h, r);
    ok &= with_extrapolation(h, r);
    std::puts(ok ? "\nPASS: matches the exact and textbook energies" : "\nFAIL: energies don't match");
    return ok ? 0 : 1;
}
