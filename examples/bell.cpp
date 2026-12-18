// Builds a Bell state (|00> + |11>) / sqrt(2) and prints it.
#include <cstdio>
#include <random>

#include "qubug/circuit.hpp"

int main() {
    using namespace qubug;
    Circuit c(2);
    c << H(0)
      << CX(0, 1);
    State s = c.run();
    std::printf("Circuit: %zu gates, depth %d\n\n", c.gates().size(), c.depth());

    std::puts("Bell state probabilities:");
    const auto p = s.probabilities();
    for (std::size_t i = 0; i < p.size(); ++i)
        std::printf("  |%d%d>  %.3f\n", int(i >> 1 & 1), int(i & 1), p[i]);

    std::printf("<ZZ> = %.3f  (qubits always agree)\n", s.expectation("ZZ"));

    std::mt19937_64 rng(std::random_device{}());
    std::puts("10 measurements (q1 q0):");
    for (int k = 0; k < 10; ++k) {
        State copy = s;
        const int m0 = copy.measure(0, rng), m1 = copy.measure(1, rng);
        std::printf("  %d%d\n", m1, m0);
    }
}
