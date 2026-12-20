// Reads circuits as text on stdin and prints each final state.
// Used by tests/qiskit_check.py to compare Qubug against Qiskit.
//
// Input (any number of circuits):     Output for each circuit:
//   qubits 2                            2^n lines "real imag", qubit 0 = lowest bit
//   h 0                                 end
//   ry 1 0.5
//   cx 0 1
//   end
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>

#include "qubug/text.hpp"

using namespace qubug;

int main() {
    try {
        while (std::cin >> std::ws, !std::cin.eof()) {
            const Circuit c = read_circuit(std::cin);
            const State s = c.run();  // keep it alive: run().amplitudes() would dangle
            for (const cplx& a : s.amplitudes())
                std::printf("%.17g %.17g\n", a.real(), a.imag());
            std::printf("end\n");
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "run_circuit: %s\n", e.what());
        return 1;
    }
}
