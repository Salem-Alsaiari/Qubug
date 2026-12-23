// Reads circuits as text on stdin and prints each final state.
// Used by tests/qiskit_check.py to compare Qubug against Qiskit.
//
// Input (any number of circuits):     Output for each circuit:
//   qubits 2                            2^n lines "real imag", qubit 0 = lowest bit
//   h 0                                 end
//   ry 1 0.5
//   cx 0 1
//   end
//
// With `run_circuit SHOTS P` it runs each circuit SHOTS times with gate error
// probability P and prints counts instead: lines "bits count", then "end".
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>

#include "qubug/text.hpp"

using namespace qubug;

int main(int argc, char** argv) {
    try {
        const int shots = argc == 3 ? std::stoi(argv[1]) : 0;
        const double p = argc == 3 ? std::stod(argv[2]) : 0;
        std::mt19937_64 rng(2026);
        while (std::cin >> std::ws, !std::cin.eof()) {
            const Circuit c = read_circuit(std::cin);
            if (argc == 3) {
                for (const auto& [bits, count] : c.sample(shots, p, rng))
                    std::printf("%s %d\n", bits.c_str(), count);
                std::printf("end\n");
                continue;
            }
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
