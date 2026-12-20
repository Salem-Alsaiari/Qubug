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

#include "qubug/circuit.hpp"

using namespace qubug;

static Gate read_gate(const std::string& op) {
    int a, b;
    double th;
    auto need = [](bool ok) { if (!ok) throw std::runtime_error("bad gate arguments"); };
    if (op == "cx" || op == "cz") {
        need(bool(std::cin >> a >> b));
        return op == "cx" ? CX(a, b) : CZ(a, b);
    }
    if (op == "rx" || op == "ry" || op == "rz") {
        need(bool(std::cin >> a >> th));
        return op == "rx" ? RX(a, th) : op == "ry" ? RY(a, th) : RZ(a, th);
    }
    need(bool(std::cin >> a));
    if (op == "h") return H(a);
    if (op == "x") return X(a);
    if (op == "y") return Y(a);
    if (op == "z") return Z(a);
    if (op == "s") return S(a);
    if (op == "t") return T(a);
    throw std::runtime_error("unknown gate: " + op);
}

int main() {
    try {
        std::string word;
        int n;
        while (std::cin >> word) {
            if (word != "qubits" || !(std::cin >> n)) throw std::runtime_error("expected 'qubits N'");
            Circuit c(n);
            while (std::cin >> word && word != "end") c << read_gate(word);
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
