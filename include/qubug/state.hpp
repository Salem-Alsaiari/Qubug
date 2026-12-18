#pragma once
#include <complex>
#include <cstddef>
#include <random>
#include <string>
#include <vector>

namespace qubug {

using cplx = std::complex<double>;

// State of n qubits as 2^n complex amplitudes.
// Qubit 0 is the least significant bit of the basis index (same as Qiskit),
// so index 0b10 means qubit 1 = 1, qubit 0 = 0.
class State {
public:
    explicit State(int num_qubits);  // starts in |0...0>

    int num_qubits() const { return n_; }
    const std::vector<cplx>& amplitudes() const { return amp_; }

    // Single-qubit gates
    void h(int q);
    void x(int q);
    void y(int q);
    void z(int q);
    void s(int q);
    void t(int q);
    void rx(int q, double theta);
    void ry(int q, double theta);
    void rz(int q, double theta);

    // Two-qubit gates
    void cx(int control, int target);
    void cz(int control, int target);

    // Any 2x2 unitary [[a, b], [c, d]] on qubit q
    void apply1(int q, cplx a, cplx b, cplx c, cplx d);

    // |amplitude|^2 for every basis state
    std::vector<double> probabilities() const;

    // Measure qubit q: returns 0 or 1 and collapses the state
    int measure(int q, std::mt19937_64& rng);

    // <psi|P|psi> for a Pauli string like "ZZI".
    // Rightmost character acts on qubit 0 (Qiskit order).
    double expectation(const std::string& pauli) const;

private:
    void check_qubit(int q) const;

    int n_;
    std::vector<cplx> amp_;
};

}  // namespace qubug
