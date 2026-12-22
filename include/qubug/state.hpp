#pragma once
#include <array>
#include <complex>
#include <cstddef>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace qubug {

// Amplitude precision. Default double; build with -DQUBUG_FLOAT for single
// precision (half the memory traffic, twice the SIMD width, ~1e-6 accuracy).
#ifdef QUBUG_FLOAT
using real = float;
#else
using real = double;
#endif
using cplx = std::complex<real>;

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

    // Diagonal 2x2 unitary diag(d0, d1) on qubit q (cheaper than apply1)
    void apply_diag(int q, cplx d0, cplx d1);

    // Any 4x4 unitary (row-major) on qubits a and b. Rows and columns are
    // indexed by 2 * (bit of a) + (bit of b), so CX(a, b) swaps rows 2 and 3.
    void apply2(int a, int b, const std::array<cplx, 16>& m);

    // One fused operation for apply_ops: a 2x2 on qubit a (M1, in m[0..3]),
    // a 4x4 on qubits a, b (M2, same layout as apply2), or CX/CZ(a, b).
    // M3: an 8x8 on qubits a, b, c, where bit 0 / 1 / 2 of a row or column
    // index is the bit of a / b / c.
    struct Op {
        enum Kind { M1, M2, CX, CZ, M3 } kind;
        int a, b = -1, c = -1;
        std::array<cplx, 64> m{};
    };

    // Apply ops in order, faster than one by one: consecutive ops are grouped
    // and each group runs on cache-sized pieces of the state, so the state
    // goes through main memory once per group instead of once per op.
    void apply_ops(const std::vector<Op>& ops);

    // |amplitude|^2 for every basis state
    std::vector<double> probabilities() const;

    // Measure qubit q: returns 0 or 1 and collapses the state
    int measure(int q, std::mt19937_64& rng);

    // Measure all qubits `shots` times, each on a fresh copy of the state (this
    // one doesn't collapse). Returns how often each result came up, e.g.
    // {"00": 507, "11": 493}. Rightmost character is qubit 0 (Qiskit order).
    std::map<std::string, int> sample(int shots, std::mt19937_64& rng) const;

    // <psi|P|psi> for a Pauli string like "ZZI".
    // Rightmost character acts on qubit 0 (Qiskit order).
    double expectation(const std::string& pauli) const;

private:
    void check_qubit(int q) const;

    int n_;
    std::vector<cplx> amp_;
};

}  // namespace qubug
