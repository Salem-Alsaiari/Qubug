#pragma once
#include <cstddef>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "qubug/state.hpp"

namespace qubug {

// One gate: what it is, which qubits, and its angle (rotations only).
struct Gate {
    enum class Kind { H, X, Y, Z, S, T, RX, RY, RZ, CX, CZ };
    Kind kind;
    int q0;            // target (single-qubit) or control (two-qubit)
    int q1 = -1;       // target for two-qubit gates, -1 otherwise
    double theta = 0;  // angle for RX/RY/RZ
};

inline Gate H(int q) { return {Gate::Kind::H, q}; }
inline Gate X(int q) { return {Gate::Kind::X, q}; }
inline Gate Y(int q) { return {Gate::Kind::Y, q}; }
inline Gate Z(int q) { return {Gate::Kind::Z, q}; }
inline Gate S(int q) { return {Gate::Kind::S, q}; }
inline Gate T(int q) { return {Gate::Kind::T, q}; }
inline Gate RX(int q, double th) { return {Gate::Kind::RX, q, -1, th}; }
inline Gate RY(int q, double th) { return {Gate::Kind::RY, q, -1, th}; }
inline Gate RZ(int q, double th) { return {Gate::Kind::RZ, q, -1, th}; }
inline Gate CX(int control, int target) { return {Gate::Kind::CX, control, target}; }
inline Gate CZ(int control, int target) { return {Gate::Kind::CZ, control, target}; }

// Readable form, e.g. "H(0)", "CX(0, 1)", "RY(1, 0.50)"
std::string name(const Gate& g);

// Apply a gate to a state right away: s << H(0) << CX(0, 1);
State& operator<<(State& s, const Gate& g);

// A stored list of gates. Each gate is placed in the earliest layer
// (time step) where all its qubits are free, so gates on different
// qubits share a layer: H(0), H(1) -> layer 0, CX(0, 1) -> layer 1.
class Circuit {
public:
    explicit Circuit(int num_qubits);

    Circuit& operator<<(const Gate& g);  // validates qubits, then appends
    Circuit& barrier();                  // gates added later start in a new layer

    int num_qubits() const { return n_; }
    const std::vector<Gate>& gates() const { return gates_; }
    int layer_of(std::size_t gate_index) const { return layer_of_.at(gate_index); }
    int depth() const { return depth_; }

    // Gate indices grouped by layer: layers()[k] = gates in time step k
    std::vector<std::vector<std::size_t>> layers() const;

    // Start from |0...0> and apply every gate
    State run() const;

    // Gate noise: a copy where each gate, with probability p, is followed by a
    // random error on its qubits (X, Y or Z; for two-qubit gates one of the 15
    // pairs like XI or ZY). This is Qiskit's depolarizing noise.
    Circuit noisy(double p, std::mt19937_64& rng) const;

    // Counts like State::sample, but every shot runs its own noisy copy
    std::map<std::string, int> sample(int shots, double p, std::mt19937_64& rng) const;

private:
    int n_;
    std::vector<Gate> gates_;
    std::vector<int> layer_of_;
    std::vector<int> next_free_;  // per qubit: first layer it is free in
    int depth_ = 0;
};

}  // namespace qubug
