#include "qubug/circuit.hpp"

#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace qubug {

std::string name(const Gate& g) {
    static const char* names[] = {"H", "X", "Y", "Z", "S", "T", "RX", "RY", "RZ", "CX", "CZ"};
    char buf[48];
    const char* nm = names[int(g.kind)];
    if (g.kind == Gate::Kind::CX || g.kind == Gate::Kind::CZ)
        std::snprintf(buf, sizeof buf, "%s(%d, %d)", nm, g.q0, g.q1);
    else if (g.kind == Gate::Kind::RX || g.kind == Gate::Kind::RY || g.kind == Gate::Kind::RZ)
        std::snprintf(buf, sizeof buf, "%s(%d, %.2f)", nm, g.q0, g.theta);
    else
        std::snprintf(buf, sizeof buf, "%s(%d)", nm, g.q0);
    return buf;
}

State& operator<<(State& s, const Gate& g) {
    using K = Gate::Kind;
    switch (g.kind) {
        case K::H: s.h(g.q0); break;
        case K::X: s.x(g.q0); break;
        case K::Y: s.y(g.q0); break;
        case K::Z: s.z(g.q0); break;
        case K::S: s.s(g.q0); break;
        case K::T: s.t(g.q0); break;
        case K::RX: s.rx(g.q0, g.theta); break;
        case K::RY: s.ry(g.q0, g.theta); break;
        case K::RZ: s.rz(g.q0, g.theta); break;
        case K::CX: s.cx(g.q0, g.q1); break;
        case K::CZ: s.cz(g.q0, g.q1); break;
    }
    return s;
}

Circuit::Circuit(int num_qubits) : n_(num_qubits), next_free_(num_qubits, 0) {
    if (num_qubits < 1 || num_qubits > 30)
        throw std::invalid_argument("num_qubits must be 1..30");
}

Circuit& Circuit::operator<<(const Gate& g) {
    const bool two = g.kind == Gate::Kind::CX || g.kind == Gate::Kind::CZ;
    auto valid = [&](int q) { return q >= 0 && q < n_; };
    if (!valid(g.q0) || (two && !valid(g.q1)))
        throw std::out_of_range("gate qubit index out of range");
    if (two && g.q0 == g.q1) throw std::invalid_argument("control == target");

    int layer = next_free_[g.q0];
    if (two) layer = std::max(layer, next_free_[g.q1]);
    next_free_[g.q0] = layer + 1;
    if (two) next_free_[g.q1] = layer + 1;

    gates_.push_back(g);
    layer_of_.push_back(layer);
    depth_ = std::max(depth_, layer + 1);
    return *this;
}

std::vector<std::vector<std::size_t>> Circuit::layers() const {
    std::vector<std::vector<std::size_t>> out(depth_);
    for (std::size_t i = 0; i < gates_.size(); ++i) out[layer_of_[i]].push_back(i);
    return out;
}

State Circuit::run() const {
    State s(n_);
    for (const Gate& g : gates_) s << g;
    return s;
}

}  // namespace qubug
