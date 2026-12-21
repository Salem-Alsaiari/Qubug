#include "qubug/stepper.hpp"

#include <algorithm>
#include <complex>
#include <numeric>

namespace qubug {

void apply_inverse(State& s, const Gate& g) {
    using K = Gate::Kind;
    switch (g.kind) {
        case K::S: s.apply1(g.q0, 1, 0, 0, cplx(0, -1)); break;  // S dagger
        case K::T: s.apply1(g.q0, 1, 0, 0, cplx(std::polar(1.0, -std::atan(1.0)))); break;  // T dagger
        case K::RX: s.rx(g.q0, -g.theta); break;
        case K::RY: s.ry(g.q0, -g.theta); break;
        case K::RZ: s.rz(g.q0, -g.theta); break;
        default: s << g; break;  // H, X, Y, Z, CX, CZ are their own inverse
    }
}

Stepper::Stepper(const Circuit& c)
    : circuit_(c), order_(c.gates().size()), state_(c.num_qubits()) {
    std::iota(order_.begin(), order_.end(), 0);
    // stable: gates in the same layer keep the order they were added
    std::stable_sort(order_.begin(), order_.end(), [&](std::size_t a, std::size_t b) {
        return circuit_.layer_of(a) < circuit_.layer_of(b);
    });
}

int Stepper::layer_at(std::size_t step) const { return circuit_.layer_of(order_[step]); }

bool Stepper::next() {
    if (at_end()) return false;
    state_ << circuit_.gates()[order_[pos_]];
    ++pos_;
    return true;
}

bool Stepper::back() {
    if (at_start()) return false;
    --pos_;
    apply_inverse(state_, circuit_.gates()[order_[pos_]]);
    return true;
}

bool Stepper::next_layer() {
    if (at_end()) return false;
    const int layer = layer_at(pos_);
    while (!at_end() && layer_at(pos_) == layer) next();
    return true;
}

bool Stepper::back_layer() {
    if (at_start()) return false;
    const int layer = layer_at(pos_ - 1);
    while (!at_start() && layer_at(pos_ - 1) == layer) back();
    return true;
}

void Stepper::reset() {
    state_ = State(circuit_.num_qubits());  // exact restart, no rounding drift
    pos_ = 0;
}

void Stepper::run_to_end() {
    while (next()) {}
}

}  // namespace qubug
