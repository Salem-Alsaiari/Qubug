#pragma once
#include <cstddef>
#include <vector>

#include "qubug/circuit.hpp"

namespace qubug {

// Walks through a circuit one gate or one layer at a time, forward and back.
// Gates run in layer order (all of layer 0, then layer 1, ...), so a layer is
// always a contiguous run of steps. Going back applies each gate's inverse,
// so memory stays at one state no matter how long the circuit is.
class Stepper {
public:
    explicit Stepper(const Circuit& c);  // starts at |0...0>, before any gate

    const Circuit& circuit() const { return circuit_; }
    const State& state() const { return state_; }

    // Steps taken so far: 0 = start, total_steps() = whole circuit applied
    std::size_t position() const { return pos_; }
    std::size_t total_steps() const { return order_.size(); }
    bool at_start() const { return pos_ == 0; }
    bool at_end() const { return pos_ == order_.size(); }

    // Index into circuit().gates() of the gate run at step k (0-based)
    std::size_t gate_at_step(std::size_t k) const { return order_.at(k); }

    bool next();        // apply one gate; false if already at the end
    bool back();        // undo one gate; false if already at the start
    bool next_layer();  // apply the rest of the current layer
    bool back_layer();  // undo back to the start of the previous layer
    void reset();       // back to |0...0>
    void run_to_end();

private:
    int layer_at(std::size_t step) const;

    Circuit circuit_;
    std::vector<std::size_t> order_;  // gate indices in layer order
    State state_;
    std::size_t pos_ = 0;
};

// Apply the gate that undoes g (H, X, Y, Z, CX, CZ undo themselves)
void apply_inverse(State& s, const Gate& g);

}  // namespace qubug
