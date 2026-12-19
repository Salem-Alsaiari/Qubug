#pragma once
#include <string>

#include "qubug/circuit.hpp"

namespace qubug {

// Text diagram of a circuit, one line per qubit (q0 on top), as UTF-8:
//
//   q0: ─H──●────────
//           │
//   q1: ─H──⊕──RY(0.50)─
//
// Gates in the same layer share a column. If a two-qubit gate's vertical
// line would cross another gate in its layer, the layer is split into
// extra columns so nothing overlaps.
std::string draw(const Circuit& c);

}  // namespace qubug
