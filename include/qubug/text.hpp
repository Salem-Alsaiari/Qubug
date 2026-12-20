#pragma once
#include <istream>
#include <string>

#include "qubug/circuit.hpp"

namespace qubug {

// Read one circuit in text form; throws (std::exception) on bad input.
//   qubits 2
//   h 0
//   ry 1 0.5
//   cx 0 1
//   end            (optional at the end of the stream)
// Gates: h x y z s t <q>, rx ry rz <q> <angle>, cx cz <control> <target>
Circuit read_circuit(std::istream& in);

// JSON with the gates in step order and the state after every step:
// {"qubits":n,"depth":d,"steps":[{"name","q0","q1","layer"}...],
//  "states":[[[re,im]...] for steps 0..total]}
std::string trace_json(const Circuit& c);

}  // namespace qubug
