// WebAssembly entry point for the browser debugger. Built with: make wasm
#include <emscripten/emscripten.h>

#include <sstream>
#include <stdexcept>
#include <string>

#include "qubug/text.hpp"

using namespace qubug;

constexpr int MAX_QUBITS = 10;  // the trace holds 2^n amplitudes for every step

// Circuit text in, trace JSON out, or {"error":"..."} for bad input.
extern "C" EMSCRIPTEN_KEEPALIVE const char* qubug_trace(const char* text) {
    static std::string out;  // stays valid until the next call; JS copies it right away
    try {
        std::istringstream in(text);
        const Circuit c = read_circuit(in);
        if (c.num_qubits() > MAX_QUBITS) throw std::runtime_error("at most 10 qubits in the browser");
        out = trace_json(c);
    } catch (const std::exception& e) {
        std::string msg;
        for (const char ch : std::string(e.what()))
            if (ch != '"' && ch != '\\') msg += ch;  // keep the JSON valid
        out = "{\"error\":\"" + msg + "\"}";
    }
    return out.c_str();
}
