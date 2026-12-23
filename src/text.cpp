#include "qubug/text.hpp"

#include <cstdio>
#include <stdexcept>

#include "qubug/stepper.hpp"

namespace qubug {

static Gate read_gate(std::istream& in, const std::string& op) {
    int a, b;
    double th;
    auto need = [](bool ok) { if (!ok) throw std::runtime_error("bad arguments for gate"); };
    if (op == "cx" || op == "cz") {
        need(bool(in >> a >> b));
        return op == "cx" ? CX(a, b) : CZ(a, b);
    }
    if (op == "rx" || op == "ry" || op == "rz") {
        need(bool(in >> a >> th));
        return op == "rx" ? RX(a, th) : op == "ry" ? RY(a, th) : RZ(a, th);
    }
    need(bool(in >> a));
    if (op == "h") return H(a);
    if (op == "x") return X(a);
    if (op == "y") return Y(a);
    if (op == "z") return Z(a);
    if (op == "s") return S(a);
    if (op == "t") return T(a);
    throw std::runtime_error("unknown gate: " + op);
}

Circuit read_circuit(std::istream& in) {
    std::string word;
    int n;
    if (!(in >> word) || word != "qubits" || !(in >> n)) throw std::runtime_error("expected 'qubits N'");
    Circuit c(n);
    while (in >> word && word != "end") {
        if (word == "barrier") c.barrier();
        else c << read_gate(in, word);
    }
    return c;
}

static void append_amps(std::string& out, const State& s) {
    char buf[64];
    out += '[';
    for (std::size_t i = 0; i < s.amplitudes().size(); ++i) {
        std::snprintf(buf, sizeof buf, "%s[%.9g,%.9g]", i ? "," : "", s.amplitudes()[i].real(),
                      s.amplitudes()[i].imag());
        out += buf;
    }
    out += ']';
}

std::string trace_json(const Circuit& c) {
    Stepper st(c);
    char buf[128];
    std::snprintf(buf, sizeof buf, "{\"qubits\":%d,\"depth\":%d,\"steps\":[", c.num_qubits(), c.depth());
    std::string out = buf;
    for (std::size_t k = 0; k < st.total_steps(); ++k) {
        const Gate& g = c.gates()[st.gate_at_step(k)];
        std::snprintf(buf, sizeof buf, "%s{\"name\":\"%s\",\"q0\":%d,\"q1\":%d,\"layer\":%d}", k ? "," : "",
                      name(g).c_str(), g.q0, g.q1, c.layer_of(st.gate_at_step(k)));
        out += buf;
    }
    out += "],\"states\":[";
    append_amps(out, st.state());
    while (st.next()) {
        out += ',';
        append_amps(out, st.state());
    }
    return out + "]}";
}

}  // namespace qubug
