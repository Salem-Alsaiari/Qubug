// Tests for read_circuit and trace_json. Run with: make test
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <exception>

#include "qubug/text.hpp"

using namespace qubug;

static int failures = 0;

static void check(bool ok, const char* what) {
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}

static bool throws(const char* text) {
    std::istringstream in(text);
    try { read_circuit(in); } catch (const std::exception&) { return true; }
    return false;
}

int main() {
    {
        std::istringstream in("qubits 2\nh 0\nry 1 0.5\ncx 0 1\nend\nqubits 1\nx 0");
        const Circuit a = read_circuit(in), b = read_circuit(in);
        check(a.num_qubits() == 2 && a.gates().size() == 3 && a.gates()[1].theta == 0.5,
              "reads gates and angles");
        check(b.num_qubits() == 1 && b.gates().size() == 1, "reads a second circuit, 'end' optional");
    }
    check(throws("h 0"), "rejects missing 'qubits N'");
    check(throws("qubits 2\nfoo 0"), "rejects unknown gate");
    check(throws("qubits 2\ncx 0"), "rejects missing argument");
    check(throws("qubits 2\nh 5"), "rejects qubit out of range");
    {
        Circuit c(1);
        c << X(0);
        check(trace_json(c) == "{\"qubits\":1,\"depth\":1,\"steps\":[{\"name\":\"X(0)\",\"q0\":0,\"q1\":-1,"
                               "\"layer\":0}],\"states\":[[[1,0],[0,0]],[[0,0],[1,0]]]}",
              "trace_json lists steps and every state");
    }
    std::printf("\n%s (%d failed)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
