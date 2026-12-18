// Tests for Gate, the << operators and Circuit layering. Run with: make test
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "qubug/circuit.hpp"

using namespace qubug;

static int failures = 0;

static void check(bool ok, const char* what) {
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}

static bool near(double a, double b) { return std::fabs(a - b) < 1e-9; }

int main() {
    {
        State s(2);
        s << H(0) << CX(0, 1);
        auto p = s.probabilities();
        check(near(p[0], 0.5) && near(p[3], 0.5), "State << gates makes a Bell state");
    }
    {
        Circuit c(2);
        c << H(0)
          << CX(0, 1);
        State s = c.run();
        check(near(s.expectation("ZZ"), 1.0), "Circuit.run() matches direct gates");
        check(c.gates().size() == 2, "Circuit stores its gates");
    }
    {
        Circuit c(2);  // the example from the docs
        c << H(0) << H(1) << CX(0, 1) << RY(1, 0.5);
        check(c.layer_of(0) == 0 && c.layer_of(1) == 0, "H(0) and H(1) share layer 0");
        check(c.layer_of(2) == 1, "CX waits for both qubits -> layer 1");
        check(c.layer_of(3) == 2, "RY(1) after CX -> layer 2");
        check(c.depth() == 3, "depth is 3");
        auto L = c.layers();
        check(L.size() == 3 && L[0].size() == 2 && L[1].size() == 1 && L[2].size() == 1,
              "layers() groups gates by time step");
    }
    {
        Circuit c(3);  // a gate on an idle qubit slides back to layer 0
        c << H(0) << X(0) << Z(0) << H(2);
        check(c.layer_of(3) == 0 && c.depth() == 3, "gate on idle qubit goes to layer 0");
    }
    {
        Circuit c(3);  // CX(0,2) must not jump ahead of earlier work on qubit 2
        c << H(2) << X(2) << CX(0, 2);
        check(c.layer_of(2) == 2, "two-qubit gate waits for its busiest qubit");
    }
    {
        Circuit c(2);
        bool threw_range = false, threw_same = false;
        try { c << H(5); } catch (const std::out_of_range&) { threw_range = true; }
        try { c << CX(1, 1); } catch (const std::invalid_argument&) { threw_same = true; }
        check(threw_range && threw_same && c.gates().empty(), "bad gates are rejected");
    }

    std::printf("\n%s (%d failed)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
