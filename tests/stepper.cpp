// Tests for Stepper. Run with: make test
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>

#include "qubug/stepper.hpp"

using namespace qubug;

static int failures = 0;

static void check(bool ok, const char* what) {
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}

static bool same_state(const State& a, const State& b) {
    for (std::size_t i = 0; i < a.amplitudes().size(); ++i)
        if (std::abs(a.amplitudes()[i] - b.amplitudes()[i]) > 1e-9) return false;
    return true;
}

// Uses every gate kind so every inverse gets exercised
static Circuit every_gate() {
    Circuit c(3);
    c << H(0) << X(1) << Y(2) << Z(0) << S(1) << T(2)
      << RX(0, 0.3) << RY(1, 1.1) << RZ(2, -0.7)
      << CX(0, 1) << CZ(1, 2) << T(0) << S(2) << H(1);
    return c;
}

int main() {
    {
        Stepper st(every_gate());
        check(st.at_start() && same_state(st.state(), State(3)), "starts at |000>");
        st.run_to_end();
        check(st.at_end() && same_state(st.state(), every_gate().run()),
              "stepping to the end matches Circuit.run()");
        while (st.back()) {}
        check(st.at_start() && same_state(st.state(), State(3)),
              "stepping all the way back returns to |000> (inverses are right)");
    }
    {
        Stepper st(every_gate());  // forward/back in the middle round-trips
        for (int k = 0; k < 7; ++k) st.next();
        State mid = st.state();
        st.next(); st.next(); st.back(); st.back();
        check(st.position() == 7 && same_state(st.state(), mid), "next/next/back/back round-trips");
    }
    {
        Stepper st(every_gate());
        check(!st.back() && !st.back_layer(), "can't go back from the start");
        st.run_to_end();
        check(!st.next() && !st.next_layer(), "can't go forward from the end");
    }
    {
        Circuit c(2);  // H(1) is added last but belongs to layer 0
        c << H(0) << X(0) << H(1);
        Stepper st(c);
        check(st.gate_at_step(0) == 0 && st.gate_at_step(1) == 2 && st.gate_at_step(2) == 1,
              "gates run in layer order");
        st.next_layer();
        check(st.position() == 2, "next_layer applies all of layer 0 (2 gates)");
        st.next_layer();
        check(st.at_end(), "next_layer applies layer 1");
        st.back_layer();
        check(st.position() == 2, "back_layer undoes layer 1");
        st.back();       // position 1: inside layer 0
        st.back_layer(); // undo the rest of layer 0
        check(st.at_start(), "back_layer from inside a layer goes to its start");
    }
    {
        Stepper st(every_gate());
        st.next(); st.next(); st.next();
        st.reset();
        check(st.at_start() && same_state(st.state(), State(3)), "reset returns to |000>");
    }

    std::printf("\n%s (%d failed)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
